# Bayesian Linear Mixed Models (`MixedModelsBLMM`) & Bayesian Generalized Linear Mixed Models (`MixedModelsBGLMM`).

MixedModelsBLMMOptions  <- .mm_shared_option_defs("BLMM")
MixedModelsBGLMMOptions <- .mm_shared_option_defs("BGLMM")

.mm_with_contr_bayes <- function(expr) {
  ge <- globalenv()
  had_cb <- exists("contr.bayes", envir = ge, inherits = FALSE)
  old_cb <- if (had_cb) get("contr.bayes", envir = ge, inherits = FALSE) else NULL
  assign("contr.bayes", stanova::contr.bayes, envir = ge)
  on.exit({
    if (had_cb) assign("contr.bayes", old_cb, envir = ge)
    else if (exists("contr.bayes", envir = ge, inherits = FALSE)) rm("contr.bayes", envir = ge)
  }, add = TRUE)
  force(expr)
}

.mm_fit_bayes_impl <- function(df_safe, formula_str, kind, mcmc_chains, mcmc_samples, mcmc_burnin,
                               mcmc_adapt_delta, mcmc_max_treedepth, family = NULL, link = NULL,
                               seed = NULL) {
  jaspNg::jasp_check_cancelled()

  # Pitfall #1 guard: ensure all factors in df_safe have NULL contrasts attribute
  for (cn in names(df_safe)) {
    if (is.factor(df_safe[[cn]]) && !is.null(attr(df_safe[[cn]], "contrasts"))) {
      attr(df_safe[[cn]], "contrasts") <- NULL
    }
  }

  # Rescale extreme Gaussian outcomes (~1e99 / ~1e-100) before Stan sampling so
  # HMC diagnostics (R-hat, ESS) never underflow/overflow; normal-scale untouched.
  is_gauss_id <- identical(kind, "BLMM") ||
    (identical(kind, "BGLMM") && identical(family, "gaussian") && identical(link, "identity"))
  y_scale <- 1.0
  if (is_gauss_id) {
    dep_col <- trimws(strsplit(formula_str, "~", fixed = TRUE)[[1L]][1L])
    if (dep_col %in% names(df_safe) && is.numeric(df_safe[[dep_col]])) {
      y_raw <- as.numeric(df_safe[[dep_col]])
      y_spread <- max(abs(y_raw - mean(y_raw)))
      if (is.finite(y_spread) && y_spread > 0 && (y_spread < 1e-3 || y_spread > 1e3)) {
        y_scale <- y_spread
        df_safe[[dep_col]] <- y_raw / y_scale
      }
    }
  }

  stan_glmer  <- rstanarm::stan_glmer
  stan_lmer   <- rstanarm::stan_lmer
  contr.bayes <- stanova::contr.bayes

  form <- stats::as.formula(formula_str, env = new.env(parent = baseenv()))
  eff_seed <- if (!is.null(seed)) as.integer(seed) else sample.int(.Machine$integer.max, 1L)

  args <- list(
    formula         = form,
    check_contrasts = "contr.bayes",
    data            = df_safe,
    chains          = as.integer(mcmc_chains),
    iter            = as.integer(mcmc_samples),
    warmup          = as.integer(mcmc_burnin),
    adapt_delta     = as.numeric(mcmc_adapt_delta),
    control         = list(max_treedepth = as.integer(mcmc_max_treedepth)),
    seed            = eff_seed,
    cores           = 1L,
    refresh         = 0L,
    model_fun       = if (identical(kind, "BLMM")) "lmer" else "glmer"
  )
  if (identical(kind, "BGLMM")) {
    args$family <- .mm_build_r_family(family, link)
    if (identical(family, "binomial")) args$weights <- df_safe$w
  }

  model <- tryCatch(
    .mm_with_contr_bayes(.mm_suppress_known_noise(do.call(stanova::stanova, args))),
    error = function(e) e
  )
  if (inherits(model, "error")) {
    jaspNg::jasp_validation_error(.mm_friendly_fit_error(conditionMessage(model)))
  }

  # Strip C++ stan_fit_instance externalptr from stanfit@.MISC so qs2/CAS serializes cleanly!
  if (!is.null(model$stanfit)) {
    model$stanfit@.MISC <- new.env(parent = emptyenv())
  }
  attr(model, "jasp_y_scale") <- y_scale
  model
}

.mm_fit_bayes_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(df_safe, formula_str, kind, mcmc_chains, mcmc_samples, mcmc_burnin,
           mcmc_adapt_delta, mcmc_max_treedepth, family = NULL, link = NULL,
           seed = 1L) {
    .mm_fit_bayes_impl(
      df_safe            = df_safe,
      formula_str        = formula_str,
      kind               = kind,
      mcmc_chains        = mcmc_chains,
      mcmc_samples       = mcmc_samples,
      mcmc_burnin        = mcmc_burnin,
      mcmc_adapt_delta   = mcmc_adapt_delta,
      mcmc_max_treedepth = mcmc_max_treedepth,
      family             = family,
      link               = link,
      seed               = seed
    )
  }

.mm_hmc_diagnostics_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(model) {
    jaspNg::jasp_check_cancelled()
    div_iter  <- rstan::get_num_divergent(model$stanfit)
    low_bfmi  <- length(rstan::get_low_bfmi_chains(model$stanfit))
    max_td    <- rstan::get_num_max_treedepth(model$stanfit)
    rstan_sum <- .mm_suppress_known_noise(rstan::summary(model$stanfit)$summary)
    ess_vals  <- rstan_sum[, "n_eff"]
    rhat_vals <- rstan_sum[, "Rhat"]
    min_ess   <- if (any(is.nan(ess_vals))) NaN else min(ess_vals, na.rm = TRUE)
    max_rhat  <- if (any(is.infinite(rhat_vals))) Inf else if (any(is.nan(rhat_vals))) NaN else max(rhat_vals, na.rm = TRUE)
    list(
      div_iter = as.integer(div_iter),
      low_bfmi = as.integer(low_bfmi),
      max_td   = as.integer(max_td),
      min_ess  = as.numeric(min_ess),
      max_rhat = as.numeric(max_rhat)
    )
  }

.mm_stanova_summary_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(model, ci_level, estimate_type) {
    jaspNg::jasp_check_cancelled()
    ci_lvl <- .mm_norm_ci(ci_level)
    probs  <- c(0.5 - 0.5 * ci_lvl, 0.5, 0.5 + 0.5 * ci_lvl)
    diff_int <- identical(estimate_type, "deviation")

    sm <- .mm_with_contr_bayes(.mm_suppress_known_noise(
      stanova:::summary.stanova(model, probs = probs, diff_intercept = diff_int)
    ))
    if (any(vapply(sm, is.null, logical(1L)))) {
      jaspNg::jasp_validation_error(
        "The model summary could not be produced. Please verify that the predictors and outcome variable have reasonable scaling and sufficient observations."
      )
    }

    ys <- attr(model, "jasp_y_scale") %||% 1.0
    tables <- lapply(seq_along(sm), function(i) {
      df_i <- as.data.frame(sm[[i]], stringsAsFactors = FALSE)
      list(
        name_raw = names(sm)[i],
        Variable = as.character(df_i$Variable),
        Mean     = as.numeric(df_i$Mean) * ys,
        MAD_SD   = as.numeric(df_i$MAD_SD) * ys,
        lower    = as.numeric(df_i[, 4L]) * ys,
        upper    = as.numeric(df_i[, 6L]) * ys,
        rhat     = as.numeric(df_i$rhat),
        ess_bulk = as.numeric(df_i$ess_bulk),
        ess_tail = as.numeric(df_i$ess_tail)
      )
    })

    list(
      tables = tables,
      nobs   = as.integer(attr(sm, "nobs")),
      ngrps  = attr(sm, "ngrps")
    )
  }

.mm_loo_waic_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(model) {
    jaspNg::jasp_check_cancelled()
    ys <- attr(model, "jasp_y_scale") %||% 1.0
    nobs_i <- length(stats::fitted(model))
    ic_shift <- if (ys != 1.0) 2.0 * nobs_i * log(ys) else 0.0
    w <- .mm_suppress_known_noise(loo::waic(model))
    l <- .mm_suppress_known_noise(loo::loo(model))
    list(
      waic       = as.numeric(w$estimates["waic", "Estimate"]) + ic_shift,
      waic_se    = as.numeric(w$estimates["waic", "SE"]),
      loo        = as.numeric(l$estimates["looic", "Estimate"]) + ic_shift,
      loo_se     = as.numeric(l$estimates["looic", "SE"]),
      n_bad_waic = as.integer(sum(w$pointwise[, 2L] > 0.4, na.rm = TRUE)),
      n_bad_loo  = as.integer(length(loo::pareto_k_ids(l, threshold = 0.7)))
    )
  }

.mm_fe_bayes_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(model, ci_level) {
    jaspNg::jasp_check_cancelled()
    ys <- attr(model, "jasp_y_scale") %||% 1.0
    ci_lvl <- .mm_norm_ci(ci_level)
    ms <- .mm_suppress_known_noise(
      rstan::summary(model$stanfit, probs = c(0.5 - 0.5 * ci_lvl, 0.5 + 0.5 * ci_lvl))$summary
    )
    rn <- rownames(ms)
    keep <- !grepl("b[", rn, fixed = TRUE) &
      !grepl("Sigma[", rn, fixed = TRUE) &
      !(rn %in% c("mean_PPD", "log-posterior", "sigma"))
    fe <- ms[keep, , drop = FALSE]
    list(
      rownames = rownames(fe),
      estimate = as.numeric(fe[, 1L]) * ys,
      se       = as.numeric(fe[, 3L]) * ys,
      lower    = as.numeric(fe[, 4L]) * ys,
      upper    = as.numeric(fe[, 5L]) * ys,
      neff     = as.numeric(fe[, 6L]),
      rhat     = as.numeric(fe[, 7L])
    )
  }

.mm_re_bayes_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(model) {
    jaspNg::jasp_check_cancelled()
    ys <- attr(model, "jasp_y_scale") %||% 1.0
    vc_raw <- rstanarm:::VarCorr.stanreg(model)
    var_corr <- lapply(seq_along(vc_raw), function(gi) {
      tv <- vc_raw[[gi]]
      list(
        group  = names(vc_raw)[gi],
        stddev = attr(tv, "stddev") * ys,
        corr   = if (length(attr(tv, "stddev")) > 1L) attr(tv, "correlation") else NULL
      )
    })
    res_sigma <- tryCatch(as.numeric(rstanarm:::sigma.stanreg(model)) * ys, error = function(e) NA_real_)
    re_raw <- rstanarm::ranef(model)
    ranef_list <- lapply(seq_along(re_raw), function(gi) {
      rdf <- as.data.frame(re_raw[[gi]])
      if (ys != 1.0) {
        for (ci in seq_along(rdf)) {
          if (is.numeric(rdf[[ci]])) rdf[[ci]] <- rdf[[ci]] * ys
        }
      }
      list(group = names(re_raw)[gi], df = rdf)
    })
    list(var_corr = var_corr, res_sigma = res_sigma, ranef_list = ranef_list)
  }

.mm_stanova_samples_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(model, estimate_type) {
    jaspNg::jasp_check_cancelled()
    .mm_with_contr_bayes(.mm_suppress_known_noise(
      stanova::stanova_samples(model, return = "array", diff_intercept = identical(estimate_type, "deviation"))
    ))
  }

.mm_emm_bayes_grid_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(model, vars_safe, at_list, is_glm, use_response) {
    jaspNg::jasp_check_cancelled()
    .mm_with_contr_bayes(.mm_build_emm_grid(
      model_obj    = model,
      vars_safe    = vars_safe,
      at_list      = at_list,
      is_freq      = FALSE,
      is_glm       = is_glm,
      use_response = use_response
    ))
  }

.mm_trends_bayes_grid_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(model, df_safe, is_glm, trend_var_safe, vars_safe, at_list) {
    jaspNg::jasp_check_cancelled()
    .mm_with_contr_bayes(.mm_build_trends_grid(
      model_obj      = model,
      df_safe        = df_safe,
      trend_var_safe = trend_var_safe,
      vars_safe      = vars_safe,
      at_list        = at_list,
      is_freq        = FALSE,
      is_glm         = is_glm
    ))
  }

.mm_single_contrast_bayes_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(grid, cname, cweights, is_glm, use_response, is_trends) {
    jaspNg::jasp_check_cancelled()
    cn <- stats::setNames(list(as.numeric(cweights)), cname)
    .mm_with_contr_bayes(.mm_contrast_raw_bayes(
      grid         = grid,
      contrs_named = cn,
      is_glm       = is_glm,
      use_response = use_response,
      is_trends    = is_trends
    ))
  }

.mm_compute_bayes_contrasts <- function(grid, valid_contrs, ci_level, is_glm, use_response, is_trends) {
  if (length(valid_contrs) == 0L) {
    return(list(contrast_df = NULL, contrast_est_name = "estimate"))
  }
  est_name <- "estimate"
  row_dfs <- list()
  for (nm in names(valid_contrs)) {
    ct_obj <- .mm_single_contrast_bayes_step(
      grid         = grid,
      cname        = nm,
      cweights     = as.numeric(valid_contrs[[nm]]),
      is_glm       = is_glm,
      use_response = use_response,
      is_trends    = is_trends
    )
    bsum <- .mm_with_contr_bayes(.mm_summarize_contrast_bayes_obj(
      ct_obj    = ct_obj,
      cname     = nm,
      ci_level  = ci_level,
      is_trends = is_trends
    ))
    if (!is.null(bsum)) {
      est_name <- bsum$est_name
      row_dfs[[length(row_dfs) + 1L]] <- bsum$row_df
    }
  }
  cdf <- if (length(row_dfs) > 0L) do.call(rbind, row_dfs) else NULL
  list(contrast_df = cdf, contrast_est_name = est_name)
}

.run_bayesian_mm <- function(data, opts, kind = c("BLMM", "BGLMM")) {
  kind <- match.arg(kind)
  is_glm <- identical(kind, "BGLMM")
  report <- jaspNg::jasp_report()

  prep <- .mm_prepare_data(data, opts, kind = kind)
  if (!isTRUE(prep$ready)) {
    report$callout(
      id      = "hint",
      title   = if (is_glm) "Bayesian Generalized Linear Mixed Models" else "Bayesian Linear Mixed Models",
      content = prep$hint,
      level   = "info"
    )
    return(report)
  }

  n_rows <- nrow(prep$df_safe)
  max_rows <- 25000L
  jaspNg::jasp_check_limit(
    "rows",
    n_rows,
    max_rows,
    step_id = "bayesian_mixed_model",
    title = if (is_glm) "Bayesian Generalized Linear Mixed Models (MCMC)" else "Bayesian Linear Mixed Models (MCMC)",
    overridable = TRUE,
    message = sprintf(
      "Bayesian mixed model MCMC sampling on %s rows exceeds the default interactive limit of %s rows and may take longer to run. Click 'Run anyway' to proceed.",
      format(n_rows, big.mark = ","),
      format(max_rows, big.mark = ",")
    )
  )

  model <- tryCatch(
    {
      if (isTRUE(opts$set_seed)) {
        .mm_fit_bayes_step(
          df_safe            = prep$df_safe,
          formula_str        = prep$formula_str,
          kind               = kind,
          mcmc_chains        = opts$mcmc_chains,
          mcmc_samples       = opts$mcmc_samples,
          mcmc_burnin        = opts$mcmc_burnin,
          mcmc_adapt_delta   = opts$mcmc_adapt_delta,
          mcmc_max_treedepth = opts$mcmc_max_treedepth,
          family             = if (is_glm) opts$family else NULL,
          link               = if (is_glm) opts$link else NULL,
          seed               = as.integer(opts$seed)
        )
      } else {
        .mm_fit_bayes_impl(
          df_safe            = prep$df_safe,
          formula_str        = prep$formula_str,
          kind               = kind,
          mcmc_chains        = opts$mcmc_chains,
          mcmc_samples       = opts$mcmc_samples,
          mcmc_burnin        = opts$mcmc_burnin,
          mcmc_adapt_delta   = opts$mcmc_adapt_delta,
          mcmc_max_treedepth = opts$mcmc_max_treedepth,
          family             = if (is_glm) opts$family else NULL,
          link               = if (is_glm) opts$link else NULL,
          seed               = NULL
        )
      }
    },
    jasp_validation_error = function(e) {
      jaspNg::jasp_validation_error(.mm_decode_safe_aliases(conditionMessage(e), prep$safe_to_display))
    }
  )

  st_sum <- .mm_stanova_summary_step(
    model         = model,
    ci_level      = opts$ci_level,
    estimate_type = opts$estimate_type
  )
  hmc <- .mm_hmc_diagnostics_step(model)

  # 1. Stanova summary tables (one per fixed effect term + Intercept)
  ci_pct <- round(100 * .mm_norm_ci(opts$ci_level), 1)
  ci_ot  <- sprintf("%s%% CI", ci_pct)
  re_disp <- vapply(prep$random_vars_safe, function(s) prep$safe_to_display[[s]] %||% s, character(1L))
  base_fns <- c(.mm_msg_re_grouping(re_disp))
  if (hmc$div_iter != 0L) {
    base_fns <- c(base_fns, sprintf(
      "Warning: The Hamiltonian Monte Carlo procedure might be invalid -- There were %d divergent transition(s) after warmup. Increase 'Adapt delta' to eliminate divergent transitions.",
      hmc$div_iter
    ))
  }
  if (hmc$low_bfmi != 0L) {
    base_fns <- c(base_fns, sprintf(
      "Warning: Bayesian Fraction of Missing Information (BFMI) was too low in %d chain(s). Try increasing 'Burnin' and 'Samples'.",
      hmc$low_bfmi
    ))
  }
  if (hmc$max_td != 0L) {
    base_fns <- c(base_fns, sprintf(
      "Note: The Hamiltonian Monte Carlo procedure might be inefficient -- %d transition(s) exceeded maximum treedepth.",
      hmc$max_td
    ))
  }
  if (is.nan(hmc$max_rhat) || hmc$max_rhat > 1.01) {
    base_fns <- c(base_fns, if (is.nan(hmc$max_rhat)) {
      "Warning: Inference possibly unreliable -- R-hat cannot be computed for all parameters."
    } else {
      sprintf("Warning: Inference possibly unreliable -- The largest R-hat is %.3f > 1.01. Increase 'Samples' or 'Adapt delta'.", hmc$max_rhat)
    })
  }
  if (is.nan(hmc$min_ess) || hmc$min_ess < 100 * opts$mcmc_chains) {
    base_fns <- c(base_fns, if (is.nan(hmc$min_ess)) {
      "Warning: Inference possibly unreliable -- Effective Sample Size (ESS) cannot be computed for all parameters."
    } else {
      sprintf("Warning: Low estimation accuracy -- The smallest ESS is %.2f < %d. Increase 'Samples' or 'Adapt delta'.",
              hmc$min_ess, as.integer(100 * opts$mcmc_chains))
    })
  }
  if (length(prep$formula_notes) > 0L) base_fns <- c(base_fns, prep$formula_notes)
  if (prep$n_missing > 0L) base_fns <- c(base_fns, .mm_msg_missing_rows(prep$n_missing))
  if (is_glm) {
    base_fns <- c(base_fns, .mm_msg_glmm_type(opts$family, opts$link))
    if (identical(opts$family, "bernoulli") && !is.null(prep$binomial_success)) {
      base_fns <- c(base_fns, sprintf("'%s' level coded as success.", prep$binomial_success))
    }
  }

  stanova_nodes <- list()
  for (ti in seq_along(st_sum$tables)) {
    tb <- st_sum$tables[[ti]]
    is_int <- identical(tb$name_raw, "(Intercept)")
    var_disp <- .mm_format_effect_term(tb$name_raw, prep$safe_to_display)
    title_str <- if (is_int) {
      "Intercept"
    } else if (identical(opts$estimate_type, "deviation")) {
      sprintf("%s (differences from intercept)", var_disp)
    } else if (length(tb$Mean) == 1L) {
      sprintf("%s (trend)", var_disp)
    } else {
      sprintf("%s (marginal means)", var_disp)
    }

    has_lvl <- !is_int && length(tb$Mean) > 1L
    cols <- list()
    if (has_lvl) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("level", "Level", "string")
    cols <- c(cols, list(
      jaspNg::jasp_col("estimate", "Estimate", "number"),
      jaspNg::jasp_col("se", "SE", "number"),
      jaspNg::jasp_col("lowerCI", "Lower", "number", overtitle = ci_ot),
      jaspNg::jasp_col("upperCI", "Upper", "number", overtitle = ci_ot),
      jaspNg::jasp_col("rhat", "R-hat", "number"),
      jaspNg::jasp_col("ess_bulk", "ESS (bulk)", "number"),
      jaspNg::jasp_col("ess_tail", "ESS (tail)", "number")
    ))

    rows <- lapply(seq_along(tb$Mean), function(j) {
      r <- list(
        estimate = tb$Mean[j],
        se       = tb$MAD_SD[j],
        lowerCI  = tb$lower[j],
        upperCI  = tb$upper[j],
        rhat     = tb$rhat[j],
        ess_bulk = tb$ess_bulk[j],
        ess_tail = tb$ess_tail[j]
      )
      if (has_lvl) {
        r$level <- .mm_format_stanova_level(tb$Variable[j], prep$fixed_vars_safe, prep$safe_to_display)
      }
      r
    })

    stanova_nodes[[ti]] <- jaspNg::jasp_report()$table(
      id        = paste0("stanova/term_", ti),
      title     = title_str,
      columns   = cols,
      rows      = rows,
      footnotes = .mm_make_footnotes(base_fns, paste0("st", ti))
    )
  }
  report$section("stanova", "Model Summary", stanova_nodes)

  # 2. Fit Statistics (WAIC & LOO) + Sample Sizes
  if (isTRUE(opts$model_summary)) {
    lw <- .mm_loo_waic_step(model)
    fit_fns <- character(0)
    if (lw$n_bad_waic > 0L) {
      fit_fns <- c(fit_fns, sprintf(
        "Warning: WAIC estimate unreliable -- There were %d p_waic estimate(s) larger than 0.4. We recommend using LOO instead.",
        lw$n_bad_waic
      ))
    }
    if (lw$n_bad_loo > 0L) {
      fit_fns <- c(fit_fns, sprintf(
        "Warning: LOO estimate unreliable -- There were %d observation(s) with Pareto k > 0.7.",
        lw$n_bad_loo
      ))
    }
    t_fit <- jaspNg::jasp_report()$table(
      id      = "fit_summary/fit_statistics",
      title   = "Fit Statistics",
      columns = list(
        jaspNg::jasp_col("waic", "WAIC", "number"),
        jaspNg::jasp_col("waicSE", "SE (WAIC)", "number"),
        jaspNg::jasp_col("loo", "LOO", "number"),
        jaspNg::jasp_col("looSE", "SE (LOO)", "number")
      ),
      rows = list(list(waic = lw$waic, waicSE = lw$waic_se, loo = lw$loo, looSE = lw$loo_se)),
      footnotes = .mm_make_footnotes(fit_fns, "fitb")
    )

    sz_cols <- list(jaspNg::jasp_col("observations", "Observations", "int"))
    sz_row  <- list(observations = st_sum$nobs)
    grp_names <- names(st_sum$ngrps)
    for (gi in seq_along(grp_names)) {
      gn <- grp_names[gi]
      g_disp <- prep$safe_to_display[[gn]] %||% gn
      ckey <- paste0("grp_", gi)
      sz_cols[[length(sz_cols) + 1L]] <- jaspNg::jasp_col(ckey, g_disp, "int", overtitle = "Levels of RE grouping factors")
      sz_row[[ckey]] <- as.integer(st_sum$ngrps[[gn]])
    }
    t_sizes <- jaspNg::jasp_report()$table(
      id      = "fit_summary/sample_sizes",
      title   = "Sample sizes",
      columns = sz_cols,
      rows    = list(sz_row)
    )
    report$section("fit_summary", "Model summary", list(t_fit, t_sizes))
  }

  # 3. Fixed Effects Estimates
  if (isTRUE(opts$fixed_effect_estimate)) {
    fe <- .mm_fe_bayes_step(model, ci_level = opts$ci_level)
    fecols <- list(
      jaspNg::jasp_col("term", "Term", "string"),
      jaspNg::jasp_col("estimate", "Estimate", "number"),
      jaspNg::jasp_col("se", "SE", "number"),
      jaspNg::jasp_col("lowerCI", "Lower", "number", overtitle = ci_ot),
      jaspNg::jasp_col("upperCI", "Upper", "number", overtitle = ci_ot),
      jaspNg::jasp_col("rhat", "R-hat", "number"),
      jaspNg::jasp_col("neff", "ESS", "number")
    )
    ferows <- lapply(seq_along(fe$rownames), function(i) {
      list(
        term     = .mm_format_coef_term(fe$rownames[i], prep$fixed_vars_safe, prep$safe_to_display),
        estimate = fe$estimate[i],
        se       = fe$se[i],
        lowerCI  = fe$lower[i],
        upperCI  = fe$upper[i],
        rhat     = fe$rhat[i],
        neff     = fe$neff[i]
      )
    })
    report$table(
      id        = "fixed_effects",
      title     = "Fixed Effects Estimates",
      columns   = fecols,
      rows      = ferows,
      footnotes = .mm_make_footnotes(.mm_msg_interpretability_bayesian(), "feb")
    )
  }

  # 4 & 5. Variance / Correlation Estimates & Random Effects Estimates
  if (isTRUE(opts$variance_correlation_estimate) || isTRUE(opts$random_effect_estimate)) {
    re_info <- .mm_re_bayes_step(model)
    if (isTRUE(opts$variance_correlation_estimate)) {
      .mm_emit_variance_tables(
        report           = report,
        var_corr_list    = re_info$var_corr,
        res_sigma        = re_info$res_sigma,
        safe_vars        = prep$fixed_vars_safe,
        safe_to_display  = prep$safe_to_display,
        interp_note      = .mm_msg_interpretability_bayesian(),
        include_residual = is.finite(re_info$res_sigma)
      )
    }
    if (isTRUE(opts$random_effect_estimate)) {
      .mm_emit_random_effects_tables(
        report          = report,
        ranef_list      = re_info$ranef_list,
        safe_vars       = prep$fixed_vars_safe,
        safe_to_display = prep$safe_to_display
      )
    }
  }

  # 6. MCMC Sampling Diagnostics
  if (length(.mm_parse_term_entries(opts$mcmc_diagnostics_horizontal)) > 0L) {
    s_arr <- .mm_stanova_samples_step(model, estimate_type = opts$estimate_type)
    .mm_emit_diagnostic_plots(report, s_arr, prep, opts)
  }

  # 7. Effects Plots
  x_orig <- .mm_parse_var_list(opts$plot_horizontal_axis)
  if (length(x_orig) > 0L) {
    t_orig <- .mm_parse_var_list(opts$plot_separate_lines)
    p_orig <- .mm_parse_var_list(opts$plot_separate_plots)
    plot_vars_safe <- unique(unname(prep$orig_to_safe[c(x_orig, t_orig, p_orig)]))
    plot_vars_safe <- plot_vars_safe[!is.na(plot_vars_safe)]
    model_emm_df <- NULL
    has_cont_plot <- any(vapply(plot_vars_safe, function(v) isTRUE(prep$is_num_safe[[v]]), logical(1L)))
    if ((opts$plot_ci_type %in% c("model", "none")) && length(plot_vars_safe) > 0L && !has_cont_plot) {
      model_emm_df <- tryCatch(
        {
          emm_p <- .mm_emm_bayes_grid_step(
            model        = model,
            vars_safe    = plot_vars_safe,
            at_list      = list(),
            is_glm       = is_glm,
            use_response = is_glm
          )
          .mm_with_contr_bayes(.mm_summarize_emm_grid(
            emm         = emm_p,
            vars_safe   = plot_vars_safe,
            is_num_safe = prep$is_num_safe,
            ci_level    = opts$plot_ci_level,
            is_freq     = FALSE,
            is_glm      = is_glm
          ))$emm_df
        },
        error = function(e) NULL
      )
    }
    .mm_emit_effects_plots(report, prep, opts, model_emm_df = model_emm_df)
  }

  # 8. Estimated Marginal Means & Custom Contrasts
  mm_orig <- .mm_parse_var_list(opts$marginal_means_terms)
  mm_safe <- unname(prep$orig_to_safe[mm_orig[mm_orig %in% names(prep$orig_to_safe)]])
  if (length(mm_safe) > 0L) {
    emm_use_resp <- if (is_glm) isTRUE(opts$marginal_means_response) else TRUE
    emm_at <- .mm_compute_at_list(prep$df_safe, prep$is_num_safe, mm_safe, opts$marginal_means_sd)
    emm_grid <- .mm_emm_bayes_grid_step(
      model        = model,
      vars_safe    = mm_safe,
      at_list      = emm_at,
      is_glm       = is_glm,
      use_response = emm_use_resp
    )
    emm_res <- .mm_with_contr_bayes(.mm_summarize_emm_grid(
      emm         = emm_grid,
      vars_safe   = mm_safe,
      is_num_safe = prep$is_num_safe,
      ci_level    = opts$marginal_means_ci_level,
      is_freq     = FALSE,
      is_glm      = is_glm
    ))
    emm_res$test_df <- NULL
    emm_res$stat_is_t <- FALSE
    contrs <- if (isTRUE(opts$marginal_means_contrast)) .mm_parse_custom_contrasts(opts$contrasts) else list()
    valid_contrs <- Filter(function(w) length(w) == nrow(emm_res$emm_df), contrs)
    cres <- .mm_compute_bayes_contrasts(
      grid         = emm_grid,
      valid_contrs = valid_contrs,
      ci_level     = opts$marginal_means_ci_level,
      is_glm       = is_glm,
      use_response = emm_use_resp,
      is_trends    = FALSE
    )
    emm_res$contrast_df <- cres$contrast_df
    emm_res$contrast_est_name <- cres$contrast_est_name
    emm_res$contrast_stat_is_t <- FALSE
    .mm_emit_emm_tables(report, emm_res, prep, opts, is_freq = FALSE, is_glm = is_glm)
  }

  # 9. Estimated Trends & Custom Contrasts
  tr_v_orig <- .mm_parse_single_var(opts$trends_trend_variable)
  tr_m_orig <- .mm_parse_var_list(opts$trends_variables)
  tr_v_safe <- if (nzchar(tr_v_orig) && tr_v_orig %in% names(prep$orig_to_safe)) prep$orig_to_safe[[tr_v_orig]] else ""
  tr_m_safe <- unname(prep$orig_to_safe[tr_m_orig[tr_m_orig %in% names(prep$orig_to_safe)]])
  if (nzchar(tr_v_safe) && length(tr_m_safe) > 0L) {
    tr_at <- .mm_compute_at_list(prep$df_safe, prep$is_num_safe, tr_m_safe, opts$trends_sd)
    tr_grid <- .mm_trends_bayes_grid_step(
      model          = model,
      df_safe        = prep$df_safe,
      is_glm         = is_glm,
      trend_var_safe = tr_v_safe,
      vars_safe      = tr_m_safe,
      at_list        = tr_at
    )
    tr_res <- .mm_with_contr_bayes(.mm_summarize_trends_grid(
      emt            = tr_grid,
      trend_var_safe = tr_v_safe,
      is_num_safe    = prep$is_num_safe,
      ci_level       = opts$trends_ci_level,
      is_freq        = FALSE,
      is_glm         = is_glm
    ))
    tr_res$test_df <- NULL
    tr_res$stat_is_t <- FALSE
    t_contrs <- if (isTRUE(opts$trends_contrast)) .mm_parse_custom_contrasts(opts$trends_contrasts) else list()
    valid_t_contrs <- Filter(function(w) length(w) == nrow(tr_res$tr_df), t_contrs)
    tcres <- .mm_compute_bayes_contrasts(
      grid         = tr_grid,
      valid_contrs = valid_t_contrs,
      ci_level     = opts$trends_ci_level,
      is_glm       = is_glm,
      use_response = FALSE,
      is_trends    = TRUE
    )
    tr_res$contrast_df <- tcres$contrast_df
    tr_res$contrast_stat_is_t <- FALSE
    .mm_emit_trends_tables(report, tr_res, prep, opts, is_freq = FALSE, is_glm = is_glm)
  }

  report
}

#' Bayesian Linear Mixed Models (`jaspMixedModelsNg`).
#' @export
MixedModelsBLMM <- jaspNg::jasp_analysis(
  "MixedModelsBLMM",
  options = MixedModelsBLMMOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .run_bayesian_mm(data, opts, kind = "BLMM")
}

#' Bayesian Generalized Linear Mixed Models (`jaspMixedModelsNg`).
#' @export
MixedModelsBGLMM <- jaspNg::jasp_analysis(
  "MixedModelsBGLMM",
  options = MixedModelsBGLMMOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .run_bayesian_mm(data, opts, kind = "BGLMM")
}
