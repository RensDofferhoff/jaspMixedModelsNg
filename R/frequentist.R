# Classical Linear Mixed Models (`MixedModelsLMM`) & Generalized Linear Mixed Models (`MixedModelsGLMM`).

MixedModelsLMMOptions  <- .mm_shared_option_defs("LMM")
MixedModelsGLMMOptions <- .mm_shared_option_defs("GLMM")

.mm_apply_contrasts_df <- function(df_safe, fixed_vars_safe, factor_contrast) {
  ctr_fn <- switch(factor_contrast, treatment = stats::contr.treatment, stats::contr.sum)
  for (v in fixed_vars_safe) {
    if (is.factor(df_safe[[v]])) {
      stats::contrasts(df_safe[[v]]) <- ctr_fn
    }
  }
  df_safe
}

.mm_fit_full_mer <- function(df_safe, formula_str, kind, reml, family = NULL, link = NULL) {
  form <- stats::as.formula(formula_str, env = new.env(parent = baseenv()))
  has_uncorr <- grepl("||", formula_str, fixed = TRUE)
  fit <- if (identical(kind, "LMM")) {
    if (has_uncorr) {
      args <- list(
        formula = form, data = df_safe, REML = isTRUE(reml),
        check_contrasts = FALSE, expand_re = TRUE
      )
      .mm_suppress_known_noise(do.call(afex::lmer_alt, args))
    } else {
      .mm_suppress_known_noise(lmerTest::lmer(formula = form, data = df_safe, REML = isTRUE(reml)))
    }
  } else {
    fam <- .mm_build_r_family(family, link)
    if (has_uncorr) {
      args <- list(formula = form, data = df_safe, family = fam, check_contrasts = FALSE, expand_re = TRUE)
      if (identical(family, "binomial")) args$weights <- df_safe$w
      .mm_suppress_known_noise(do.call(afex::lmer_alt, args))
    } else {
      args <- list(formula = form, data = df_safe, family = fam)
      if (identical(family, "binomial")) args$weights <- df_safe$w
      .mm_suppress_known_noise(do.call(lme4::glmer, args))
    }
  }
  .mm_strip_mer_env(fit)
}

.mm_full_mer_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df_safe, formula_str, kind, fixed_vars_safe, factor_contrast,
           reml, family = NULL, link = NULL) {
    jaspNg::jasp_check_cancelled()
    df_c <- .mm_apply_contrasts_df(df_safe, fixed_vars_safe, factor_contrast)
    fm <- tryCatch(
      .mm_fit_full_mer(df_c, formula_str, kind, reml = reml, family = family, link = link),
      error = function(e) e
    )
    if (inherits(fm, "error")) {
      jaspNg::jasp_validation_error(.mm_friendly_fit_error(conditionMessage(fm)))
    }
    .mm_wrap_cas_box(fm)
  }

.mm_fit_freq_impl <- function(df_safe, formula_str, kind, fixed_vars_safe, has_fixed_terms,
                              factor_contrast, type, test_method, intercept_test, bootstrap_samples,
                              family = NULL, link = NULL, set_seed = FALSE, seed = NULL,
                              mer_box = NULL) {
  jaspNg::jasp_check_cancelled()
  df_c <- .mm_apply_contrasts_df(df_safe, fixed_vars_safe, factor_contrast)
  form <- stats::as.formula(formula_str, env = new.env(parent = baseenv()))

  # Scale-invariance guard for extreme Gaussian outcomes (~1e99 / ~1e-100) so Satterthwaite/KR
  # numerical Hessians never overflow df to Inf or underflow df/p to NA; normal-scale untouched.
  is_gauss_id <- identical(kind, "LMM") ||
    (identical(kind, "GLMM") && identical(family, "gaussian") && identical(link, "identity"))
  y_scale <- 1.0
  if (is_gauss_id) {
    dep_col <- trimws(strsplit(formula_str, "~", fixed = TRUE)[[1L]][1L])
    if (dep_col %in% names(df_c) && is.numeric(df_c[[dep_col]])) {
      y_raw <- as.numeric(df_c[[dep_col]])
      y_spread <- max(abs(y_raw - mean(y_raw)))
      if (is.finite(y_spread) && y_spread > 0 && (y_spread < 1e-3 || y_spread > 1e3)) {
        y_scale <- y_spread
        df_c[[dep_col]] <- y_raw / y_scale
        mer_box <- NULL
      }
    }
  }

  is_intercept_ml <- !isTRUE(has_fixed_terms) &&
    (test_method %in% c("likelihoodRatioTest", "parametricBootstrap"))

  if (identical(kind, "GLMM") && identical(test_method, "parametricBootstrap") && !identical(family, "gaussian")) {
    jaspNg::jasp_validation_error(sprintf(
      "Parametric bootstrap is not supported for %s family. Please use a different test method (e.g., likelihood ratio test).",
      family
    ))
  }
  if (identical(kind, "GLMM") && identical(family, "binomial") && is_intercept_ml) {
    jaspNg::jasp_validation_error("Mixed-effects models with a fixed intercept only are not supported for aggregated binomial family.")
  }

  old_afex <- afex::afex_options(
    type            = 3,
    set_data_arg    = FALSE,
    check_contrasts = TRUE,
    method_mixed    = "S",
    return_aov      = "afex_aov",
    es_aov          = "ges",
    correction_aov  = "GG",
    factorize       = TRUE,
    lmer_function   = "lmerTest",
    emmeans_model   = "multivariate",
    include_aov     = FALSE
  )
  old_opts <- options(lme4.summary.cor.max = 12)
  on.exit({
    afex::afex_options(old_afex)
    options(old_opts)
  }, add = TRUE)

  method_code <- switch(
    test_method,
    satterthwaite       = "S",
    kenwardRoger        = "KR",
    likelihoodRatioTest = "LRT",
    parametricBootstrap = "PB",
    test_method
  )
  test_int <- if (test_method %in% c("likelihoodRatioTest", "parametricBootstrap")) isTRUE(intercept_test) else FALSE

  fit_fn <- function() {
    if (is_intercept_ml) {
      fm <- if (!is.null(mer_box)) {
        mer_box$obj
      } else {
        .mm_fit_full_mer(df_c, formula_str, kind, reml = FALSE, family = family, link = link)
      }
      return(list(anova_table = data.frame(), full_model = fm, is_intercept_ml = TRUE))
    }
    args <- list(
      formula         = form,
      data            = df_c,
      type            = type,
      method          = method_code,
      test_intercept  = test_int,
      args_test       = list(nsim = as.integer(bootstrap_samples)),
      check_contrasts = FALSE,
      expand_re       = TRUE
    )
    if (identical(kind, "GLMM")) {
      args$family <- .mm_build_r_family(family, link)
      if (identical(family, "binomial")) args$weights <- df_c$w
    }
    .mm_suppress_known_noise(do.call(afex::mixed, args))
  }

  model <- tryCatch(
    {
      if (identical(test_method, "parametricBootstrap") && isTRUE(set_seed) && !is.null(seed)) {
        jaspNg::jasp_with_seed(as.integer(seed), fit_fn())
      } else {
        fit_fn()
      }
    },
    error = function(e) e
  )
  if (inherits(model, "error")) {
    jaspNg::jasp_validation_error(.mm_friendly_fit_error(conditionMessage(model)))
  }

  full_model <- if (is.list(model$full_model)) {
    model$full_model[[length(model$full_model)]]
  } else {
    model$full_model
  }

  # ANOVA table extraction
  anova_rows <- list()
  atab <- model$anova_table
  if (!is.null(atab) && nrow(atab) > 0L) {
    nice_df <- if (!isTRUE(model$is_intercept_ml)) {
      tryCatch(afex::nice(model)$df, error = function(e) NULL)
    } else NULL
    rn <- rownames(atab)
    for (i in seq_len(nrow(atab))) {
      if (test_method %in% c("satterthwaite", "kenwardRoger")) {
        df_val <- if (!is.null(nice_df)) as.character(nice_df[i]) else {
          sprintf("%s, %.2f", as.character(atab$`num Df`[i]), as.numeric(atab$`den Df`[i]))
        }
        anova_rows[[i]] <- list(
          effect_raw = rn[i],
          df_val     = df_val,
          stat       = as.numeric(atab$`F`[i]),
          pval       = as.numeric(atab$`Pr(>F)`[i]),
          pval_boot  = NA_real_
        )
      } else {
        df_col <- if ("Chi Df" %in% colnames(atab)) atab$`Chi Df`[i] else atab$Df[i]
        anova_rows[[i]] <- list(
          effect_raw = rn[i],
          df_val     = as.integer(round(as.numeric(df_col))),
          stat       = as.numeric(atab$Chisq[i]),
          pval       = as.numeric(atab$`Pr(>Chisq)`[i]),
          pval_boot  = if (identical(test_method, "parametricBootstrap")) as.numeric(atab$`Pr(>PB)`[i]) else NA_real_
        )
      }
    }
  }

  # Fit statistics & sample sizes
  ll <- stats::logLik(full_model)
  is_reml <- lme4::isREML(full_model)
  nobs_i <- as.integer(nrow(full_model@frame))
  p_fe <- length(lme4::fixef(full_model))
  ll_shift <- if (y_scale != 1.0) -(if (is_reml) (nobs_i - p_fe) else nobs_i) * log(y_scale) else 0.0
  dev_shift <- -2.0 * ll_shift
  fit_stats <- list(
    is_reml       = is_reml,
    deviance      = if (!is_reml) as.numeric(stats::deviance(full_model, REML = FALSE)) + dev_shift else NA_real_,
    deviance_reml = if (is_reml)  as.numeric(lme4::REMLcrit(full_model)) + dev_shift else NA_real_,
    loglik        = as.numeric(ll) + ll_shift,
    df            = as.integer(attr(ll, "df")),
    aic           = as.numeric(stats::AIC(full_model)) + dev_shift,
    bic           = as.numeric(stats::BIC(full_model)) + dev_shift,
    nobs          = nobs_i,
    ngrps         = vapply(full_model@flist, function(f) as.integer(nlevels(f)), integer(1L))
  )

  # Fixed effects coefficients
  fe_mat <- summary(full_model)$coefficients
  fe_num <- unname(as.matrix(fe_mat))
  if (y_scale != 1.0) {
    cn_fe <- colnames(fe_mat)
    scale_cols <- which(cn_fe %in% c("Estimate", "Std. Error"))
    if (length(scale_cols) > 0L) fe_num[, scale_cols] <- fe_num[, scale_cols] * y_scale
  }
  fe_coef <- list(
    rownames = rownames(fe_mat),
    colnames = colnames(fe_mat),
    mat      = fe_num
  )

  # Variance/Correlation components
  vc_raw <- lme4::VarCorr(full_model)
  var_corr <- lapply(seq_along(vc_raw), function(gi) {
    tv <- vc_raw[[gi]]
    list(
      group  = names(vc_raw)[gi],
      stddev = attr(tv, "stddev") * y_scale,
      corr   = if (length(attr(tv, "stddev")) > 1L) attr(tv, "correlation") else NULL
    )
  })
  res_sigma <- tryCatch(as.numeric(stats::sigma(full_model)) * y_scale, error = function(e) NA_real_)

  # Random effects estimates
  re_raw <- lme4::ranef(full_model)
  ranef_list <- lapply(seq_along(re_raw), function(gi) {
    rdf <- as.data.frame(re_raw[[gi]])
    if (y_scale != 1.0) {
      for (ci in seq_along(rdf)) {
        if (is.numeric(rdf[[ci]])) rdf[[ci]] <- rdf[[ci]] * y_scale
      }
    }
    list(group = names(re_raw)[gi], df = rdf)
  })

  # Convergence / singularity diagnostics
  is_sing <- lme4::isSingular(full_model)
  conv_msgs <- full_model@optinfo$conv$lme4$messages

  list(
    anova_rows    = anova_rows,
    fit_stats     = fit_stats,
    fe_coef       = fe_coef,
    var_corr      = var_corr,
    res_sigma     = res_sigma,
    ranef_list    = ranef_list,
    is_singular   = is_sing,
    conv_messages = conv_msgs
  )
}

.mm_fit_freq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df_safe, formula_str, kind, fixed_vars_safe, has_fixed_terms,
           factor_contrast, type, test_method, intercept_test, bootstrap_samples,
           family = NULL, link = NULL, mer_box = NULL) {
    .mm_fit_freq_impl(
      df_safe           = df_safe,
      formula_str       = formula_str,
      kind              = kind,
      fixed_vars_safe   = fixed_vars_safe,
      has_fixed_terms   = has_fixed_terms,
      factor_contrast   = factor_contrast,
      type              = type,
      test_method       = test_method,
      intercept_test    = intercept_test,
      bootstrap_samples = bootstrap_samples,
      family            = family,
      link              = link,
      set_seed          = FALSE,
      seed              = NULL,
      mer_box           = mer_box
    )
  }

.mm_fit_freq_pb_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(df_safe, formula_str, kind, fixed_vars_safe, has_fixed_terms,
           factor_contrast, type, test_method, intercept_test, bootstrap_samples,
           family = NULL, link = NULL, seed = 1L, mer_box = NULL) {
    .mm_fit_freq_impl(
      df_safe           = df_safe,
      formula_str       = formula_str,
      kind              = kind,
      fixed_vars_safe   = fixed_vars_safe,
      has_fixed_terms   = has_fixed_terms,
      factor_contrast   = factor_contrast,
      type              = type,
      test_method       = test_method,
      intercept_test    = intercept_test,
      bootstrap_samples = bootstrap_samples,
      family            = family,
      link              = link,
      set_seed          = TRUE,
      seed              = seed,
      mer_box           = mer_box
    )
  }

.mm_emm_freq_grid_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(mer_box, vars_safe, at_list, is_glm, df_method, force_df, use_response) {
    jaspNg::jasp_check_cancelled()
    emm <- .mm_build_emm_grid(
      model_obj    = mer_box$obj,
      vars_safe    = vars_safe,
      at_list      = at_list,
      is_freq      = TRUE,
      is_glm       = is_glm,
      df_method    = df_method,
      force_df     = force_df,
      use_response = use_response
    )
    .mm_wrap_cas_box(emm)
  }

.mm_trends_freq_grid_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(mer_box, df_safe, fixed_vars_safe, factor_contrast,
           trend_var_safe, vars_safe, at_list, is_glm, df_method, force_df) {
    jaspNg::jasp_check_cancelled()
    df_c <- .mm_apply_contrasts_df(df_safe, fixed_vars_safe, factor_contrast)
    emt <- .mm_build_trends_grid(
      model_obj      = mer_box$obj,
      df_safe        = df_c,
      trend_var_safe = trend_var_safe,
      vars_safe      = vars_safe,
      at_list        = at_list,
      is_freq        = TRUE,
      is_glm         = is_glm,
      df_method      = df_method,
      force_df       = force_df
    )
    .mm_wrap_cas_box(emt)
  }

.mm_grid_test_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(grid_box, comp_null) {
    jaspNg::jasp_check_cancelled()
    .mm_test_emm_grid(grid_box$obj, comp_null)
  }

.mm_single_contrast_freq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(grid_box, cname, cweights, is_glm, use_response, is_trends) {
    jaspNg::jasp_check_cancelled()
    cn <- stats::setNames(list(as.numeric(cweights)), cname)
    .mm_contrast_raw_freq(
      grid         = grid_box$obj,
      contrs_named = cn,
      is_glm       = is_glm,
      use_response = use_response,
      p_adj        = "none",
      is_trends    = is_trends
    )
  }

.mm_multi_contrast_freq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(grid_box, valid_contrs, is_glm, use_response, p_adj, is_trends) {
    jaspNg::jasp_check_cancelled()
    .mm_contrast_raw_freq(
      grid         = grid_box$obj,
      contrs_named = valid_contrs,
      is_glm       = is_glm,
      use_response = use_response,
      p_adj        = p_adj,
      is_trends    = is_trends
    )
  }

.mm_compute_freq_contrasts <- function(grid_box, valid_contrs, ci_level, p_adj,
                                       is_glm, use_response, is_trends) {
  if (length(valid_contrs) == 0L) {
    return(list(contrast_df = NULL, contrast_est_name = "estimate", contrast_stat_is_t = FALSE))
  }
  if (p_adj %in% c("none", "holm", "bonferroni", "hommel")) {
    est_name <- "estimate"
    stat_is_t <- FALSE
    raw_rows <- list()
    for (nm in names(valid_contrs)) {
      cres <- .mm_single_contrast_freq_step(
        grid_box     = grid_box,
        cname        = nm,
        cweights     = as.numeric(valid_contrs[[nm]]),
        is_glm       = is_glm,
        use_response = use_response,
        is_trends    = is_trends
      )
      if (!is.null(cres)) {
        est_name <- cres$est_name
        stat_is_t <- cres$stat_is_t
        raw_rows[[length(raw_rows) + 1L]] <- cres$raw_df
      }
    }
    if (length(raw_rows) == 0L) {
      return(list(contrast_df = NULL, contrast_est_name = est_name, contrast_stat_is_t = stat_is_t))
    }
    raw_df <- do.call(rbind, raw_rows)
    cdf <- .mm_finalize_contrast_freq_df(raw_df, ci_level = ci_level, p_adj = p_adj)
    return(list(contrast_df = cdf, contrast_est_name = est_name, contrast_stat_is_t = stat_is_t))
  }

  # Covariance-dependent multiplicity adjustments (mvt, scheffe, tukey)
  cres <- .mm_multi_contrast_freq_step(
    grid_box     = grid_box,
    valid_contrs = valid_contrs,
    is_glm       = is_glm,
    use_response = use_response,
    p_adj        = p_adj,
    is_trends    = is_trends
  )
  if (is.null(cres)) {
    return(list(contrast_df = NULL, contrast_est_name = "estimate", contrast_stat_is_t = FALSE))
  }
  cdf <- .mm_finalize_contrast_freq_df(cres$raw_df, ci_level = ci_level, p_adj = NULL)
  list(contrast_df = cdf, contrast_est_name = cres$est_name, contrast_stat_is_t = cres$stat_is_t)
}

.run_frequentist_mm <- function(data, opts, kind = c("LMM", "GLMM")) {
  kind <- match.arg(kind)
  is_glm <- identical(kind, "GLMM")
  report <- jaspNg::jasp_report()

  prep <- .mm_prepare_data(data, opts, kind = kind)
  if (!isTRUE(prep$ready)) {
    report$callout(
      id      = "hint",
      title   = if (is_glm) "Generalized Linear Mixed Models" else "Linear Mixed Models",
      content = prep$hint,
      level   = "info"
    )
    return(report)
  }

  has_fixed_terms <- length(prep$fixed_terms_safe) > 0L
  is_pb <- identical(opts$test_method, "parametricBootstrap")
  is_lrt_or_pb <- opts$test_method %in% c("likelihoodRatioTest", "parametricBootstrap")
  is_intercept_ml <- !has_fixed_terms && is_lrt_or_pb

  if (is_glm && is_pb && !identical(opts$family, "gaussian")) {
    jaspNg::jasp_validation_error(sprintf(
      "Parametric bootstrap is not supported for %s family. Please use a different test method (e.g., likelihood ratio test).",
      opts$family
    ))
  }
  if (is_glm && identical(opts$family, "binomial") && is_intercept_ml) {
    jaspNg::jasp_validation_error("Mixed-effects models with a fixed intercept only are not supported for aggregated binomial family.")
  }

  # Pre-determine whether any consumer needs the shared full merMod fit step
  x_orig <- .mm_parse_var_list(opts$plot_horizontal_axis)
  plot_vars_safe <- character(0)
  need_plot_emm <- FALSE
  if (length(x_orig) > 0L) {
    t_orig <- .mm_parse_var_list(opts$plot_separate_lines)
    p_orig <- .mm_parse_var_list(opts$plot_separate_plots)
    plot_vars_safe <- unique(unname(prep$orig_to_safe[c(x_orig, t_orig, p_orig)]))
    plot_vars_safe <- plot_vars_safe[!is.na(plot_vars_safe)]
    has_cont_plot <- any(vapply(plot_vars_safe, function(v) isTRUE(prep$is_num_safe[[v]]), logical(1L)))
    need_plot_emm <- (opts$plot_ci_type %in% c("model", "none")) && length(plot_vars_safe) > 0L && !has_cont_plot
  }
  mm_orig <- .mm_parse_var_list(opts$marginal_means_terms)
  mm_safe <- unname(prep$orig_to_safe[mm_orig[mm_orig %in% names(prep$orig_to_safe)]])
  tr_v_orig <- .mm_parse_single_var(opts$trends_trend_variable)
  tr_m_orig <- .mm_parse_var_list(opts$trends_variables)
  tr_v_safe <- if (nzchar(tr_v_orig) && tr_v_orig %in% names(prep$orig_to_safe)) prep$orig_to_safe[[tr_v_orig]] else ""
  tr_m_safe <- unname(prep$orig_to_safe[tr_m_orig[tr_m_orig %in% names(prep$orig_to_safe)]])
  need_emm <- length(mm_safe) > 0L
  need_trends <- nzchar(tr_v_safe) && length(tr_m_safe) > 0L

  reml_full <- identical(kind, "LMM") && (opts$test_method %in% c("satterthwaite", "kenwardRoger"))
  fam_arg <- if (is_glm) opts$family else NULL
  lnk_arg <- if (is_glm) opts$link else NULL

  mer_box <- NULL
  get_mer_box <- function() {
    if (is.null(mer_box)) {
      mer_box <<- tryCatch(
        .mm_full_mer_fit_step(
          df_safe         = prep$df_safe,
          formula_str     = prep$formula_str,
          kind            = kind,
          fixed_vars_safe = prep$fixed_vars_safe,
          factor_contrast = opts$factor_contrast,
          reml            = reml_full,
          family          = fam_arg,
          link            = lnk_arg
        ),
        jasp_validation_error = function(e) {
          jaspNg::jasp_validation_error(.mm_decode_safe_aliases(conditionMessage(e), prep$safe_to_display))
        }
      )
    }
    mer_box
  }

  mer_box_for_fit <- if (is_intercept_ml) get_mer_box() else NULL
  eff_intercept_test <- if (is_lrt_or_pb) opts$intercept_test else FALSE
  eff_boot_samples <- if (is_pb) opts$bootstrap_samples else 0L

  fit <- tryCatch(
    {
      if (is_pb && isTRUE(opts$set_seed)) {
        .mm_fit_freq_pb_step(
          df_safe           = prep$df_safe,
          formula_str       = prep$formula_str,
          kind              = kind,
          fixed_vars_safe   = prep$fixed_vars_safe,
          has_fixed_terms   = has_fixed_terms,
          factor_contrast   = opts$factor_contrast,
          type              = opts$type,
          test_method       = opts$test_method,
          intercept_test    = eff_intercept_test,
          bootstrap_samples = eff_boot_samples,
          family            = fam_arg,
          link              = lnk_arg,
          seed              = as.integer(opts$seed),
          mer_box           = mer_box_for_fit
        )
      } else if (is_pb) {
        .mm_fit_freq_impl(
          df_safe           = prep$df_safe,
          formula_str       = prep$formula_str,
          kind              = kind,
          fixed_vars_safe   = prep$fixed_vars_safe,
          has_fixed_terms   = has_fixed_terms,
          factor_contrast   = opts$factor_contrast,
          type              = opts$type,
          test_method       = opts$test_method,
          intercept_test    = eff_intercept_test,
          bootstrap_samples = eff_boot_samples,
          family            = fam_arg,
          link              = lnk_arg,
          set_seed          = FALSE,
          seed              = NULL,
          mer_box           = mer_box_for_fit
        )
      } else {
        .mm_fit_freq_step(
          df_safe           = prep$df_safe,
          formula_str       = prep$formula_str,
          kind              = kind,
          fixed_vars_safe   = prep$fixed_vars_safe,
          has_fixed_terms   = has_fixed_terms,
          factor_contrast   = opts$factor_contrast,
          type              = opts$type,
          test_method       = opts$test_method,
          intercept_test    = eff_intercept_test,
          bootstrap_samples = eff_boot_samples,
          family            = fam_arg,
          link              = lnk_arg,
          mer_box           = mer_box_for_fit
        )
      }
    },
    jasp_validation_error = function(e) {
      jaspNg::jasp_validation_error(.mm_decode_safe_aliases(conditionMessage(e), prep$safe_to_display))
    }
  )

  # 1. ANOVA Summary table
  is_f_test <- opts$test_method %in% c("satterthwaite", "kenwardRoger")
  is_pb     <- identical(opts$test_method, "parametricBootstrap")
  acols <- list(
    jaspNg::jasp_col("effect", "Effect", "string"),
    jaspNg::jasp_col("df", "df", if (is_f_test) "string" else "int"),
    jaspNg::jasp_col("stat", if (is_f_test) "F" else "ChiSq", "number"),
    jaspNg::jasp_col("pval", "p", "pvalue")
  )
  if (is_pb) {
    acols[[length(acols) + 1L]] <- jaspNg::jasp_col("pvalBoot", "p (bootstrap)", "pvalue")
  }
  if (isTRUE(opts$vovk_sellke)) {
    acols[[length(acols) + 1L]] <- jaspNg::jasp_col("vovkSellke", "VS-MPR", "number")
    if (is_pb) acols[[length(acols) + 1L]] <- jaspNg::jasp_col("pvalBootVS", "VS-MPR (bootstrap)", "number")
  }

  arows <- lapply(fit$anova_rows, function(ar) {
    r <- list(
      effect = .mm_format_effect_term(ar$effect_raw, prep$safe_to_display),
      df     = ar$df_val,
      stat   = ar$stat,
      pval   = ar$pval
    )
    if (is_pb) r$pvalBoot <- ar$pval_boot
    if (isTRUE(opts$vovk_sellke)) {
      r$vovkSellke <- .mm_vovk_sellke_mpr(ar$pval)
      if (is_pb) r$pvalBootVS <- .mm_vovk_sellke_mpr(ar$pval_boot)
    }
    r
  })

  re_disp <- vapply(prep$random_vars_safe, function(s) prep$safe_to_display[[s]] %||% s, character(1L))
  afns <- c(.mm_msg_re_grouping(re_disp))
  if (isTRUE(fit$is_singular)) {
    afns <- c(afns, "Warning: Model fit is singular. Specified random effects parameters (random intercepts and random slopes) cannot be estimated from the available data.")
  } else if (!is.null(fit$conv_messages) && length(fit$conv_messages) > 0L) {
    afns <- c(afns, "Warning: Numerical problems with the maximum-likelihood estimate (e.g., gradients too large).")
  }
  if (prep$n_missing > 0L) afns <- c(afns, .mm_msg_missing_rows(prep$n_missing))
  if (length(prep$formula_notes) > 0L) afns <- c(afns, prep$formula_notes)
  afns <- c(afns, sprintf("Type %s Sum of Squares", if (identical(opts$type, "3")) "III" else "II"))
  if (is_glm) {
    afns <- c(afns, .mm_msg_glmm_type(opts$family, opts$link))
    if (identical(opts$family, "bernoulli") && !is.null(prep$binomial_success)) {
      afns <- c(afns, sprintf("'%s' level coded as success.", prep$binomial_success))
    }
  }
  method_lbl <- switch(
    opts$test_method,
    satterthwaite       = "Satterthwaite",
    kenwardRoger        = "Kenward-Roger",
    likelihoodRatioTest = "likelihood ratio tests",
    parametricBootstrap = "parametric bootstrap",
    opts$test_method
  )
  afns <- c(afns, sprintf("Model terms tested with %s method.", method_lbl))
  if (isTRUE(opts$vovk_sellke)) afns <- c(afns, .mm_msg_vovk_sellke())

  report$table(
    id        = "anova_summary",
    title     = "ANOVA Summary",
    columns   = acols,
    rows      = arows,
    footnotes = .mm_make_footnotes(afns, "anova")
  )

  # 2. Model Summary (Fit statistics + Sample sizes)
  if (isTRUE(opts$model_summary)) {
    fs <- fit$fit_stats
    fs_cols <- list(
      if (isTRUE(fs$is_reml)) jaspNg::jasp_col("devianceREML", "Deviance (REML)", "number")
      else jaspNg::jasp_col("deviance", "Deviance", "number"),
      jaspNg::jasp_col("loglik", "log Lik.", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("aic", "AIC", "number"),
      jaspNg::jasp_col("bic", "BIC", "number")
    )
    fs_row <- list(
      loglik = fs$loglik,
      df     = fs$df,
      aic    = fs$aic,
      bic    = fs$bic
    )
    if (isTRUE(fs$is_reml)) fs_row$devianceREML <- fs$deviance_reml else fs_row$deviance <- fs$deviance
    fs_fn <- if (isTRUE(fs$is_reml)) {
      "The model was fitted using restricted maximum likelihood. Please note that models with different fixed effects cannot be compared when REML is used. To use ML, switch 'Test method' to 'Likelihood ratio tests'."
    } else {
      "The model was fitted using maximum likelihood."
    }

    t_fit <- jaspNg::jasp_report()$table(
      id        = "fit_summary/fit_statistics",
      title     = "Fit statistics",
      columns   = fs_cols,
      rows      = list(fs_row),
      footnotes = .mm_make_footnotes(fs_fn, "fit")
    )

    sz_cols <- list(jaspNg::jasp_col("observations", "Observations", "int"))
    sz_row  <- list(observations = fs$nobs)
    grp_names <- names(fs$ngrps)
    for (gi in seq_along(grp_names)) {
      gn <- grp_names[gi]
      g_disp <- prep$safe_to_display[[gn]] %||% gn
      ckey <- paste0("grp_", gi)
      sz_cols[[length(sz_cols) + 1L]] <- jaspNg::jasp_col(ckey, g_disp, "int", overtitle = "Levels of RE grouping factors")
      sz_row[[ckey]] <- as.integer(fs$ngrps[[gn]])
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
    fe <- fit$fe_coef
    mat <- fe$mat
    has_p <- (!is_glm && ncol(mat) >= 5L) || (is_glm && ncol(mat) >= 4L)
    fecols <- list(
      jaspNg::jasp_col("term", "Term", "string"),
      jaspNg::jasp_col("estimate", "Estimate", "number"),
      jaspNg::jasp_col("se", "SE", "number")
    )
    if (!is_glm) fecols[[length(fecols) + 1L]] <- jaspNg::jasp_col("df", "df", "number")
    fecols[[length(fecols) + 1L]] <- jaspNg::jasp_col("stat", if (is_glm) "z" else "t", "number")
    if (has_p) fecols[[length(fecols) + 1L]] <- jaspNg::jasp_col("pval", "p", "pvalue")
    if (isTRUE(opts$vovk_sellke) && has_p) {
      fecols[[length(fecols) + 1L]] <- jaspNg::jasp_col("vovkSellke", "VS-MPR", "number")
    }

    ferows <- lapply(seq_len(nrow(mat)), function(i) {
      r <- list(
        term     = .mm_format_coef_term(fe$rownames[i], prep$fixed_vars_safe, prep$safe_to_display),
        estimate = as.numeric(mat[i, 1L]),
        se       = as.numeric(mat[i, 2L])
      )
      if (!is_glm) {
        r$df   <- as.numeric(mat[i, 3L])
        r$stat <- as.numeric(mat[i, 4L])
        if (has_p) r$pval <- as.numeric(mat[i, 5L])
      } else {
        r$stat <- as.numeric(mat[i, 3L])
        if (has_p) r$pval <- as.numeric(mat[i, 4L])
      }
      if (isTRUE(opts$vovk_sellke) && has_p) r$vovkSellke <- .mm_vovk_sellke_mpr(r$pval)
      r
    })
    fefns <- c(.mm_msg_interpretability(opts$factor_contrast))
    if (isTRUE(opts$vovk_sellke) && has_p) fefns <- c(fefns, .mm_msg_vovk_sellke())
    report$table(
      id        = "fixed_effects",
      title     = "Fixed Effects Estimates",
      columns   = fecols,
      rows      = ferows,
      footnotes = .mm_make_footnotes(fefns, "fe")
    )
  }

  # 4. Variance / Correlation Estimates
  if (isTRUE(opts$variance_correlation_estimate)) {
    .mm_emit_variance_tables(
      report          = report,
      var_corr_list   = fit$var_corr,
      res_sigma       = fit$res_sigma,
      safe_vars       = prep$fixed_vars_safe,
      safe_to_display = prep$safe_to_display,
      interp_note     = .mm_msg_interpretability(opts$factor_contrast),
      include_residual = TRUE
    )
  }

  # 5. Random Effects Estimates
  if (isTRUE(opts$random_effect_estimate)) {
    .mm_emit_random_effects_tables(
      report          = report,
      ranef_list      = fit$ranef_list,
      safe_vars       = prep$fixed_vars_safe,
      safe_to_display = prep$safe_to_display
    )
  }

  # 6. Effects Plots
  if (length(x_orig) > 0L) {
    model_emm_df <- NULL
    if (isTRUE(need_plot_emm)) {
      plot_df_method <- if (identical(kind, "LMM") && opts$test_method %in% c("satterthwaite", "kenwardRoger")) {
        opts$test_method
      } else {
        "asymptotic"
      }
      model_emm_df <- tryCatch(
        {
          mb <- get_mer_box()
          gb <- .mm_emm_freq_grid_step(
            mer_box      = mb,
            vars_safe    = plot_vars_safe,
            at_list      = list(),
            is_glm       = is_glm,
            df_method    = plot_df_method,
            force_df     = FALSE,
            use_response = is_glm
          )
          .mm_summarize_emm_grid(
            emm         = gb$obj,
            vars_safe   = plot_vars_safe,
            is_num_safe = prep$is_num_safe,
            ci_level    = opts$plot_ci_level,
            is_freq     = TRUE,
            is_glm      = is_glm,
            df_method   = plot_df_method
          )$emm_df
        },
        error = function(e) NULL
      )
    }
    .mm_emit_effects_plots(report, prep, opts, model_emm_df = model_emm_df)
  }

  # 7. Estimated Marginal Means & Custom Contrasts
  if (isTRUE(need_emm)) {
    mb <- get_mer_box()
    emm_df_method <- if (!is_glm) opts$marginal_means_df else "asymptotic"
    emm_force_df  <- if (!is_glm) isTRUE(opts$marginal_means_df_estimated) else FALSE
    emm_use_resp  <- if (is_glm) isTRUE(opts$marginal_means_response) else TRUE
    emm_at        <- .mm_compute_at_list(prep$df_safe, prep$is_num_safe, mm_safe, opts$marginal_means_sd)

    emm_grid_box <- .mm_emm_freq_grid_step(
      mer_box      = mb,
      vars_safe    = mm_safe,
      at_list      = emm_at,
      is_glm       = is_glm,
      df_method    = emm_df_method,
      force_df     = emm_force_df,
      use_response = emm_use_resp
    )
    emm_res <- .mm_summarize_emm_grid(
      emm         = emm_grid_box$obj,
      vars_safe   = mm_safe,
      is_num_safe = prep$is_num_safe,
      ci_level    = opts$marginal_means_ci_level,
      is_freq     = TRUE,
      is_glm      = is_glm,
      df_method   = emm_df_method
    )
    emm_res$test_df <- NULL
    emm_res$stat_is_t <- FALSE
    if (isTRUE(opts$marginal_means_comparison)) {
      tres <- .mm_grid_test_step(emm_grid_box, comp_null = opts$marginal_means_comparison_with)
      emm_res$test_df <- tres$test_df
      emm_res$stat_is_t <- tres$stat_is_t
    }
    contrs <- if (isTRUE(opts$marginal_means_contrast)) .mm_parse_custom_contrasts(opts$contrasts) else list()
    valid_contrs <- Filter(function(w) length(w) == nrow(emm_res$emm_df), contrs)
    cres <- .mm_compute_freq_contrasts(
      grid_box     = emm_grid_box,
      valid_contrs = valid_contrs,
      ci_level     = opts$marginal_means_ci_level,
      p_adj        = opts$marginal_means_p_adjustment,
      is_glm       = is_glm,
      use_response = emm_use_resp,
      is_trends    = FALSE
    )
    emm_res$contrast_df <- cres$contrast_df
    emm_res$contrast_est_name <- cres$contrast_est_name
    emm_res$contrast_stat_is_t <- cres$contrast_stat_is_t
    .mm_emit_emm_tables(report, emm_res, prep, opts, is_freq = TRUE, is_glm = is_glm)
  }

  # 8. Estimated Trends & Custom Contrasts
  if (isTRUE(need_trends)) {
    mb <- get_mer_box()
    tr_df_method <- if (!is_glm) opts$trends_df else "asymptotic"
    tr_force_df  <- if (!is_glm) isTRUE(opts$trends_df_estimated) else FALSE
    tr_at        <- .mm_compute_at_list(prep$df_safe, prep$is_num_safe, tr_m_safe, opts$trends_sd)

    tr_grid_box <- .mm_trends_freq_grid_step(
      mer_box         = mb,
      df_safe         = prep$df_safe,
      fixed_vars_safe = prep$fixed_vars_safe,
      factor_contrast = opts$factor_contrast,
      trend_var_safe  = tr_v_safe,
      vars_safe       = tr_m_safe,
      at_list         = tr_at,
      is_glm          = is_glm,
      df_method       = tr_df_method,
      force_df        = tr_force_df
    )
    tr_res <- .mm_summarize_trends_grid(
      emt            = tr_grid_box$obj,
      trend_var_safe = tr_v_safe,
      is_num_safe    = prep$is_num_safe,
      ci_level       = opts$trends_ci_level,
      is_freq        = TRUE,
      is_glm         = is_glm,
      df_method      = tr_df_method
    )
    tr_res$test_df <- NULL
    tr_res$stat_is_t <- FALSE
    if (isTRUE(opts$trends_comparison)) {
      tres <- .mm_grid_test_step(tr_grid_box, comp_null = opts$trends_comparison_with)
      tr_res$test_df <- tres$test_df
      tr_res$stat_is_t <- tres$stat_is_t
    }
    t_contrs <- if (isTRUE(opts$trends_contrast)) .mm_parse_custom_contrasts(opts$trends_contrasts) else list()
    valid_t_contrs <- Filter(function(w) length(w) == nrow(tr_res$tr_df), t_contrs)
    tcres <- .mm_compute_freq_contrasts(
      grid_box     = tr_grid_box,
      valid_contrs = valid_t_contrs,
      ci_level     = opts$trends_ci_level,
      p_adj        = opts$trends_p_adjustment,
      is_glm       = is_glm,
      use_response = FALSE,
      is_trends    = TRUE
    )
    tr_res$contrast_df <- tcres$contrast_df
    tr_res$contrast_stat_is_t <- tcres$contrast_stat_is_t
    .mm_emit_trends_tables(report, tr_res, prep, opts, is_freq = TRUE, is_glm = is_glm)
  }

  report
}

#' Classical Linear Mixed Models (`jaspMixedModelsNg`).
#' @export
MixedModelsLMM <- jaspNg::jasp_analysis(
  "MixedModelsLMM",
  options = MixedModelsLMMOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .run_frequentist_mm(data, opts, kind = "LMM")
}

#' Classical Generalized Linear Mixed Models (`jaspMixedModelsNg`).
#' @export
MixedModelsGLMM <- jaspNg::jasp_analysis(
  "MixedModelsGLMM",
  options = MixedModelsGLMMOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .run_frequentist_mm(data, opts, kind = "GLMM")
}
