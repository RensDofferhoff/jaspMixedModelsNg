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
  if (identical(kind, "LMM")) {
    if (has_uncorr) {
      args <- list(
        formula = form, data = df_safe, REML = isTRUE(reml),
        check_contrasts = FALSE, expand_re = TRUE
      )
      return(.mm_suppress_known_noise(do.call(afex::lmer_alt, args)))
    }
    return(.mm_suppress_known_noise(lmerTest::lmer(formula = form, data = df_safe, REML = isTRUE(reml))))
  }
  fam <- .mm_build_r_family(family, link)
  if (has_uncorr) {
    args <- list(formula = form, data = df_safe, family = fam, check_contrasts = FALSE, expand_re = TRUE)
    if (identical(family, "binomial")) args$weights <- df_safe$w
    return(.mm_suppress_known_noise(do.call(afex::lmer_alt, args)))
  }
  args <- list(formula = form, data = df_safe, family = fam)
  if (identical(family, "binomial")) args$weights <- df_safe$w
  .mm_suppress_known_noise(do.call(lme4::glmer, args))
}

.mm_fit_freq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df_safe, formula_str, kind, fixed_vars_safe, has_fixed_terms,
           factor_contrast, type, test_method, intercept_test, bootstrap_samples,
           family = NULL, link = NULL, set_seed = FALSE, seed = 1L) {
    jaspNg::jasp_check_cancelled()
    df_c <- .mm_apply_contrasts_df(df_safe, fixed_vars_safe, factor_contrast)
    form <- stats::as.formula(formula_str, env = new.env(parent = baseenv()))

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
        fm <- .mm_fit_full_mer(df_c, formula_str, kind, reml = FALSE, family = family, link = link)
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
        if (identical(test_method, "parametricBootstrap") && isTRUE(set_seed)) {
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
    fit_stats <- list(
      is_reml       = is_reml,
      deviance      = if (!is_reml) as.numeric(stats::deviance(full_model, REML = FALSE)) else NA_real_,
      deviance_reml = if (is_reml)  as.numeric(lme4::REMLcrit(full_model)) else NA_real_,
      loglik        = as.numeric(ll),
      df            = as.integer(attr(ll, "df")),
      aic           = as.numeric(stats::AIC(full_model)),
      bic           = as.numeric(stats::BIC(full_model)),
      nobs          = as.integer(nrow(full_model@frame)),
      ngrps         = vapply(full_model@flist, function(f) as.integer(nlevels(f)), integer(1L))
    )

    # Fixed effects coefficients
    fe_mat <- summary(full_model)$coefficients
    fe_coef <- list(
      rownames = rownames(fe_mat),
      colnames = colnames(fe_mat),
      mat      = unname(as.matrix(fe_mat))
    )

    # Variance/Correlation components
    vc_raw <- lme4::VarCorr(full_model)
    var_corr <- lapply(seq_along(vc_raw), function(gi) {
      tv <- vc_raw[[gi]]
      list(
        group  = names(vc_raw)[gi],
        stddev = attr(tv, "stddev"),
        corr   = if (length(attr(tv, "stddev")) > 1L) attr(tv, "correlation") else NULL
      )
    })
    res_sigma <- tryCatch(as.numeric(stats::sigma(full_model)), error = function(e) NA_real_)

    # Random effects estimates
    re_raw <- lme4::ranef(full_model)
    ranef_list <- lapply(seq_along(re_raw), function(gi) {
      list(group = names(re_raw)[gi], df = as.data.frame(re_raw[[gi]]))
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

.mm_emm_freq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df_safe, formula_str, kind, fixed_vars_safe, factor_contrast,
           test_method, family, link, is_num_safe,
           vars_safe, sd_mult, ci_level, df_method, force_df,
           use_response, do_comp, comp_null, contrasts_list, p_adj) {
    jaspNg::jasp_check_cancelled()
    df_c <- .mm_apply_contrasts_df(df_safe, fixed_vars_safe, factor_contrast)
    reml <- identical(kind, "LMM") && (test_method %in% c("satterthwaite", "kenwardRoger"))
    fm <- .mm_fit_full_mer(df_c, formula_str, kind, reml = reml, family = family, link = link)
    .mm_compute_emm_from_model(
      model_obj      = fm,
      df_safe        = df_c,
      is_num_safe    = is_num_safe,
      vars_safe      = vars_safe,
      sd_mult        = sd_mult,
      ci_level       = ci_level,
      is_freq        = TRUE,
      is_glm         = identical(kind, "GLMM"),
      df_method      = df_method,
      force_df       = force_df,
      use_response   = use_response,
      do_comp        = do_comp,
      comp_null      = comp_null,
      contrasts_list = contrasts_list,
      p_adj          = p_adj
    )
  }

.mm_trends_freq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df_safe, formula_str, kind, fixed_vars_safe, factor_contrast,
           test_method, family, link, is_num_safe,
           trend_var_safe, vars_safe, sd_mult, ci_level, df_method, force_df,
           do_comp, comp_null, contrasts_list, p_adj) {
    jaspNg::jasp_check_cancelled()
    df_c <- .mm_apply_contrasts_df(df_safe, fixed_vars_safe, factor_contrast)
    reml <- identical(kind, "LMM") && (test_method %in% c("satterthwaite", "kenwardRoger"))
    fm <- .mm_fit_full_mer(df_c, formula_str, kind, reml = reml, family = family, link = link)
    .mm_compute_trends_from_model(
      model_obj      = fm,
      df_safe        = df_c,
      is_num_safe    = is_num_safe,
      trend_var_safe = trend_var_safe,
      vars_safe      = vars_safe,
      sd_mult        = sd_mult,
      ci_level       = ci_level,
      is_freq        = TRUE,
      is_glm         = identical(kind, "GLMM"),
      df_method      = df_method,
      force_df       = force_df,
      do_comp        = do_comp,
      comp_null      = comp_null,
      contrasts_list = contrasts_list,
      p_adj          = p_adj
    )
  }

.mm_plot_emm_freq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df_safe, formula_str, kind, fixed_vars_safe, factor_contrast,
           test_method, family, link, is_num_safe,
           vars_safe, ci_level) {
    jaspNg::jasp_check_cancelled()
    df_c <- .mm_apply_contrasts_df(df_safe, fixed_vars_safe, factor_contrast)
    reml <- identical(kind, "LMM") && (test_method %in% c("satterthwaite", "kenwardRoger"))
    fm <- .mm_fit_full_mer(df_c, formula_str, kind, reml = reml, family = family, link = link)
    plot_df_method <- if (identical(kind, "LMM") && test_method %in% c("satterthwaite", "kenwardRoger")) {
      test_method
    } else {
      "asymptotic"
    }
    res <- .mm_compute_emm_from_model(
      model_obj      = fm,
      df_safe        = df_c,
      is_num_safe    = is_num_safe,
      vars_safe      = vars_safe,
      sd_mult        = 1.0,
      ci_level       = ci_level,
      is_freq        = TRUE,
      is_glm         = identical(kind, "GLMM"),
      df_method      = plot_df_method,
      force_df       = FALSE,
      use_response   = identical(kind, "GLMM"),
      do_comp        = FALSE
    )
    res$emm_df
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

  fit <- tryCatch(
    .mm_fit_freq_step(
      df_safe           = prep$df_safe,
      formula_str       = prep$formula_str,
      kind              = kind,
      fixed_vars_safe   = prep$fixed_vars_safe,
      has_fixed_terms   = length(prep$fixed_terms_safe) > 0L,
      factor_contrast   = opts$factor_contrast,
      type              = opts$type,
      test_method       = opts$test_method,
      intercept_test    = opts$intercept_test,
      bootstrap_samples = opts$bootstrap_samples,
      family            = if (is_glm) opts$family else NULL,
      link              = if (is_glm) opts$link else NULL,
      set_seed          = if (identical(opts$test_method, "parametricBootstrap")) opts$set_seed else FALSE,
      seed              = if (identical(opts$test_method, "parametricBootstrap")) opts$seed else 1L
    ),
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
        .mm_plot_emm_freq_step(
          df_safe         = prep$df_safe,
          formula_str     = prep$formula_str,
          kind            = kind,
          fixed_vars_safe = prep$fixed_vars_safe,
          factor_contrast = opts$factor_contrast,
          test_method     = opts$test_method,
          family          = if (is_glm) opts$family else NULL,
          link            = if (is_glm) opts$link else NULL,
          is_num_safe     = prep$is_num_safe,
          vars_safe       = plot_vars_safe,
          ci_level        = opts$plot_ci_level
        ),
        error = function(e) NULL
      )
    }
    .mm_emit_effects_plots(report, prep, opts, model_emm_df = model_emm_df)
  }

  # 7. Estimated Marginal Means & Custom Contrasts
  mm_orig <- .mm_parse_var_list(opts$marginal_means_terms)
  mm_safe <- unname(prep$orig_to_safe[mm_orig[mm_orig %in% names(prep$orig_to_safe)]])
  if (length(mm_safe) > 0L) {
    contrs <- if (isTRUE(opts$marginal_means_contrast)) .mm_parse_custom_contrasts(opts$contrasts) else list()
    emm_res <- .mm_emm_freq_step(
      df_safe         = prep$df_safe,
      formula_str     = prep$formula_str,
      kind            = kind,
      fixed_vars_safe = prep$fixed_vars_safe,
      factor_contrast = opts$factor_contrast,
      test_method     = opts$test_method,
      family          = if (is_glm) opts$family else NULL,
      link            = if (is_glm) opts$link else NULL,
      is_num_safe     = prep$is_num_safe,
      vars_safe       = mm_safe,
      sd_mult         = opts$marginal_means_sd,
      ci_level        = opts$marginal_means_ci_level,
      df_method       = if (!is_glm) opts$marginal_means_df else "asymptotic",
      force_df        = if (!is_glm) opts$marginal_means_df_estimated else FALSE,
      use_response    = if (is_glm) opts$marginal_means_response else TRUE,
      do_comp         = opts$marginal_means_comparison,
      comp_null       = opts$marginal_means_comparison_with,
      contrasts_list  = contrs,
      p_adj           = opts$marginal_means_p_adjustment
    )
    .mm_emit_emm_tables(report, emm_res, prep, opts, is_freq = TRUE, is_glm = is_glm)
  }

  # 8. Estimated Trends & Custom Contrasts
  tr_v_orig <- .mm_parse_single_var(opts$trends_trend_variable)
  tr_m_orig <- .mm_parse_var_list(opts$trends_variables)
  tr_v_safe <- if (nzchar(tr_v_orig) && tr_v_orig %in% names(prep$orig_to_safe)) prep$orig_to_safe[[tr_v_orig]] else ""
  tr_m_safe <- unname(prep$orig_to_safe[tr_m_orig[tr_m_orig %in% names(prep$orig_to_safe)]])
  if (nzchar(tr_v_safe) && length(tr_m_safe) > 0L) {
    t_contrs <- if (isTRUE(opts$trends_contrast)) .mm_parse_custom_contrasts(opts$trends_contrasts) else list()
    tr_res <- .mm_trends_freq_step(
      df_safe         = prep$df_safe,
      formula_str     = prep$formula_str,
      kind            = kind,
      fixed_vars_safe = prep$fixed_vars_safe,
      factor_contrast = opts$factor_contrast,
      test_method     = opts$test_method,
      family          = if (is_glm) opts$family else NULL,
      link            = if (is_glm) opts$link else NULL,
      is_num_safe     = prep$is_num_safe,
      trend_var_safe  = tr_v_safe,
      vars_safe       = tr_m_safe,
      sd_mult         = opts$trends_sd,
      ci_level        = opts$trends_ci_level,
      df_method       = if (!is_glm) opts$trends_df else "asymptotic",
      force_df        = if (!is_glm) opts$trends_df_estimated else FALSE,
      do_comp         = opts$trends_comparison,
      comp_null       = opts$trends_comparison_with,
      contrasts_list  = t_contrs,
      p_adj           = opts$trends_p_adjustment
    )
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
