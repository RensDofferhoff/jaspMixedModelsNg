# Shared helpers, option schemas, D11-safe formula & term builders,
# and shared EMM / Trends / Variance / Random-Effects formatters for `jaspMixedModelsNg`.

.mm_is_wholenumber <- function(x, tol = 0.01) {
  abs(x - round(x)) < tol
}

.mm_suppress_known_noise <- function(expr) {
  jaspNg::jasp_with_sandbox_guards(
    withCallingHandlers(
      suppressMessages(expr),
      warning = function(w) {
        msg <- conditionMessage(w)
        if (grepl("nobars|reformulas|contrasts|singular|boundary|converge|divergent|R-hat|ESS|pareto_k|p_waic|Dropping columns|Hessian|unable to evaluate scaled gradient|Model failed to converge|pwrssUpdate|rank deficient|fixed-effect model matrix|gaussian\\(\\) with identity|is\\.na\\(|examine the pairs|effective samples size|increasing adapt_delta", msg, ignore.case = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    ),
    single_core       = TRUE,
    null_device       = TRUE,
    quiet             = FALSE,
    suppress_warnings = FALSE
  )
}

# ---- Option schemas (1:1 parity with all 4 .qml + 5 common/*.qml files) ----

.mm_shared_option_defs <- function(kind = c("LMM", "GLMM", "BLMM", "BGLMM")) {
  kind <- match.arg(kind)
  is_freq <- kind %in% c("LMM", "GLMM")
  is_glm  <- kind %in% c("GLMM", "BGLMM")

  defs <- list(
    dependent        = jaspNg::opt_var(default = ""),
    fixed_variables  = jaspNg::opt_vars(default = character(0)),
    random_variables = jaspNg::opt_vars(default = character(0)),

    # MixedModelsModel.qml
    fixed_effects     = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
    include_intercept = jaspNg::opt_bool(default = TRUE),
    random_effects    = jaspNg::opt_list(
      default = list(),
      item_schema = jaspNg::jasp_options(
        value             = jaspNg::opt_var(default = ""),
        correlations      = jaspNg::opt_bool(default = TRUE),
        random_components = jaspNg::opt_list(
          default = list(),
          item_schema = jaspNg::jasp_options(
            value         = jaspNg::opt_vars(default = character(0)),
            random_slopes = jaspNg::opt_bool(default = TRUE)
          )
        )
      )
    ),

    # MixedModelsPlots.qml
    plot_horizontal_axis     = jaspNg::opt_list(default = list()),
    plot_separate_lines      = jaspNg::opt_list(default = list()),
    plot_separate_plots      = jaspNg::opt_list(default = list()),
    plot_background_data     = jaspNg::opt_vars(default = character(0)),
    plot_ci_type = jaspNg::opt_enum(
      choices = if (is_freq) c("model", "none", "mean", "within", "between") else c("model", "none", "mean"),
      default = "model"
    ),
    plot_ci_level            = jaspNg::opt_ci(default = 0.95),
    plot_levels_by_color     = jaspNg::opt_bool(default = FALSE),
    plot_levels_by_shape     = jaspNg::opt_bool(default = TRUE),
    plot_levels_by_linetype  = jaspNg::opt_bool(default = TRUE),
    plot_levels_by_fill      = jaspNg::opt_bool(default = FALSE),
    plot_background_element  = jaspNg::opt_enum(
      choices = c("jitter", "violin", "boxplot", "count", "beeswarm", "boxjitter"),
      default = "jitter"
    ),
    plot_transparency        = jaspNg::opt_proportion(default = 0.7),
    plot_jitter_width        = jaspNg::opt_number(default = 0.1, min = 0.0, max = 20.0),
    plot_jitter_height       = jaspNg::opt_number(default = 0.0, min = 0.0, max = 20.0),
    plot_element_width       = jaspNg::opt_number(default = 1.0, min = 0.001, max = 20.0),
    plot_dodge               = jaspNg::opt_number(default = 0.3, min = 0.0, max = 20.0),
    plot_theme               = jaspNg::opt_enum(
      choices = c("jasp", "whiteBackground", "light", "minimal", "apa", "pubr"),
      default = "jasp"
    ),
    plot_legend_position     = jaspNg::opt_enum(
      choices = c("none", "bottom", "right", "top", "left"),
      default = "none"
    ),
    plot_background_color    = jaspNg::opt_enum(
      choices = c("darkgrey", "none", "black", "lightgrey", "blue", "red", "violet"),
      default = "darkgrey"
    ),
    plot_relative_size_text  = jaspNg::opt_number(default = 1.5, min = 0.01, max = 20.0),
    plot_relative_size_data  = jaspNg::opt_number(default = 1.0, min = 0.01, max = 20.0),
    plot_estimates_table     = jaspNg::opt_bool(default = FALSE),
    plot_width               = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
    plot_height              = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L),

    # Common display & seed
    model_summary                 = jaspNg::opt_bool(default = FALSE),
    fixed_effect_estimate         = jaspNg::opt_bool(default = FALSE),
    variance_correlation_estimate = jaspNg::opt_bool(default = FALSE),
    random_effect_estimate        = jaspNg::opt_bool(default = FALSE),
    set_seed                      = jaspNg::opt_bool(default = FALSE),
    seed                          = jaspNg::opt_int(default = 1L, min = -2147483647L, max = 2147483647L),

    # Estimated marginal means
    marginal_means_terms    = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
    marginal_means_ci_level = jaspNg::opt_ci(default = 0.95),
    marginal_means_sd       = jaspNg::opt_number(default = 1.0, min = 0.0, max = 100.0),
    marginal_means_contrast = jaspNg::opt_bool(default = FALSE),
    contrasts               = jaspNg::opt_list(default = list()),

    # Estimated trends
    trends_trend_variable = jaspNg::opt_any(default = ""),
    trends_variables      = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
    trends_ci_level       = jaspNg::opt_ci(default = 0.95),
    trends_sd             = jaspNg::opt_number(default = 1.0, min = 0.0, max = 100.0),
    trends_contrast       = jaspNg::opt_bool(default = FALSE),
    trends_contrasts      = jaspNg::opt_list(default = list())
  )

  if (is_glm) {
    fam_choices <- if (kind == "GLMM") {
      c("bernoulli", "binomial", "gaussian", "gamma", "inverseGaussian", "poisson")
    } else {
      c("bernoulli", "binomial", "gaussian", "gamma", "inverseGaussian", "poisson", "negativeBinomial", "beta")
    }
    defs$dependent_aggregation  <- jaspNg::opt_var(default = "")
    defs$family                 <- jaspNg::opt_enum(choices = fam_choices, default = "bernoulli")
    defs$link                   <- jaspNg::opt_enum(
      choices = c("logit", "probit", "cauchit", "cloglog", "identity", "log", "sqrt", "inverse"),
      default = "logit"
    )
    defs$marginal_means_response <- jaspNg::opt_bool(default = TRUE)
  }

  if (is_freq) {
    defs$type            <- jaspNg::opt_enum(choices = c("2", "3"), default = "3")
    defs$intercept_test  <- jaspNg::opt_bool(default = FALSE)
    defs$test_method     <- jaspNg::opt_enum(
      choices = if (kind == "LMM") {
        c("satterthwaite", "kenwardRoger", "likelihoodRatioTest", "parametricBootstrap")
      } else {
        c("likelihoodRatioTest", "parametricBootstrap")
      },
      default = if (kind == "LMM") "satterthwaite" else "likelihoodRatioTest"
    )
    defs$factor_contrast   <- jaspNg::opt_enum(choices = c("sum", "treatment"), default = "sum")
    defs$bootstrap_samples <- jaspNg::opt_int(default = 500L, min = 1L, max = 100000L)
    defs$vovk_sellke       <- jaspNg::opt_bool(default = FALSE)

    p_adj_choices <- c("holm", "mvt", "scheffe", "tukey", "none", "bonferroni", "hommel")
    defs$marginal_means_comparison      <- jaspNg::opt_bool(default = FALSE)
    defs$marginal_means_comparison_with <- jaspNg::opt_number(default = 0.0)
    defs$marginal_means_p_adjustment    <- jaspNg::opt_enum(choices = p_adj_choices, default = "holm")

    defs$trends_comparison      <- jaspNg::opt_bool(default = FALSE)
    defs$trends_comparison_with <- jaspNg::opt_number(default = 0.0)
    defs$trends_p_adjustment    <- jaspNg::opt_enum(choices = p_adj_choices, default = "holm")
  }

  if (kind == "LMM") {
    df_choices <- c("asymptotic", "satterthwaite", "kenwardRoger")
    defs$marginal_means_df           <- jaspNg::opt_enum(choices = df_choices, default = "asymptotic")
    defs$marginal_means_df_estimated <- jaspNg::opt_bool(default = FALSE)
    defs$trends_df                   <- jaspNg::opt_enum(choices = df_choices, default = "asymptotic")
    defs$trends_df_estimated         <- jaspNg::opt_bool(default = FALSE)
  }

  if (!is_freq) {
    defs$mcmc_burnin         <- jaspNg::opt_int(default = 2000L, min = 1L, max = 1000000L)
    defs$mcmc_samples        <- jaspNg::opt_int(default = 4000L, min = 2L, max = 1000000L)
    defs$mcmc_chains         <- jaspNg::opt_int(default = 3L, min = 1L, max = 64L)
    defs$mcmc_adapt_delta    <- jaspNg::opt_number(default = 0.80, min = 0.5, max = 1.0)
    defs$mcmc_max_treedepth  <- jaspNg::opt_int(default = 10L, min = 5L, max = 30L)
    defs$estimate_type       <- jaspNg::opt_enum(choices = c("deviation", "marginalMeans"), default = "deviation")
    defs$ci_level            <- jaspNg::opt_ci(default = 0.95)

    defs$mcmc_diagnostics_horizontal <- jaspNg::opt_terms(default = list(), include_nuisance = FALSE)
    defs$mcmc_diagnostics_vertical   <- jaspNg::opt_terms(default = list(), include_nuisance = FALSE)
    defs$mcmc_diagnostics_type       <- jaspNg::opt_enum(
      choices = c("traceplot", "scatterplot", "histogram", "density", "autocorrelation"),
      default = "traceplot"
    )
  }

  do.call(jaspNg::jasp_options, defs)
}

# ---- QML option parsing helpers ----

.mm_parse_var_list <- function(raw) {
  terms <- jaspNg::jasp_parse_model_terms(raw, include_nuisance = FALSE)
  if (length(terms) == 0L) return(character(0))
  vs <- as.character(unlist(terms, use.names = FALSE))
  vs[!is.na(vs) & nzchar(vs)]
}

.mm_parse_single_var <- function(raw) {
  vs <- .mm_parse_var_list(raw)
  if (length(vs) == 0L) "" else vs[1L]
}

.mm_parse_random_effects <- function(raw, random_vars, fixed_terms) {
  val <- jaspNg::jasp_unwrap_qml(raw)
  if (is.list(val) && length(val) > 0L) {
    out <- list()
    for (re in val) {
      if (!is.list(re)) next
      grp <- as.character(jaspNg::jasp_unwrap_qml(re$value %||% ""))[1L]
      if (is.na(grp) || !nzchar(grp)) next
      corrs <- if (!is.null(re$correlations)) isTRUE(re$correlations) else TRUE
      comps_raw <- jaspNg::jasp_unwrap_qml(re$random_components %||% re$randomComponents)
      comps <- list()
      if (is.list(comps_raw)) {
        for (rc in comps_raw) {
          if (!is.list(rc)) next
          rv <- as.character(unlist(jaspNg::jasp_unwrap_qml(rc$value), use.names = FALSE))
          rv <- rv[!is.na(rv) & nzchar(rv)]
          if (length(rv) > 0L) {
            rs_flag <- if (!is.null(rc$random_slopes)) rc$random_slopes else rc$randomSlopes
            comps[[length(comps) + 1L]] <- list(
              value        = rv,
              randomSlopes = if (!is.null(rs_flag)) isTRUE(rs_flag) else TRUE
            )
          }
        }
      }
      if (length(comps) == 0L) {
        comps <- list(list(value = "Intercept", randomSlopes = TRUE))
      }
      out[[length(out) + 1L]] <- list(value = grp, correlations = corrs, randomComponents = comps)
    }
    if (length(out) > 0L) return(out)
  }

  # Default maximal random effects structure when randomEffects is omitted
  lapply(random_vars, function(rv) {
    comps <- c(
      list(list(value = "Intercept", randomSlopes = TRUE)),
      lapply(fixed_terms, function(ft) list(value = ft, randomSlopes = TRUE))
    )
    list(value = rv, correlations = TRUE, randomComponents = comps)
  })
}

.mm_parse_custom_contrasts <- function(raw) {
  val <- jaspNg::jasp_unwrap_qml(raw)
  if (!is.list(val) || length(val) == 0L) return(list())
  out <- list()
  for (cont in val) {
    if (!is.list(cont) || !isTRUE(cont$isContrast)) next
    vals_raw <- cont$values
    if (is.null(vals_raw) || length(vals_raw) == 0L) next
    w <- vapply(vals_raw, function(x) {
      tryCatch(
        jaspNg::jasp_parse_formula_num(x, default = 0.0, name = "contrast"),
        error = function(e) NA_real_
      )
    }, numeric(1L))
    if (anyNA(w) || all(w == 0)) next
    nm <- as.character(cont$name %||% sprintf("Contrast %d", length(out) + 1L))[1L]
    out[[nm]] <- unname(w)
  }
  out
}

# ---- Messages matching Classic MixedModelsMessages.R ----

.mm_msg_re_grouping <- function(disp_names) {
  if (length(disp_names) == 1L) {
    sprintf("The following variable is used as a random effects grouping factor: '%s'.", disp_names[1L])
  } else {
    sprintf("The following variables are used as random effects grouping factors: %s.",
            paste0("'", disp_names, "'", collapse = ", "))
  }
}

.mm_msg_omitted_1 <- function(terms, grp) {
  if (length(terms) == 1L) {
    sprintf("All random slopes involving '%s' have been removed for the random effects grouping factor '%s'. -- Factor '%s' does not vary within the levels of random effects grouping factor '%s'.",
            terms[1L], grp, terms[1L], grp)
  } else {
    ts <- paste0("'", terms, "'", collapse = ", ")
    sprintf("All random slopes involving %s have been removed for the random effects grouping factor '%s'. -- Factors %s do not vary within the levels of random effects grouping factor '%s'.",
            ts, grp, ts, grp)
  }
}

.mm_msg_omitted_2 <- function(terms, grp) {
  ts <- paste0("'", terms, "'", collapse = ", ")
  if (length(terms) == 1L) {
    sprintf("Random slope of %s for the random effects grouping factor '%s' removed -- Too few observations to estimate random slope of %s for random effects grouping factor '%s'.",
            ts, grp, ts, grp)
  } else {
    sprintf("Random slopes of %s for the random effects grouping factor '%s' removed -- Too few observations to estimate random slopes of %s for random effects grouping factor '%s'.",
            ts, grp, ts, grp)
  }
}

.mm_msg_added_re <- function(terms, grp) {
  ts <- paste0("'", terms, "'", collapse = ", ")
  if (length(terms) == 1L) {
    sprintf("Lower order random effects terms need to be specified in presence of the higher order random effects terms. Therefore, the following random effects term was added to the '%s' random effects grouping factor: %s.",
            grp, ts)
  } else {
    sprintf("Lower order random effects terms need to be specified in presence of the higher order random effects terms. Therefore, the following random effects terms were added to the '%s' random effects grouping factor: %s.",
            grp, ts)
  }
}

.mm_msg_missing_rows <- function(n) {
  if (n == 1L) "1 observation was removed due to missing values."
  else sprintf("%d observations were removed due to missing values.", n)
}

.mm_msg_glmm_type <- function(family, link) {
  fam_lbl <- switch(
    family,
    bernoulli        = "Bernoulli",
    binomial         = "binomial",
    gaussian         = "Gaussian",
    gamma            = "gamma",
    inverseGaussian  = "inverseGaussian",
    poisson          = "poisson",
    negativeBinomial = "negative binomial",
    beta             = "beta",
    family
  )
  sprintf("Generalized linear mixed model with %s family and %s link function.", fam_lbl, link)
}

.mm_msg_interpretability <- function(contrast) {
  if (identical(contrast, "treatment")) {
    "The intercept corresponds to the mean in the default factor category (factor level parameters are estimated with treatment contrast coding). Consequently, the estimates cannot be easily interpreted in the presence of interactions. Use estimated marginal means for obtaining estimates for each factor level/design cell or their differences."
  } else {
    "The intercept corresponds to the (unweighted) grand mean; for each factor with k levels, k - 1 parameters are estimated with sum contrast coding. Consequently, the estimates cannot be directly mapped to factor levels. Use estimated marginal means for obtaining estimates for each factor level/design cell or their differences."
  }
}

.mm_msg_interpretability_bayesian <- function() {
  "The intercept corresponds to the (unweighted) grand mean; for each factor with k levels, k - 1 parameters are estimated with orthonormal coding proposed by Rouder et al. (2012). Consequently, the estimates cannot be directly mapped to factor levels. Use estimated marginal means for obtaining estimates for each factor level/design cell or their differences."
}

.mm_msg_vovk_sellke <- function() {
  "Vovk-Sellke Maximum p-Ratio: Based on a two-sided p-value, the maximum possible odds in favor of H\u2081 over H\u2080 equals 1/(-e p log(p)) for p \u2264 .37 (Sellke, Bayarri, & Berger, 2001)."
}

.mm_msg_p_adj <- function(adj) {
  if (identical(adj, "none")) return("P-values are not adjusted.")
  lbl <- switch(
    adj,
    holm       = "Holm",
    hommel     = "Hommel",
    hochberg   = "Hochberg",
    mvt        = "Multivariate-t",
    tukey      = "Tukey",
    scheffe    = "Scheff\u00E9",
    bonferroni = "Bonferroni",
    adj
  )
  sprintf("P-values are adjusted using %s adjustment.", lbl)
}

.mm_friendly_fit_error <- function(err_msg) {
  if (grepl("(maxstephalfit) PIRLS step-halvings failed to reduce deviance in pwrssUpdate", err_msg, fixed = TRUE)) {
    return("The optimizer failed to find a solution. Probably due to quasi-separation in the data. Try removing some of the predictors.")
  }
  if (grepl("PIRLS loop resulted in NaN value", err_msg, fixed = TRUE)) {
    return("The optimizer failed to find a solution. Probably due to quasi-separation in the data or an overly complex model structure. Try removing some of the predictors.")
  }
  if (grepl("cannot find valid starting values: please specify some", err_msg, fixed = TRUE)) {
    return("The optimizer failed to find a solution due to invalid starting values.")
  }
  if (grepl("Downdated VtV is not positive definite", err_msg, fixed = TRUE)) {
    return("The optimizer failed to find a solution. Probably due to scaling issues or quasi-separation in the data. Try rescaling or removing some of the predictors.")
  }
  if (grepl("did not converge in (maxit) iterations", err_msg, fixed = TRUE)) {
    return("The optimizer failed to find a solution in the specified number of iterations.")
  }
  if (grepl("solve.default.*singular|Lapack routine.*singular", err_msg)) {
    return("The Kenward-Roger degrees of freedom approximation failed because the variance-covariance matrix is singular. Try using asymptotic or Satterthwaite degrees of freedom instead.")
  }
  if (grepl("Dropping columns failed to produce full column rank design matrix", err_msg, fixed = TRUE)) {
    return("The specified combination of factors does not produce an estimable model. A factor or combination of factors resulted in more levels than the effective sample size.")
  }
  err_msg
}

# ---- Formula & Random Effects Simplification (exact Classic parity, D11-safe) ----

.mm_simplify_terms <- function(terms) {
  if (length(terms) <= 1L) return(terms)
  split_terms <- lapply(terms, function(x) trimws(strsplit(x, "\\*")[[1L]]))
  keep <- rep(TRUE, length(terms))
  for (i in seq_along(terms)) {
    if (any(vapply(split_terms[-i], function(other) all(split_terms[[i]] %in% other), logical(1L)))) {
      keep[i] <- FALSE
    }
  }
  terms[keep]
}

.mm_added_re_terms <- function(terms, removed) {
  if (length(terms) <= 1L || length(removed) == 0L) return(character(0))
  split_terms   <- lapply(terms,   function(x) trimws(strsplit(x, "\\*")[[1L]]))
  split_removed <- lapply(removed, function(x) trimws(strsplit(x, "\\*")[[1L]]))
  added <- character(0)
  for (i in seq_along(removed)) {
    if (any(vapply(split_terms, function(st) all(split_removed[[i]] %in% st), logical(1L)))) {
      added <- c(added, paste(split_removed[[i]], collapse = "*"))
    }
  }
  added
}

.mm_build_model_formula <- function(fixed_terms_safe, include_intercept, random_effects_safe,
                                    df_safe, safe_to_display) {
  fe_strs <- .mm_simplify_terms(vapply(fixed_terms_safe, paste, character(1L), collapse = "*"))
  fe_rhs  <- paste(c(if (isTRUE(include_intercept)) "1" else "0", fe_strs), collapse = " + ")

  re_clauses <- character(0)
  notes <- character(0)

  for (re in random_effects_safe) {
    grp <- re$value
    grp_disp <- safe_to_display[[grp]] %||% grp

    temp_vars <- character(0)
    temp_rem  <- character(0)
    for (rc in re$randomComponents) {
      term_s <- paste(rc$value, collapse = "*")
      if (isTRUE(rc$randomSlopes)) temp_vars <- c(temp_vars, term_s)
      else temp_rem <- c(temp_rem, term_s)
    }
    has_int   <- "Intercept" %in% temp_vars
    temp_vars <- temp_vars[temp_vars != "Intercept"]
    temp_rem  <- temp_rem[temp_rem != "Intercept"]

    # Check #1: main effects that do not vary within any level of the grouping factor
    me_to_remove <- character(0)
    for (me in temp_vars[!grepl("*", temp_vars, fixed = TRUE)]) {
      tbl <- table(df_safe[[grp]], df_safe[[me]])
      if (all(apply(tbl, 1L, function(r) sum(r > 0L)) <= 1L)) {
        me_to_remove <- c(me_to_remove, me)
      }
    }
    if (length(me_to_remove) > 0L) {
      keep <- !vapply(temp_vars, function(tv) {
        any(strsplit(tv, "*", fixed = TRUE)[[1L]] %in% me_to_remove)
      }, logical(1L))
      temp_vars <- temp_vars[keep]
    }

    # Check #2: categorical interaction/slope terms with <= 1 obs per cell x group
    te_to_remove <- character(0)
    for (te in temp_vars) {
      parts <- strsplit(te, "*", fixed = TRUE)[[1L]]
      if (any(vapply(parts, function(p) is.numeric(df_safe[[p]]) && !is.factor(df_safe[[p]]), logical(1L)))) {
        next
      }
      tbl <- table(df_safe[, c(grp, parts), drop = FALSE])
      if (all(tbl <= 1L)) {
        te_to_remove <- c(te_to_remove, te)
      }
    }
    if (length(te_to_remove) > 0L) {
      te_parts_list <- lapply(te_to_remove, function(x) strsplit(x, "*", fixed = TRUE)[[1L]])
      keep <- !vapply(temp_vars, function(tv) {
        tv_p <- strsplit(tv, "*", fixed = TRUE)[[1L]]
        any(vapply(te_parts_list, function(tp) all(tp %in% tv_p), logical(1L)))
      }, logical(1L))
      te_to_remove <- unique(temp_vars[!keep])
      temp_vars <- temp_vars[keep]
    }

    re_added <- .mm_added_re_terms(temp_vars, temp_rem)
    re_terms <- .mm_simplify_terms(temp_vars)

    if (!has_int && length(re_terms) == 0L) {
      removed_disp <- vapply(c(me_to_remove, te_to_remove), .mm_format_effect_term,
                             character(1L), safe_to_display = safe_to_display)
      extra <- if (length(removed_disp) > 0L) {
        sprintf(" Note that the following random effects were removed because they could not be estimated from the data: %s.",
                paste0("'", removed_disp, "'", collapse = ", "))
      } else {
        ""
      }
      jaspNg::jasp_validation_error(sprintf(
        "At least one random effect needs to be specified for the '%s' random effect grouping factor.%s",
        grp_disp, extra
      ))
    }

    if (length(me_to_remove) > 0L) {
      disp_m <- vapply(me_to_remove, .mm_format_effect_term, character(1L), safe_to_display = safe_to_display)
      notes <- c(notes, .mm_msg_omitted_1(disp_m, grp_disp))
    }
    if (length(te_to_remove) > 0L) {
      disp_t <- vapply(te_to_remove, .mm_format_effect_term, character(1L), safe_to_display = safe_to_display)
      notes <- c(notes, .mm_msg_omitted_2(disp_t, grp_disp))
    }
    if (length(re_added) > 0L) {
      disp_a <- vapply(re_added, .mm_format_effect_term, character(1L), safe_to_display = safe_to_display)
      notes <- c(notes, .mm_msg_added_re(disp_a, grp_disp))
    }

    bar <- if (isTRUE(re$correlations) || length(re_terms) == 0L) "|" else "||"
    clause <- paste0(
      "(",
      if (has_int) "1" else "0",
      if (length(re_terms) > 0L) paste0("+", paste(re_terms, collapse = "+")) else "",
      bar,
      grp,
      ")"
    )
    re_clauses <- c(re_clauses, clause)
  }

  formula_str <- paste0("y ~ ", fe_rhs, " + ", paste(re_clauses, collapse = " + "))
  list(formula_str = formula_str, notes = notes)
}

# ---- Data preparation & D11 safe aliasing ----

.mm_prepare_data <- function(data, opts, kind = c("LMM", "GLMM", "BLMM", "BGLMM")) {
  kind <- match.arg(kind)
  is_glm  <- kind %in% c("GLMM", "BGLMM")
  is_freq <- kind %in% c("LMM", "GLMM")

  fixed_terms <- jaspNg::jasp_parse_model_terms(opts$fixed_effects, include_nuisance = FALSE)
  dep_col     <- opts$dependent
  agg_col     <- if (is_glm) opts$dependent_aggregation else ""
  random_vars <- opts$random_variables

  ready <- nzchar(dep_col) &&
    length(random_vars) > 0L &&
    (length(fixed_terms) > 0L || isTRUE(opts$include_intercept)) &&
    (!is_glm || !identical(opts$family, "binomial") || nzchar(agg_col))

  if (!ready) {
    extra <- character(0)
    if (nzchar(dep_col) && length(opts$fixed_variables) > 0L && length(random_vars) == 0L) {
      extra <- c(extra, "This analysis requires at least one random effects grouping factor to run.")
    }
    if (is_glm && identical(opts$family, "binomial") && !nzchar(agg_col)) {
      extra <- c(extra, "The 'Binomial (aggregated)' family requires the 'Number of trials' to be specified to run.")
    }
    hint <- if (length(extra) > 0L) {
      paste(extra, collapse = " ")
    } else {
      "Assign a Dependent Variable, Random Effects Grouping Factor(s), and Fixed Effects to run Mixed Models."
    }
    return(list(ready = FALSE, hint = hint))
  }

  if (!is_freq && (opts$mcmc_samples - 1L <= opts$mcmc_burnin)) {
    jaspNg::jasp_validation_error("The number of iterations must be at least 2 iterations higher than the burnin.")
  }

  fixed_vars <- unique(c(opts$fixed_variables, unlist(fixed_terms, use.names = FALSE)))
  fixed_vars <- fixed_vars[nzchar(fixed_vars)]
  req_cols <- unique(c(dep_col, if (nzchar(agg_col)) agg_col, fixed_vars, random_vars))

  raw_df   <- data$select(req_cols)$to_data_frame()
  raw_rids <- tryCatch(as.integer(data$row_ids()), error = function(e) seq_len(nrow(raw_df)))
  n_total  <- nrow(raw_df)

  ok <- rep(TRUE, n_total)
  for (cn in req_cols) {
    v <- raw_df[[cn]]
    ok <- ok & !is.na(v)
    if (is.numeric(v)) ok <- ok & is.finite(v)
  }
  df <- raw_df[ok, , drop = FALSE]
  rids <- raw_rids[ok]
  n_missing <- n_total - nrow(df)

  if (nrow(df) < max(2L, length(fixed_terms))) {
    jaspNg::jasp_validation_error("The dataset contains fewer observations than predictors (after excluding NAs/NaN/Inf).")
  }

  disp <- function(col) tryCatch(data$display_name(col), error = function(e) col)

  # Honor declared QML measurement types (nominal/ordinal vs scale) from fixedVariables
  var_types <- jaspNg::jasp_qml_type_map(opts, "fixed_variables")
  for (pc in c(
    .mm_parse_var_list(opts$plot_horizontal_axis),
    .mm_parse_var_list(opts$plot_separate_lines),
    .mm_parse_var_list(opts$plot_separate_plots)
  )) {
    if (nzchar(pc) && !nzchar(jaspNg::jasp_safe_lookup(var_types, pc, default = ""))) {
      var_types[[pc]] <- "nominal"
    }
  }
  is_categorical_col <- function(cn) {
    if (cn %in% random_vars) return(TRUE)
    vt <- jaspNg::jasp_safe_lookup(var_types, cn, default = "")
    if (vt %in% c("nominal", "ordinal")) return(TRUE)
    if (identical(vt, "scale")) return(FALSE)
    v <- df[[cn]]
    is.factor(v) || is.character(v) || is.logical(v)
  }

  # Check zero-variance / single-level variables (excluding dependentAggregation)
  col_opt_name <- function(cn) {
    if (identical(cn, dep_col)) "dependent"
    else if (cn %in% random_vars) "randomVariables"
    else "fixedVariables"
  }
  check_cols <- setdiff(req_cols, agg_col)
  for (cn in check_cols) {
    v <- df[[cn]]
    if (is_categorical_col(cn)) {
      if (length(unique(jaspNg::jasp_format_level(v))) < 2L) {
        jaspNg::jasp_validation_error(
          sprintf("Variable '%s' must have at least 2 levels.", disp(cn)),
          option = col_opt_name(cn),
          variable = disp(cn),
          code = "min_levels"
        )
      }
    } else {
      vn <- jaspNg::jasp_to_numeric(v)
      vvar <- jaspStatsNg::js_safe_var(vn, na.rm = FALSE)
      if (!all(is.finite(vn)) || !is.finite(vvar) || vvar == 0) {
        jaspNg::jasp_validation_error(
          sprintf("Variable '%s' has zero variance.", disp(cn)),
          option = col_opt_name(cn),
          variable = disp(cn),
          code = "min_numeric_levels"
        )
      }
    }
  }

  for (fv in fixed_vars) {
    if (is_categorical_col(fv) && length(unique(jaspNg::jasp_format_level(df[[fv]]))) >= nrow(df)) {
      jaspNg::jasp_validation_error(sprintf(
        "The categorical fixed effect '%s' must have fewer levels than the overall number of observations.", disp(fv)
      ))
    }
  }
  for (rv in random_vars) {
    if (length(unique(jaspNg::jasp_format_level(df[[rv]]))) >= nrow(df)) {
      jaspNg::jasp_validation_error(sprintf(
        "The random effects grouping factor '%s' must have fewer levels than the overall number of observations.", disp(rv)
      ))
    }
  }

  # Family checks & transformations
  binomial_success <- NULL
  coerce_dep <- function(col_val) {
    jaspNg::jasp_coerce_numeric(
      col_val,
      label     = disp(dep_col),
      allow_na  = FALSE,
      allow_inf = FALSE,
      option    = "dependent"
    )
  }

  if (is_glm) {
    fam_txt <- sub("\\.$", "", .mm_msg_glmm_type(opts$family, opts$link))
    y_col <- df[[dep_col]]
    if (identical(opts$family, "bernoulli")) {
      u_lvls <- sort(unique(y_col))
      if (length(u_lvls) != 2L) {
        jaspNg::jasp_validation_error(
          sprintf("%s requires that the dependent variable contains only two levels.", fam_txt),
          option = "dependent",
          variable = disp(dep_col)
        )
      }
      binomial_success <- as.character(u_lvls[2L])
      df[[dep_col]] <- as.numeric(as.character(y_col) == binomial_success)
    } else {
      y_num <- coerce_dep(y_col)
      if (opts$family %in% c("gamma", "inverseGaussian")) {
        if (any(y_num <= 0)) {
          jaspNg::jasp_validation_error(sprintf("%s requires that the dependent variable is positive.", fam_txt))
        }
      } else if (opts$family %in% c("negativeBinomial", "poisson")) {
        if (any(y_num < 0) || any(!.mm_is_wholenumber(y_num))) {
          jaspNg::jasp_validation_error(sprintf("%s requires that the dependent variable is an integer.", fam_txt))
        }
      } else if (identical(opts$family, "binomial")) {
        w_num <- jaspNg::jasp_coerce_numeric(
          df[[agg_col]],
          label     = disp(agg_col),
          allow_na  = FALSE,
          allow_inf = FALSE,
          option    = "dependentAggregation"
        )
        if (any(w_num <= 0) || any(!.mm_is_wholenumber(w_num))) {
          jaspNg::jasp_validation_error(sprintf("%s requires that the number of trials variable is a positive integer.", fam_txt))
        }
        if (all(.mm_is_wholenumber(y_num))) {
          if (any(y_num > w_num)) {
            jaspNg::jasp_validation_error(sprintf("%s requires that the number of successes is lower than the number of trials.", fam_txt))
          }
          y_num <- y_num / w_num
        }
        if (any(y_num < 0 | y_num > 1)) {
          jaspNg::jasp_validation_error(sprintf("%s requires that the dependent variable is between 0 and 1.", fam_txt))
        }
        if (any(!.mm_is_wholenumber(y_num * w_num))) {
          jaspNg::jasp_validation_error(sprintf("%s requires that the dependent variable is either the number or proportion of successes out of the number of trials.", fam_txt))
        }
        df[[agg_col]] <- w_num
      } else if (identical(opts$family, "beta")) {
        if (any(y_num <= 0 | y_num >= 1)) {
          jaspNg::jasp_validation_error(sprintf("%s requires that the dependent variable is strictly between 0 and 1.", fam_txt))
        }
      }
      df[[dep_col]] <- y_num
    }
  } else {
    df[[dep_col]] <- coerce_dep(df[[dep_col]])
  }

  # Short zero-padded ASCII aliases protect afex/lme4/stanova/emmeans from D11 tokens
  other_cols <- setdiff(req_cols, c(dep_col, if (nzchar(agg_col)) agg_col))
  safe_other <- if (length(other_cols) > 0L) sprintf("v%02d", seq_along(other_cols)) else character(0)
  orig_to_safe <- c(
    stats::setNames("y", dep_col),
    if (nzchar(agg_col)) stats::setNames("w", agg_col),
    stats::setNames(safe_other, other_cols)
  )
  safe_to_orig    <- stats::setNames(names(orig_to_safe), unname(orig_to_safe))
  safe_to_display <- stats::setNames(vapply(names(orig_to_safe), disp, character(1L)), unname(orig_to_safe))

  # Construct df_safe with fresh factors (NULL contrasts attribute — critical for stanova Pitfall #1)
  df_safe <- data.frame(y = df[[dep_col]], stringsAsFactors = FALSE)
  if (nzchar(agg_col)) df_safe$w <- as.numeric(df[[agg_col]])

  is_num_safe <- stats::setNames(rep(FALSE, length(other_cols)), safe_other)
  for (i in seq_along(other_cols)) {
    oc <- other_cols[i]
    sc <- safe_other[i]
    v  <- df[[oc]]
    if (is_categorical_col(oc)) {
      if (is.factor(v)) {
        df_safe[[sc]] <- jaspNg::jasp_to_factor(v)
      } else {
        vals_fmt <- jaspNg::jasp_format_level(v)
        lvls_fmt <- if (is.numeric(v)) {
          unique(jaspNg::jasp_format_level(sort(unique(v[!is.na(v)]))))
        } else {
          jaspNg::jasp_factor_levels(v, observed_only = TRUE)
        }
        df_safe[[sc]] <- jaspNg::jasp_to_factor(vals_fmt, levels = lvls_fmt)
      }
    } else {
      df_safe[[sc]] <- jaspNg::jasp_to_numeric(v)
      is_num_safe[[sc]] <- TRUE
    }
  }

  # Map fixed_terms & random_effects to safe names
  fixed_terms_safe <- Filter(function(x) length(x) > 0L, lapply(fixed_terms, function(comps) {
    unname(orig_to_safe[comps[comps %in% names(orig_to_safe)]])
  }))

  raw_re <- .mm_parse_random_effects(opts$random_effects, random_vars, fixed_terms)
  random_effects_safe <- list()
  for (re in raw_re) {
    grp_safe <- orig_to_safe[[re$value]]
    if (is.null(grp_safe) || !nzchar(grp_safe)) next
    rc_safe <- list()
    for (rc in re$randomComponents) {
      if (length(rc$value) == 1L && identical(rc$value, "Intercept")) {
        rc_safe[[length(rc_safe) + 1L]] <- list(value = "Intercept", randomSlopes = rc$randomSlopes)
      } else {
        sv <- unname(orig_to_safe[rc$value])
        sv <- sv[!is.na(sv)]
        if (length(sv) > 0L) {
          rc_safe[[length(rc_safe) + 1L]] <- list(value = sv, randomSlopes = rc$randomSlopes)
        }
      }
    }
    random_effects_safe[[length(random_effects_safe) + 1L]] <- list(
      value            = grp_safe,
      correlations     = re$correlations,
      randomComponents = rc_safe
    )
  }

  built <- .mm_build_model_formula(
    fixed_terms_safe    = fixed_terms_safe,
    include_intercept   = opts$include_intercept,
    random_effects_safe = random_effects_safe,
    df_safe             = df_safe,
    safe_to_display     = safe_to_display
  )

  list(
    ready            = TRUE,
    df_safe          = df_safe,
    rids             = as.integer(rids),
    n_missing        = as.integer(n_missing),
    binomial_success = binomial_success,
    orig_to_safe     = orig_to_safe,
    safe_to_orig     = safe_to_orig,
    safe_to_display  = safe_to_display,
    is_num_safe      = is_num_safe,
    fixed_vars_safe  = unname(orig_to_safe[fixed_vars[fixed_vars %in% names(orig_to_safe)]]),
    random_vars_safe = unname(orig_to_safe[random_vars[random_vars %in% names(orig_to_safe)]]),
    fixed_terms_safe = fixed_terms_safe,
    formula_str      = built$formula_str,
    formula_notes    = built$notes
  )
}

# ---- Shared Scaling, Family, Plot-Var, and Model Extraction Helpers ----

.mm_compute_y_scale <- function(df_safe, formula_str, is_gauss_id) {
  if (!isTRUE(is_gauss_id)) return(list(df = df_safe, y_scale = 1.0))
  dep_col <- trimws(strsplit(formula_str, "~", fixed = TRUE)[[1L]][1L])
  if (dep_col %in% names(df_safe) && is.numeric(df_safe[[dep_col]])) {
    y_raw <- as.numeric(df_safe[[dep_col]])
    y_spread <- max(abs(y_raw - jaspStatsNg::js_safe_mean(y_raw)))
    if (is.finite(y_spread) && y_spread > 0 && (y_spread < 1e-3 || y_spread > 1e3)) {
      df_safe[[dep_col]] <- y_raw / y_spread
      return(list(df = df_safe, y_scale = y_spread))
    }
  }
  list(df = df_safe, y_scale = 1.0)
}

.mm_extract_vc_ranef <- function(vc_raw, re_raw, res_sigma_raw, y_scale = 1.0) {
  var_corr <- lapply(seq_along(vc_raw), function(gi) {
    tv <- vc_raw[[gi]]
    list(
      group  = names(vc_raw)[gi],
      stddev = attr(tv, "stddev") * y_scale,
      corr   = if (length(attr(tv, "stddev")) > 1L) attr(tv, "correlation") else NULL
    )
  })
  res_sigma <- if (is.finite(res_sigma_raw)) as.numeric(res_sigma_raw) * y_scale else NA_real_
  ranef_list <- lapply(seq_along(re_raw), function(gi) {
    rdf <- as.data.frame(re_raw[[gi]])
    if (y_scale != 1.0) {
      for (ci in seq_along(rdf)) {
        if (is.numeric(rdf[[ci]])) rdf[[ci]] <- rdf[[ci]] * y_scale
      }
    }
    list(group = names(re_raw)[gi], df = rdf)
  })
  list(var_corr = var_corr, res_sigma = res_sigma, ranef_list = ranef_list)
}

.mm_compute_plot_vars <- function(opts, prep) {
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
  list(x_orig = x_orig, plot_vars_safe = plot_vars_safe, need_plot_emm = need_plot_emm)
}

.mm_build_r_family <- function(family, link) {
  switch(
    family,
    negativeBinomial = rstanarm::neg_binomial_2(link = link),
    beta             = mgcv::betar(link = link),
    bernoulli        = stats::binomial(link = link),
    binomial         = stats::binomial(link = link),
    gaussian         = stats::gaussian(link = link),
    gamma            = stats::Gamma(link = link),
    inverseGaussian  = stats::inverse.gaussian(link = link),
    poisson          = stats::poisson(link = link),
    jaspNg::jasp_validation_error(sprintf("Unsupported family '%s'.", family))
  )
}

# ---- Term / Level Display Formatters (zero raw token or safe-alias leaks) ----

.mm_format_effect_term <- function(term_raw, safe_to_display) {
  if (identical(term_raw, "(Intercept)") || identical(term_raw, "Intercept")) return("Intercept")
  jaspNg::jasp_format_term(term_raw, data = safe_to_display, sep = " \u273B ")
}

.mm_format_coef_term <- function(coef_raw, safe_vars, safe_to_display) {
  if (identical(coef_raw, "(Intercept)")) return("Intercept")
  # Decode afex::mixed(..., expand_re = TRUE) synthetic names: re1.v021 -> v021, re1.v011_by_v021 -> v011:v021
  cleaned_raw <- sub("^re[0-9]+\\.", "", as.character(coef_raw))
  cleaned_raw <- gsub("_by_", ":", cleaned_raw, fixed = TRUE)
  ord_vars <- safe_vars[order(nchar(safe_vars), decreasing = TRUE)]
  parts <- strsplit(cleaned_raw, ":", fixed = TRUE)[[1L]]
  formatted <- vapply(parts, function(p) {
    for (sv in ord_vars) {
      if (identical(p, sv)) return(jaspNg::jasp_safe_lookup(safe_to_display, sv, default = sv))
      if (startsWith(p, sv)) {
        lvl <- substring(p, nchar(sv) + 1L)
        lbl <- jaspNg::jasp_safe_lookup(safe_to_display, sv, default = sv)
        return(if (nzchar(lvl)) sprintf("%s (%s)", lbl, lvl) else lbl)
      }
    }
    p
  }, character(1L))
  paste(formatted, collapse = " \u273B ")
}

.mm_format_stanova_level <- function(raw_var_str, safe_vars, safe_to_display) {
  # stanova::summary.stanova emits space-delimited interaction strings like
  # "v01 Control v02 Pre", single terms "v01 Control", or comma-delimited "v01 Evening, v02 Morning".
  s <- trimws(as.character(raw_var_str)[1L])
  if (!nzchar(s) || length(safe_vars) == 0L) return(s)
  ord_vars <- safe_vars[order(nchar(safe_vars), decreasing = TRUE)]
  esc_vars <- gsub("([.^$|()*+?{}\\[\\]\\\\])", "\\\\\\1", ord_vars, perl = TRUE)
  pat <- paste0("(?<![A-Za-z0-9_])(", paste(esc_vars, collapse = "|"), ")(?![A-Za-z0-9_])")
  m <- gregexpr(pat, s, perl = TRUE)[[1L]]
  if (length(m) == 1L && m[1L] == -1L) return(s)
  lens <- attr(m, "match.length")
  n_m <- length(m)
  out_parts <- character(n_m)
  for (i in seq_len(n_m)) {
    sv <- substr(s, m[i], m[i] + lens[i] - 1L)
    val_start <- m[i] + lens[i]
    val_end <- if (i < n_m) m[i + 1L] - 1L else nchar(s)
    chunk <- if (val_start <= val_end) substr(s, val_start, val_end) else ""
    chunk <- trimws(sub(",\\s*$", "", trimws(chunk)))
    out_parts[i] <- if (nzchar(chunk)) chunk else jaspNg::jasp_safe_lookup(safe_to_display, sv, default = sv)
  }
  paste(out_parts, collapse = " \u273B ")
}

# ---- Shared Sample Sizes, Variance/Correlation, and Random Effects Emitters ----

.mm_build_sample_sizes_table <- function(nobs, ngrps, safe_to_display) {
  sz_cols <- list(jaspNg::jasp_col("observations", "Observations", "int"))
  sz_row  <- list(observations = jaspNg::jasp_cell_int(nobs))
  grp_names <- names(ngrps)
  for (gi in seq_along(grp_names)) {
    gn <- grp_names[gi]
    g_disp <- safe_to_display[[gn]] %||% gn
    ckey <- paste0("grp_", gi)
    sz_cols[[length(sz_cols) + 1L]] <- jaspNg::jasp_col(ckey, g_disp, "int", overtitle = "Levels of RE grouping factors")
    sz_row[[ckey]] <- jaspNg::jasp_cell_int(ngrps[[gn]])
  }
  jaspNg::jasp_report()$table(
    id      = "fit_summary/sample_sizes",
    title   = "Sample sizes",
    columns = sz_cols,
    rows    = list(sz_row)
  )
}

.mm_emit_variance_tables <- function(report, var_corr_list, res_sigma,
                                     safe_vars, safe_to_display,
                                     interp_note, include_residual = TRUE) {
  nodes <- list()
  for (gi in seq_along(var_corr_list)) {
    vc <- var_corr_list[[gi]]
    base_grp <- sub("\\.[0-9]+$", "", as.character(vc$group)[1L])
    grp_disp <- jaspNg::jasp_safe_lookup(safe_to_display, base_grp, default = base_grp)
    sds <- vc$stddev
    term_names <- vapply(names(sds), .mm_format_coef_term, character(1L),
                         safe_vars = safe_vars, safe_to_display = safe_to_display)

    ve_rows <- lapply(seq_along(sds), function(i) {
      list(
        variable = jaspNg::jasp_cell_str(term_names[i], default = ""),
        std      = jaspNg::jasp_cell_num(sds[i]),
        var      = jaspNg::jasp_cell_num(sds[i]^2)
      )
    })
    nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
      id        = paste0("variance_components/ve_", gi),
      title     = sprintf("%s: Variance Estimates", grp_disp),
      columns   = list(
        jaspNg::jasp_col("variable", "Term", "string"),
        jaspNg::jasp_col("std", "Std. Deviation", "number"),
        jaspNg::jasp_col("var", "Variance", "number")
      ),
      rows      = ve_rows,
      footnotes = interp_note
    )

    if (length(sds) > 1L && !is.null(vc$corr)) {
      cmat <- vc$corr
      ce_cols <- c(
        list(jaspNg::jasp_col("variable", "Term", "string")),
        lapply(seq_len(ncol(cmat)), function(j) jaspNg::jasp_col(paste0("v", j), term_names[j], "number"))
      )
      ce_rows <- lapply(seq_len(nrow(cmat)), function(i) {
        r <- list(variable = jaspNg::jasp_cell_str(term_names[i], default = ""))
        for (j in seq_len(ncol(cmat))) {
          r[[paste0("v", j)]] <- if (j <= i) jaspNg::jasp_cell_num(cmat[i, j]) else NULL
        }
        r
      })
      nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
        id        = paste0("variance_components/ce_", gi),
        title     = sprintf("%s: Correlation Estimates", grp_disp),
        columns   = ce_cols,
        rows      = ce_rows,
        footnotes = interp_note
      )
    }
  }

  if (isTRUE(include_residual) && is.finite(res_sigma)) {
    nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
      id      = "variance_components/residual",
      title   = "Residual Variance Estimates",
      columns = list(
        jaspNg::jasp_col("std", "Std. Deviation", "number"),
        jaspNg::jasp_col("var", "Variance", "number")
      ),
      rows    = list(list(std = jaspNg::jasp_cell_num(res_sigma), var = jaspNg::jasp_cell_num(res_sigma^2)))
    )
  }

  if (length(nodes) > 0L) {
    report$section("variance_components", "Variance/Correlation Estimates", nodes)
  }
}

.mm_emit_random_effects_tables <- function(report, ranef_list, safe_vars, safe_to_display) {
  if (length(ranef_list) == 0L) return(invisible(NULL))
  nodes <- list()
  for (gi in seq_along(ranef_list)) {
    item <- ranef_list[[gi]]
    base_grp <- sub("\\.[0-9]+$", "", as.character(item$group)[1L])
    grp_disp <- jaspNg::jasp_safe_lookup(safe_to_display, base_grp, default = base_grp)
    df_re <- item$df
    col_lbls <- vapply(colnames(df_re), .mm_format_coef_term, character(1L),
                       safe_vars = safe_vars, safe_to_display = safe_to_display)
    cols <- c(
      list(jaspNg::jasp_col("level", grp_disp, "string")),
      lapply(seq_len(ncol(df_re)), function(j) jaspNg::jasp_col(paste0("col", j), col_lbls[j], "number"))
    )
    rows <- lapply(seq_len(nrow(df_re)), function(r) {
      obj <- list(level = jaspNg::jasp_cell_str(rownames(df_re)[r], default = ""))
      for (j in seq_len(ncol(df_re))) obj[[paste0("col", j)]] <- jaspNg::jasp_cell_num(df_re[r, j])
      obj
    })
    nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
      id      = paste0("random_effects/re_", gi),
      title   = sprintf("%s: Random Effect Estimates", grp_disp),
      columns = cols,
      rows    = rows
    )
  }
  report$section("random_effects", "Random Effect Estimates", nodes)
}

# ---- Shared EMM & Trends Result Table Emitters ----

.mm_emit_grid_and_contrast_tables <- function(report, res, grid_df, prep, opts,
                                              is_freq, is_glm, is_trends) {
  if (is.null(res) || is.null(grid_df) || nrow(grid_df) == 0L) return(invisible(NULL))

  ci_level     <- if (is_trends) opts$trends_ci_level else opts$marginal_means_ci_level
  has_contrast <- isTRUE(if (is_trends) opts$trends_contrast else opts$marginal_means_contrast)
  df_opt       <- if (!is_glm && is_freq) (if (is_trends) opts$trends_df else opts$marginal_means_df) else "asymptotic"
  do_comp      <- is_freq && isTRUE(if (is_trends) opts$trends_comparison else opts$marginal_means_comparison)
  comp_with    <- if (is_freq) (if (is_trends) opts$trends_comparison_with else opts$marginal_means_comparison_with) else 0
  p_adj        <- if (is_freq) (if (is_trends) opts$trends_p_adjustment else opts$marginal_means_p_adjustment) else "none"
  use_vsmpr    <- is_freq && isTRUE(opts$vovk_sellke)
  show_df      <- is_freq && !is_glm && !identical(df_opt, "asymptotic")

  ci_pct <- round(100 * ci_level, 1)
  ci_ot  <- if (is_freq) sprintf("%s%% CI", ci_pct) else sprintf("%s%% HPD", ci_pct)
  vars   <- res$vars_safe
  tdf    <- res$test_df

  val_key   <- if (is_trends) "slope" else "estimate"
  val_title <- if (is_trends) {
    tr_lbl <- prep$safe_to_display[[res$trend_var_safe]] %||% res$trend_var_safe
    sprintf("%s (slope)", tr_lbl)
  } else if (is_freq) "Estimate" else "Median"

  cols <- list()
  if (has_contrast) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("number", "Row", "int")
  for (v in vars) {
    v_lbl <- prep$safe_to_display[[v]] %||% v
    v_typ <- if (isTRUE(prep$is_num_safe[[v]])) "number" else "string"
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col(v, v_lbl, v_typ)
  }
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col(val_key, val_title, "number")
  if (is_freq) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("se", "SE", "number")
    if (show_df) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("df", "df", "number")
  }
  cols <- c(cols, list(
    jaspNg::jasp_col("lowerCI", "Lower", "number", overtitle = ci_ot),
    jaspNg::jasp_col("upperCI", "Upper", "number", overtitle = ci_ot)
  ))
  if (do_comp && !is.null(tdf)) {
    cols <- c(cols, list(
      jaspNg::jasp_col("stat", if (res$stat_is_t) "t" else "z", "number"),
      jaspNg::jasp_col("pval", "p", "pvalue")
    ))
    if (use_vsmpr) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("vovkSellke", "VS-MPR", "number")
  }

  rows <- lapply(seq_len(nrow(grid_df)), function(i) {
    r <- list()
    if (has_contrast) r$number <- jaspNg::jasp_cell_int(i)
    for (v in vars) {
      r[[v]] <- if (isTRUE(prep$is_num_safe[[v]])) {
        jaspNg::jasp_cell_num(grid_df[[v]][i])
      } else {
        jaspNg::jasp_cell_str(grid_df[[v]][i], default = "")
      }
    }
    r[[val_key]] <- jaspNg::jasp_cell_num(grid_df[[val_key]][i])
    if (is_freq) {
      r$se <- jaspNg::jasp_cell_num(grid_df$SE[i])
      if (show_df) r$df <- jaspNg::jasp_cell_num(grid_df$df[i])
    }
    r$lowerCI <- jaspNg::jasp_cell_num(grid_df$lower[i])
    r$upperCI <- jaspNg::jasp_cell_num(grid_df$upper[i])
    if (do_comp && !is.null(tdf)) {
      r$stat <- jaspNg::jasp_cell_num(tdf$stat[i])
      r$pval <- jaspNg::jasp_cell_num(tdf$pval[i])
      if (use_vsmpr) r$vovkSellke <- jaspNg::jasp_cell_num(jaspStatsNg::js_vovk_sellke_mpr(tdf$pval[i]))
    }
    r
  })

  fns <- character(0)
  if (length(res$avgd_over) > 0L) {
    ao_disp <- vapply(res$avgd_over, function(a) prep$safe_to_display[[a]] %||% a, character(1L))
    fns <- c(fns, sprintf("Results are averaged over the levels of: %s.", paste(ao_disp, collapse = ", ")))
  }
  if (isTRUE(res$df_disabled)) {
    fns <- c(fns, "Estimation of degrees of freedom disabled (i.e., asymptotic results shown), because the number of observations is large. To force estimation, check corresponding option.")
  }
  if (is_glm) {
    on_resp <- !is_trends && isTRUE(opts$marginal_means_response)
    fns <- c(fns, if (on_resp) "Results are on the response scale." else "Results are not on the response scale and might be misleading.")
  }
  if (do_comp) {
    fns <- c(fns, sprintf("P-values correspond to test of null hypothesis against %s.", comp_with))
    if (use_vsmpr) fns <- c(fns, .mm_msg_vovk_sellke())
  }

  report$table(
    id        = if (is_trends) "trends" else "marginal_means",
    title     = if (is_trends) "Estimated Trends" else "Estimated Marginal Means",
    columns   = cols,
    rows      = rows,
    footnotes = fns
  )

  if (has_contrast && !is.null(res$contrast_df) && nrow(res$contrast_df) > 0L) {
    cdf <- res$contrast_df
    est_lbl <- if (is_trends) {
      "Estimate"
    } else {
      switch(res$contrast_est_name %||% "estimate", odds.ratio = "Odds Ratio", ratio = "Ratio", "Estimate")
    }
    ccols <- list(
      jaspNg::jasp_col("contrast", "", "string"),
      jaspNg::jasp_col("estimate", est_lbl, "number")
    )
    if (is_freq) {
      ccols <- c(ccols, list(
        jaspNg::jasp_col("se", "SE", "number"),
        jaspNg::jasp_col("df", "df", "number")
      ))
    }
    ccols <- c(ccols, list(
      jaspNg::jasp_col("lowerCI", "Lower", "number", overtitle = ci_ot),
      jaspNg::jasp_col("upperCI", "Upper", "number", overtitle = ci_ot)
    ))
    if (is_freq) {
      ccols <- c(ccols, list(
        jaspNg::jasp_col("stat", if (isTRUE(res$contrast_stat_is_t)) "t" else "z", "number"),
        jaspNg::jasp_col("pval", "p", "pvalue")
      ))
      if (use_vsmpr) ccols[[length(ccols) + 1L]] <- jaspNg::jasp_col("vovkSellke", "VS-MPR", "number")
    }
    crows <- lapply(seq_len(nrow(cdf)), function(i) {
      r <- list(
        contrast = jaspNg::jasp_cell_str(cdf$contrast[i], default = ""),
        estimate = jaspNg::jasp_cell_num(cdf$estimate[i])
      )
      if (is_freq) {
        r$se <- jaspNg::jasp_cell_num(cdf$SE[i])
        r$df <- jaspNg::jasp_cell_num(cdf$df[i])
      }
      r$lowerCI <- jaspNg::jasp_cell_num(cdf$lower[i])
      r$upperCI <- jaspNg::jasp_cell_num(cdf$upper[i])
      if (is_freq) {
        r$stat <- jaspNg::jasp_cell_num(cdf$stat[i])
        r$pval <- jaspNg::jasp_cell_num(cdf$pval[i])
        if (use_vsmpr) r$vovkSellke <- jaspNg::jasp_cell_num(jaspStatsNg::js_vovk_sellke_mpr(cdf$pval[i]))
      }
      r
    })
    cfns <- character(0)
    if (is_freq) {
      cfns <- c(cfns, .mm_msg_p_adj(p_adj))
      if (use_vsmpr) cfns <- c(cfns, .mm_msg_vovk_sellke())
    }
    if (!is_trends && is_glm) {
      cfns <- c(cfns, if (isTRUE(opts$marginal_means_response)) "Results are on the response scale." else "Results are not on the response scale and might be misleading.")
    }
    report$table(
      id        = if (is_trends) "contrasts_trends" else "contrasts_means",
      title     = if (is_trends) "Contrasts (Trends)" else "Contrasts",
      columns   = ccols,
      rows      = crows,
      footnotes = cfns
    )
  }
}

.mm_emit_emm_tables <- function(report, emm_res, prep, opts, is_freq, is_glm) {
  .mm_emit_grid_and_contrast_tables(report, emm_res, emm_res$emm_df, prep, opts,
                                    is_freq = is_freq, is_glm = is_glm, is_trends = FALSE)
}

.mm_emit_trends_tables <- function(report, tr_res, prep, opts, is_freq, is_glm) {
  .mm_emit_grid_and_contrast_tables(report, tr_res, tr_res$tr_df, prep, opts,
                                    is_freq = is_freq, is_glm = is_glm, is_trends = TRUE)
}

# ---- Shared CAS Box & Formula-Env Hygiene for merMod / emmGrid ----

.mm_wrap_cas_box <- function(obj) {
  structure(list(obj = obj), class = "jasp_mm_mer_box")
}

#' @export
jasp_cas_encode.jasp_mm_mer_box <- function(x) {
  # JCAS1 + .TAG_R_QS2_ZSTD (11L): lme4 merMod objects carry Rcpp @resp/@pp Ptr
  # externalptrs (and emmGrid Satterthwaite/KR objects hold merMod in @dfargs$object)
  # that qs2 serializes safely as nil pointers and lme4 rebuilds lazily on use.
  c(charToRaw("JCAS1"), as.raw(11L), qs2::qs_serialize(x, compress_level = 3L))
}

# S4-aware wrapper for lme4 merMod objects (`jasp_strip_model_env` skips S4 slots).
.mm_strip_mer_env <- function(fm) {
  if (!isS4(fm)) return(jaspNg::jasp_strip_model_env(fm))
  for (sn in intersect(methods::slotNames(fm), c("call", "frame"))) {
    methods::slot(fm, sn) <- jaspNg::jasp_strip_model_env(methods::slot(fm, sn))
  }
  fm
}

# ---- Shared emmeans Extraction (Freq & Bayes) ----

.mm_compute_at_list <- function(df_safe, is_num_safe, vars_safe, sd_mult) {
  at_list <- list()
  for (v in vars_safe) {
    if (isTRUE(is_num_safe[[v]])) {
      ms <- jaspStatsNg::js_safe_mean_and_std(df_safe[[v]])
      at_list[[v]] <- ms$mean + c(-1, 0, 1) * sd_mult * ms$sd
    }
  }
  at_list
}

.mm_with_emm_df_limits <- function(is_freq, is_glm, force_df, expr) {
  if (!is_glm && is_freq) {
    lim <- if (isTRUE(force_df)) Inf else 3000
    old_emm <- emmeans::emm_options(pbkrtest.limit = lim, lmerTest.limit = lim)
    on.exit(do.call(emmeans::emm_options, old_emm), add = TRUE)
  }
  force(expr)
}

.mm_check_df_disabled <- function(grid_obj, is_freq, is_glm, df_method) {
  if (is_glm || !is_freq) return(FALSE)
  actual_df_mesg <- tryCatch(tolower(as.character(attr(grid_obj@dffun, "mesg") %||% "")), error = function(e) "")
  req_df <- tolower(if (identical(df_method, "kenwardRoger")) "kenward-roger" else df_method)
  nzchar(actual_df_mesg) && !identical(req_df, actual_df_mesg) && !identical(req_df, "asymptotic")
}

.mm_build_emm_grid <- function(model_obj, vars_safe, at_list, is_freq, is_glm,
                               df_method = "asymptotic", force_df = FALSE,
                               use_response = TRUE) {
  .mm_with_emm_df_limits(is_freq, is_glm, force_df, {
    emm_args <- list(object = model_obj, specs = vars_safe)
    if (length(at_list) > 0L) emm_args$at <- at_list
    if (!is_glm && is_freq) {
      emm_args$lmer.df <- if (identical(df_method, "kenwardRoger")) "kenward-roger" else df_method
    }
    if (is_glm && isTRUE(use_response)) emm_args$type <- "response"
    .mm_suppress_known_noise(do.call(emmeans::emmeans, emm_args))
  })
}

.mm_summarize_emm_grid <- function(emm, vars_safe, is_num_safe, ci_level,
                                   is_freq, is_glm, df_method = "asymptotic") {
  tab <- as.data.frame(summary(emm, level = as.numeric(ci_level)[1L]))
  if (is_freq) {
    se_idx  <- grep("^SE$", colnames(tab))[1L]
    est_col <- tab[, se_idx - 1L]
    se_col  <- tab[, "SE"]
    df_col  <- if ("df" %in% colnames(tab)) tab[, "df"] else rep(NA_real_, nrow(tab))
  } else {
    est_col <- tab[, ncol(tab) - 2L]
    se_col  <- rep(NA_real_, nrow(tab))
    df_col  <- rep(NA_real_, nrow(tab))
  }

  emm_df <- tab[, vars_safe, drop = FALSE]
  for (v in vars_safe) {
    if (!isTRUE(is_num_safe[[v]])) emm_df[[v]] <- as.character(emm_df[[v]])
  }
  emm_df$estimate <- as.numeric(est_col)
  emm_df$SE       <- as.numeric(se_col)
  emm_df$df       <- as.numeric(df_col)
  emm_df$lower    <- as.numeric(tab[, ncol(tab) - 1L])
  emm_df$upper    <- as.numeric(tab[, ncol(tab)])

  list(
    vars_safe   = vars_safe,
    emm_df      = emm_df,
    avgd_over   = as.character(emm@misc$avgd.over %||% character(0)),
    df_disabled = .mm_check_df_disabled(emm, is_freq, is_glm, df_method)
  )
}

.mm_build_trends_grid <- function(model_obj, df_safe, trend_var_safe, vars_safe, at_list,
                                  is_freq, is_glm, df_method = "asymptotic", force_df = FALSE) {
  .mm_with_emm_df_limits(is_freq, is_glm, force_df, {
    tr_args <- list(object = model_obj, data = df_safe, specs = vars_safe, var = trend_var_safe)
    if (length(at_list) > 0L) tr_args$at <- at_list
    if (!is_glm && is_freq) {
      tr_args$lmer.df <- if (identical(df_method, "kenwardRoger")) "kenward-roger" else df_method
    }
    .mm_suppress_known_noise(do.call(emmeans::emtrends, tr_args))
  })
}

.mm_summarize_trends_grid <- function(emt, trend_var_safe, is_num_safe, ci_level,
                                      is_freq, is_glm, df_method = "asymptotic") {
  tab <- as.data.frame(summary(emt, level = as.numeric(ci_level)[1L]))
  tr_idx <- grep("\\.trend$", colnames(tab))[1L]
  mod_cols <- colnames(tab)[seq_len(tr_idx - 1L)]

  tr_df <- tab[, mod_cols, drop = FALSE]
  for (v in mod_cols) {
    if (!isTRUE(is_num_safe[[v]])) tr_df[[v]] <- as.character(tr_df[[v]])
  }
  tr_df$slope <- as.numeric(tab[, tr_idx])
  tr_df$SE    <- if (is_freq) as.numeric(tab[, "SE"]) else rep(NA_real_, nrow(tab))
  tr_df$df    <- if (is_freq && "df" %in% colnames(tab)) as.numeric(tab[, "df"]) else rep(NA_real_, nrow(tab))
  tr_df$lower <- as.numeric(tab[, ncol(tab) - 1L])
  tr_df$upper <- as.numeric(tab[, ncol(tab)])

  list(
    trend_var_safe = trend_var_safe,
    vars_safe      = mod_cols,
    tr_df          = tr_df,
    avgd_over      = as.character(emt@misc$avgd.over %||% character(0)),
    df_disabled    = .mm_check_df_disabled(emt, is_freq, is_glm, df_method)
  )
}

.mm_test_emm_grid <- function(grid, comp_null) {
  td <- as.data.frame(.mm_suppress_known_noise(emmeans::test(grid, null = comp_null)))
  rat_idx <- grep("ratio$", colnames(td))[1L]
  list(
    stat_is_t = grepl("t\\.ratio", colnames(td)[rat_idx]),
    test_df = data.frame(
      stat = as.numeric(td[, rat_idx]),
      pval = as.numeric(td[, "p.value"]),
      stringsAsFactors = FALSE
    )
  )
}

.mm_contrast_raw_freq <- function(grid, contrs_named, is_glm, use_response, p_adj = "none", is_trends = FALSE) {
  grid_obj <- if (!is_trends && is_glm && isTRUE(use_response)) emmeans::regrid(grid) else grid
  ct_obj <- tryCatch(
    .mm_suppress_known_noise(emmeans::contrast(grid_obj, method = contrs_named, adjust = p_adj)),
    error = function(e) NULL
  )
  if (is.null(ct_obj)) return(NULL)
  cdf_raw <- as.data.frame(summary(ct_obj))
  se_i <- grep("^SE$", colnames(cdf_raw))[1L]
  rat_i <- grep("ratio$", colnames(cdf_raw))[1L]
  list(
    est_name  = if (is_trends) "estimate" else colnames(cdf_raw)[se_i - 1L],
    stat_is_t = grepl("t\\.ratio", colnames(cdf_raw)[rat_i]),
    raw_df = data.frame(
      contrast = names(contrs_named),
      estimate = as.numeric(cdf_raw[, se_i - 1L]),
      SE       = as.numeric(cdf_raw[, "SE"]),
      df       = as.numeric(cdf_raw[, "df"]),
      stat     = as.numeric(cdf_raw[, rat_i]),
      pval     = as.numeric(cdf_raw[, "p.value"]),
      stringsAsFactors = FALSE
    )
  )
}

.mm_finalize_contrast_freq_df <- function(raw_df, ci_level, p_adj = NULL) {
  if (is.null(raw_df) || nrow(raw_df) == 0L) return(NULL)
  ci_lvl <- as.numeric(ci_level)[1L]
  q_lo <- stats::qt(0.5 - 0.5 * ci_lvl, df = raw_df$df)
  q_hi <- stats::qt(0.5 + 0.5 * ci_lvl, df = raw_df$df)
  pv <- if (!is.null(p_adj)) jaspStatsNg::js_p_adjust(raw_df$pval, method = p_adj) else raw_df$pval
  data.frame(
    contrast = raw_df$contrast,
    estimate = raw_df$estimate,
    SE       = raw_df$SE,
    df       = raw_df$df,
    lower    = raw_df$estimate + q_lo * raw_df$SE,
    upper    = raw_df$estimate + q_hi * raw_df$SE,
    stat     = raw_df$stat,
    pval     = as.numeric(pv),
    stringsAsFactors = FALSE
  )
}

.mm_contrast_raw_bayes <- function(grid, contrs_named, is_glm, use_response, is_trends = FALSE) {
  grid_obj <- if (!is_trends && is_glm && isTRUE(use_response)) emmeans::regrid(grid) else grid
  tryCatch(
    .mm_suppress_known_noise(emmeans::contrast(grid_obj, method = contrs_named)),
    error = function(e) NULL
  )
}

.mm_summarize_contrast_bayes_obj <- function(ct_obj, cname, ci_level, is_trends = FALSE) {
  if (is.null(ct_obj)) return(NULL)
  cdf_raw <- as.data.frame(summary(ct_obj, level = as.numeric(ci_level)[1L]))
  list(
    est_name = if (is_trends) "estimate" else colnames(cdf_raw)[ncol(cdf_raw) - 2L],
    row_df = data.frame(
      contrast = cname,
      estimate = as.numeric(cdf_raw[, ncol(cdf_raw) - 2L]),
      lower    = as.numeric(cdf_raw[, ncol(cdf_raw) - 1L]),
      upper    = as.numeric(cdf_raw[, ncol(cdf_raw)]),
      stringsAsFactors = FALSE
    )
  )
}
