# Regression tests for extreme-scale (1e99 / 1e-100) Gaussian outcomes in `jaspMixedModelsNg`.

test_that("MixedModelsLMM stays scale-invariant on 1e99 and 1e-100 outcomes", {
  set.seed(303)
  n <- 60L
  subj <- factor(rep(paste0("S", 1:6), each = 10L))
  cond <- factor(rep(c("A", "B"), times = 30L))
  re   <- rep(rnorm(6, sd = 0.8), each = 10L)
  y0   <- 2.0 + 0.7 * (cond == "B") + re + rnorm(n, sd = 0.9)
  df <- data.frame(
    y_base   = y0,
    y_wide   = y0 * 1e99,
    y_narrow = y0 * 1e-100,
    cond     = cond,
    subj     = subj
  )

  mk_lmm <- function(dep) {
    list(
      dependent = dep, fixed_variables = list("cond"), random_variables = list("subj"),
      fixed_effects = list(list(components = list("cond"))),
      random_effects = list(list(
        value = "subj", correlations = TRUE,
        randomComponents = list(list(value = "Intercept", randomSlopes = TRUE))
      )),
      fixed_effect_estimate = TRUE, variance_correlation_estimate = TRUE, model_summary = TRUE
    )
  }

  rb <- jaspNg::jasp_test_run(jaspMixedModelsNg::MixedModelsLMM, df, mk_lmm("y_base"))
  rw <- jaspNg::jasp_test_run(jaspMixedModelsNg::MixedModelsLMM, df, mk_lmm("y_wide"))
  rn <- jaspNg::jasp_test_run(jaspMixedModelsNg::MixedModelsLMM, df, mk_lmm("y_narrow"))

  for (re_res in list(rw, rn)) {
    scale_f <- if (identical(re_res, rw)) 1e99 else 1e-100
    expect_true(is.finite(re_res$table("anova_summary")$rows[[1L]]$pval))
    expect_equal(re_res$table("anova_summary")$rows[[1L]]$pval,
                 rb$table("anova_summary")$rows[[1L]]$pval, tolerance = 1e-4)
    feb <- rb$table("fixed_effects")$rows
    fee <- re_res$table("fixed_effects")$rows
    for (i in seq_along(feb)) {
      expect_true(is.finite(fee[[i]]$df) && is.finite(fee[[i]]$pval))
      expect_equal(fee[[i]]$df, feb[[i]]$df, tolerance = 1e-3)
      expect_equal(fee[[i]]$pval, feb[[i]]$pval, tolerance = 1e-4)
      expect_equal(fee[[i]]$est / scale_f, feb[[i]]$est, tolerance = 1e-4)
    }
  }
})

test_that("MixedModelsBLMM produces finite diagnostics (R-hat, ESS) on 1e-100 outcome", {
  set.seed(304)
  n <- 50L
  subj <- factor(rep(paste0("S", 1:5), each = 10L))
  cond <- factor(rep(c("A", "B"), times = 25L))
  y0   <- 1.0 + 0.5 * (cond == "B") + rnorm(n)
  df <- data.frame(y_narrow = y0 * 1e-100, cond = cond, subj = subj)

  r_blmm <- jaspNg::jasp_test_run(jaspMixedModelsNg::MixedModelsBLMM, df, list(
    dependent = "y_narrow", fixed_variables = list("cond"), random_variables = list("subj"),
    fixed_effects = list(list(components = list("cond"))),
    random_effects = list(list(
      value = "subj", correlations = TRUE,
      randomComponents = list(list(value = "Intercept", randomSlopes = TRUE))
    )),
    mcmc_burnin = 30L, mcmc_samples = 60L, mcmc_chains = 1L, set_seed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_blmm$document)
  t1 <- r_blmm$table("stanova/term_1")$rows[[1L]]
  expect_true(is.finite(t1$rhat) && is.finite(t1$ess_bulk) && is.finite(t1$ess_tail))
})
