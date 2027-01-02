# Comprehensive 4-layer test suite for `jaspMixedModelsNg` (all 4 analyses).

test_that("Layer 0: jasp_check() and common QML option coverage pass with 0 warnings", {
  warns <- jaspNg::jasp_check(jaspMixedModelsNg::MODULE, check_qml_options = TRUE)
  expect_equal(warns, character(0))

  # Verify every control in inst/qml/common/*.qml is also covered by schemas
  common_dir <- file.path(jaspMixedModelsNg::MODULE$ui_dir, "qml", "common")
  common_files <- list.files(common_dir, pattern = "\\.qml$", full.names = TRUE)
  expect_true(length(common_files) >= 5L)

  extract_names <- function(path) {
    txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
    txt <- gsub("\\bAvailableVariablesList\\s*\\{[^}]*\\}", "", txt, perl = TRUE)
    m <- gregexpr('\\bname\\s*:\\s*"([^"]+)"', txt, perl = TRUE)
    hits <- regmatches(txt, m)[[1L]]
    unique(sub('^.*name\\s*:\\s*"([^"]+)".*$', "\\1", hits, perl = TRUE))
  }

  lmm_acc   <- jaspNg::options_accepted_names(attr(jaspMixedModelsNg::MixedModelsLMM, "jasp_analysis")$options)
  blmm_acc  <- jaspNg::options_accepted_names(attr(jaspMixedModelsNg::MixedModelsBLMM, "jasp_analysis")$options)

  for (cf in common_files) {
    bn <- basename(cf)
    ctrls <- setdiff(extract_names(cf), "allVariablesList")
    acc <- if (bn %in% c("MixedModelsBOptions.qml", "MixedModelsMCMCDiagnostics.qml")) blmm_acc else lmm_acc
    missing_c <- setdiff(ctrls, acc)
    expect_equal(missing_c, character(0), info = paste("Missing common QML controls in", bn))
  }

  # Default/empty options should return valid hint callouts on all 4 analyses
  df <- utils::read.csv(testthat::test_path("fixtures/larks_and_owls.csv"), stringsAsFactors = FALSE)
  for (aname in names(jaspMixedModelsNg::MODULE$analyses)) {
    r0 <- jaspNg::jasp_test_run(jaspMixedModelsNg::MODULE$analyses[[aname]], df, list())
    jaspNg::expect_valid_document(r0$document)
    expect_true("hint" %in% r0$node_ids)
  }
})

test_that("Layer 1: Classic JASP oracle parity across ALL 4 analyses (6 cases)", {
  oracle <- jsonlite::fromJSON(
    testthat::test_path("fixtures/classic_mixed_models_oracle.json"),
    simplifyVector = FALSE
  )
  larks_df <- utils::read.csv(testthat::test_path("fixtures/larks_and_owls.csv"), stringsAsFactors = FALSE)
  bin_df   <- utils::read.csv(testthat::test_path("fixtures/mixed_binary.csv"), stringsAsFactors = FALSE)

  td <- tempfile("jasp_mm_oracle_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  ds_larks <- jaspNg::jasp_dataset_from_df(larks_df, file.path(td, "larks.arrow"))
  ds_bin   <- jaspNg::jasp_dataset_from_df(bin_df, file.path(td, "bin.arrow"))

  num_or_na <- function(x) {
    if (is.null(x) || length(x) == 0L || identical(x, "")) return(NA_real_)
    suppressWarnings(as.numeric(x))
  }
  expect_num <- function(got, want, tol = 1e-5, info = "") {
    g <- num_or_na(got); w <- num_or_na(want)
    if (is.na(w)) {
      expect_true(is.na(g), info = paste(info, "expected NA, got", format(g)))
    } else {
      expect_equal(g, w, tolerance = tol, info = paste(info, "got", format(g), "want", format(w)))
    }
  }

  run_case <- function(cname) {
    cobj <- oracle$cases[[cname]]
    fn <- jaspMixedModelsNg::MODULE$analyses[[cobj$analysis]]
    ds <- if (identical(cobj$dataset, "mixed_binary.csv")) ds_bin else ds_larks
    res <- jaspNg::jasp_test_run(fn, ds, cobj$options)
    jaspNg::expect_valid_document(res$document)
    list(cobj = cobj, res = res)
  }

  # 1. lmm_satterthwaite
  r1 <- run_case("lmm_satterthwaite")
  co1 <- r1$cobj$tables
  nt1_anova <- r1$res$table("anova_summary")$rows
  oo1_anova <- co1$anovaSummary$rows
  expect_equal(length(nt1_anova), length(oo1_anova))
  for (i in seq_along(oo1_anova)) {
    expect_identical(as.character(nt1_anova[[i]]$df), as.character(oo1_anova[[i]]$df))
    expect_num(nt1_anova[[i]]$stat, oo1_anova[[i]]$F, 1e-5, paste("lmm_s F", i))
    expect_num(nt1_anova[[i]]$pval, oo1_anova[[i]]$p, 1e-5, paste("lmm_s p", i))
  }
  nt1_fe <- r1$res$table("fixed_effects")$rows
  oo1_fe <- co1$fixedEffects$rows
  expect_equal(length(nt1_fe), length(oo1_fe))
  for (i in seq_along(oo1_fe)) {
    expect_num(nt1_fe[[i]]$estimate, oo1_fe[[i]]$estimate, 1e-5, paste("lmm_s FE est", i))
    expect_num(nt1_fe[[i]]$se, oo1_fe[[i]]$se, 1e-5, paste("lmm_s FE se", i))
    expect_num(nt1_fe[[i]]$df, oo1_fe[[i]]$df, 1e-4, paste("lmm_s FE df", i))
    expect_num(nt1_fe[[i]]$stat, oo1_fe[[i]]$t, 1e-5, paste("lmm_s FE t", i))
    expect_num(nt1_fe[[i]]$pval, oo1_fe[[i]]$p, 1e-5, paste("lmm_s FE p", i))
  }
  nt1_ve  <- r1$res$table("variance_components/ve_1")$rows[[1L]]
  nt1_res <- r1$res$table("variance_components/residual")$rows[[1L]]
  oo1_vc  <- co1$varianceComponents$rows
  expect_num(nt1_ve$std, oo1_vc[[1L]]$std, 1e-5, "lmm_s VC subj std")
  expect_num(nt1_ve$var, oo1_vc[[1L]]$var, 1e-5, "lmm_s VC subj var")
  expect_num(nt1_res$std, oo1_vc[[2L]]$std, 1e-5, "lmm_s VC res std")
  expect_num(nt1_res$var, oo1_vc[[2L]]$var, 1e-5, "lmm_s VC res var")

  nt1_fit <- r1$res$table("fit_summary/fit_statistics")$rows[[1L]]
  nt1_sz  <- r1$res$table("fit_summary/sample_sizes")$rows[[1L]]
  oo1_fit <- co1$fitStatistics$rows[[1L]]
  expect_num(nt1_fit$devianceREML, oo1_fit$devianceREML, 1e-5, "lmm_s REML")
  expect_num(nt1_fit$loglik, oo1_fit$loglik, 1e-5, "lmm_s loglik")
  expect_num(nt1_fit$df, oo1_fit$df, 1e-12, "lmm_s df")
  expect_num(nt1_fit$aic, oo1_fit$aic, 1e-5, "lmm_s AIC")
  expect_num(nt1_fit$bic, oo1_fit$bic, 1e-5, "lmm_s BIC")
  expect_num(nt1_sz$observations, oo1_fit$nobs, 1e-12, "lmm_s nobs")
  expect_num(nt1_sz$grp_1, oo1_fit$ngrp_Subject, 1e-12, "lmm_s ngrp")

  nt1_mm <- r1$res$table("marginal_means")$rows
  oo1_mm <- co1$marginalMeans$rows
  expect_equal(length(nt1_mm), length(oo1_mm))
  for (i in seq_along(oo1_mm)) {
    expect_identical(nt1_mm[[i]]$v01, oo1_mm[[i]]$Chronotype)
    expect_num(nt1_mm[[i]]$estimate, oo1_mm[[i]]$emmean, 1e-5, paste("lmm_s MM est", i))
    expect_num(nt1_mm[[i]]$se, oo1_mm[[i]]$SE, 1e-5, paste("lmm_s MM SE", i))
    expect_num(nt1_mm[[i]]$df, oo1_mm[[i]]$df, 1e-4, paste("lmm_s MM df", i))
    expect_num(nt1_mm[[i]]$lowerCI, oo1_mm[[i]]$lower.CL, 1e-5, paste("lmm_s MM lo", i))
    expect_num(nt1_mm[[i]]$upperCI, oo1_mm[[i]]$upper.CL, 1e-5, paste("lmm_s MM hi", i))
  }

  # 2. lmm_kr
  r2 <- run_case("lmm_kr")
  nt2_anova <- r2$res$table("anova_summary")$rows
  oo2_anova <- r2$cobj$tables$anovaSummary$rows
  expect_equal(length(nt2_anova), length(oo2_anova))
  for (i in seq_along(oo2_anova)) {
    expect_identical(as.character(nt2_anova[[i]]$df), as.character(oo2_anova[[i]]$df))
    expect_num(nt2_anova[[i]]$stat, oo2_anova[[i]]$F, 1e-5, paste("lmm_kr F", i))
    expect_num(nt2_anova[[i]]$pval, oo2_anova[[i]]$p, 1e-5, paste("lmm_kr p", i))
  }

  # 3. glmm_poisson
  r3 <- run_case("glmm_poisson")
  co3 <- r3$cobj$tables
  nt3_anova <- r3$res$table("anova_summary")$rows
  oo3_anova <- co3$anovaSummary$rows
  expect_equal(length(nt3_anova), length(oo3_anova))
  for (i in seq_along(oo3_anova)) {
    expect_num(nt3_anova[[i]]$df, oo3_anova[[i]]$df, 1e-12, paste("glmm_p df", i))
    expect_num(nt3_anova[[i]]$stat, oo3_anova[[i]]$Chisq, 1e-4, paste("glmm_p Chi2", i))
    expect_num(nt3_anova[[i]]$pval, oo3_anova[[i]]$p, 1e-5, paste("glmm_p p", i))
  }
  nt3_fe <- r3$res$table("fixed_effects")$rows
  oo3_fe <- co3$fixedEffects$rows
  expect_equal(length(nt3_fe), length(oo3_fe))
  for (i in seq_along(oo3_fe)) {
    expect_num(nt3_fe[[i]]$estimate, oo3_fe[[i]]$estimate, 1e-4, paste("glmm_p FE est", i))
    expect_num(nt3_fe[[i]]$se, oo3_fe[[i]]$se, 1e-4, paste("glmm_p FE se", i))
    expect_num(nt3_fe[[i]]$stat, oo3_fe[[i]]$z, 1e-4, paste("glmm_p FE z", i))
    expect_num(nt3_fe[[i]]$pval, oo3_fe[[i]]$p, 1e-5, paste("glmm_p FE p", i))
  }
  nt3_ve <- r3$res$table("variance_components/ve_1")$rows[[1L]]
  oo3_vc <- co3$varianceComponents$rows[[1L]]
  expect_num(nt3_ve$std, oo3_vc$std, 1e-4, "glmm_p VC std")
  expect_num(nt3_ve$var, oo3_vc$var, 1e-4, "glmm_p VC var")
  nt3_fit <- r3$res$table("fit_summary/fit_statistics")$rows[[1L]]
  oo3_fit <- co3$fitStatistics$rows[[1L]]
  expect_num(nt3_fit$deviance, oo3_fit$deviance, 1e-4, "glmm_p deviance")
  expect_num(nt3_fit$loglik, oo3_fit$loglik, 1e-4, "glmm_p loglik")
  expect_num(nt3_fit$aic, oo3_fit$aic, 1e-4, "glmm_p AIC")
  expect_num(nt3_fit$bic, oo3_fit$bic, 1e-4, "glmm_p BIC")

  # 4. glmm_binomial (bernoulli)
  r4 <- run_case("glmm_binomial")
  co4 <- r4$cobj$tables
  nt4_anova <- r4$res$table("anova_summary")$rows
  oo4_anova <- co4$anovaSummary$rows
  expect_equal(length(nt4_anova), length(oo4_anova))
  expect_num(nt4_anova[[1L]]$df, oo4_anova[[1L]]$df, 1e-12, "glmm_b df")
  expect_num(nt4_anova[[1L]]$stat, oo4_anova[[1L]]$Chisq, 1e-4, "glmm_b Chi2")
  expect_num(nt4_anova[[1L]]$pval, oo4_anova[[1L]]$p, 1e-5, "glmm_b p")
  nt4_fe <- r4$res$table("fixed_effects")$rows
  oo4_fe <- co4$fixedEffects$rows
  for (i in seq_along(oo4_fe)) {
    expect_num(nt4_fe[[i]]$estimate, oo4_fe[[i]]$estimate, 1e-4, paste("glmm_b FE est", i))
    expect_num(nt4_fe[[i]]$se, oo4_fe[[i]]$se, 1e-4, paste("glmm_b FE se", i))
    expect_num(nt4_fe[[i]]$stat, oo4_fe[[i]]$z, 1e-4, paste("glmm_b FE z", i))
    expect_num(nt4_fe[[i]]$pval, oo4_fe[[i]]$p, 1e-5, paste("glmm_b FE p", i))
  }

  expect_abs <- function(got, want, abs_tol = 0.08, info = "") {
    g <- num_or_na(got); w <- num_or_na(want)
    expect_lt(abs(g - w), abs_tol)
  }

  # 5. blmm_sleep (sequential MCMC with oracle seed = 1)
  r5 <- run_case("blmm_sleep")
  co5 <- r5$cobj$tables
  nt5_fit <- r5$res$table("fit_summary/fit_statistics")$rows[[1L]]
  nt5_sz  <- r5$res$table("fit_summary/sample_sizes")$rows[[1L]]
  oo5_fit <- co5$fitStatistics$rows[[1L]]
  expect_abs(nt5_fit$waic, oo5_fit$waic, 3.0, "blmm WAIC")
  expect_abs(nt5_fit$waicSE, oo5_fit$waicSE, 3.0, "blmm WAIC SE")
  expect_abs(nt5_fit$loo, oo5_fit$loo, 3.0, "blmm LOO")
  expect_abs(nt5_fit$looSE, oo5_fit$looSE, 3.0, "blmm LOO SE")
  expect_num(nt5_sz$observations, oo5_fit$observations, 1e-12, "blmm nobs")
  expect_num(nt5_sz$grp_1, oo5_fit$ngrp_Subject, 1e-12, "blmm ngrp")

  nt5_fe <- r5$res$table("fixed_effects")$rows
  oo5_fe <- co5$fixedEffects$rows
  expect_equal(length(nt5_fe), length(oo5_fe))
  for (i in seq_along(oo5_fe)) {
    expect_abs(nt5_fe[[i]]$estimate, oo5_fe[[i]]$estimate, 0.08, paste("blmm FE est", i))
    expect_abs(nt5_fe[[i]]$se, oo5_fe[[i]]$se, 0.05, paste("blmm FE se", i))
  }
  # stanova TimeOfDay table (term_3: Intercept=1, Chronotype=2, TimeOfDay=3)
  nt5_tod <- r5$res$table("stanova/term_3")$rows
  oo5_tod <- co5$stanovaTimeOfDay$rows
  expect_equal(length(nt5_tod), length(oo5_tod))
  for (i in seq_along(oo5_tod)) {
    expect_abs(nt5_tod[[i]]$estimate, oo5_tod[[i]]$Mean, 0.05, paste("blmm stanova TimeOfDay Mean", i))
    expect_abs(nt5_tod[[i]]$se, oo5_tod[[i]]$MAD_SD, 0.05, paste("blmm stanova TimeOfDay MAD_SD", i))
  }

  # 6. bglmm_poisson (sequential MCMC with oracle seed = 1)
  r6 <- run_case("bglmm_poisson")
  co6 <- r6$cobj$tables
  nt6_fit <- r6$res$table("fit_summary/fit_statistics")$rows[[1L]]
  nt6_sz  <- r6$res$table("fit_summary/sample_sizes")$rows[[1L]]
  oo6_fit <- co6$fitStatistics$rows[[1L]]
  expect_abs(nt6_fit$waic, oo6_fit$waic, 10.0, "bglmm WAIC")
  expect_abs(nt6_fit$loo, oo6_fit$loo, 15.0, "bglmm LOO")
  expect_num(nt6_sz$observations, oo6_fit$observations, 1e-12, "bglmm nobs")
  expect_num(nt6_sz$grp_1, oo6_fit$ngrp_Subject, 1e-12, "bglmm ngrp")

  nt6_fe <- r6$res$table("fixed_effects")$rows
  oo6_fe <- co6$fixedEffects$rows
  for (i in seq_along(oo6_fe)) {
    expect_abs(nt6_fe[[i]]$estimate, oo6_fe[[i]]$estimate, 0.08, paste("bglmm FE est", i))
  }
  nt6_tod <- r6$res$table("stanova/term_2")$rows
  oo6_tod <- co6$stanovaTimeOfDay$rows
  for (i in seq_along(oo6_tod)) {
    expect_abs(nt6_tod[[i]]$estimate, oo6_tod[[i]]$Mean, 0.05, paste("bglmm stanova TimeOfDay Mean", i))
  }
})

test_that("Layer 2: Step DAG & CAS cache hits for Classical LMM and Bayesian BLMM", {
  larks_df <- utils::read.csv(testthat::test_path("fixtures/larks_and_owls.csv"), stringsAsFactors = FALSE)
  td <- tempfile("jasp_mm_cas_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(file.path(td, "cas"))
  ds  <- jaspNg::jasp_dataset_from_df(larks_df, file.path(td, "larks.arrow"))

  # Classical LMM CAS
  lmm_opts1 <- list(
    dependent = "Sleep",
    fixedVariables = list("Chronotype", "TimeOfDay"),
    randomVariables = list("Subject"),
    fixedEffects = list(
      list(components = list("Chronotype")),
      list(components = list("TimeOfDay")),
      list(components = list("Chronotype", "TimeOfDay"))
    ),
    randomEffects = list(list(
      value = "Subject", correlations = TRUE,
      randomComponents = list(list(value = "Intercept", randomSlopes = TRUE))
    )),
    testMethod = "satterthwaite",
    marginalMeansTerms = list("Chronotype"),
    marginalMeansDf = "satterthwaite"
  )
  r_lmm_cold <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsLMM, ds, lmm_opts1,
    cache = cas, cas_threshold_ms = 0
  )
  expect_gte(r_lmm_cold$stats$misses_persisted, 2L)

  lmm_opts2 <- lmm_opts1
  lmm_opts2$fixedEffectEstimate <- TRUE
  lmm_opts2$varianceCorrelationEstimate <- TRUE
  lmm_opts2$randomEffectEstimate <- TRUE
  lmm_opts2$modelSummary <- TRUE
  lmm_opts2$vovkSellke <- TRUE
  lmm_opts2$plotHorizontalAxis <- list("Chronotype")
  lmm_opts2$plotSeparateLines <- list("TimeOfDay")
  lmm_opts2$plotBackgroundData <- list("Subject")
  lmm_opts2$plotBackgroundElement <- "boxplot"
  lmm_opts2$plotEstimatesTable <- TRUE

  r_lmm_warm <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsLMM, ds, lmm_opts2,
    cache = cas, cas_threshold_ms = 0
  )
  expect_gte(r_lmm_warm$stats$hits, 2L)
  expect_true("random_effects/re_1" %in% r_lmm_warm$node_ids)
  expect_true("plots/estimates_table" %in% r_lmm_warm$node_ids)

  # Bayesian BLMM CAS: Stan model fit must serialize & hit CAS across display/CI/estimateType/plot toggles!
  blmm_opts1 <- list(
    dependent = "Sleep",
    fixedVariables = list("Chronotype", "TimeOfDay"),
    randomVariables = list("Subject"),
    fixedEffects = list(
      list(components = list("Chronotype")),
      list(components = list("TimeOfDay"))
    ),
    randomEffects = list(list(
      value = "Subject", correlations = TRUE,
      randomComponents = list(list(value = "Intercept", randomSlopes = TRUE))
    )),
    mcmcBurnin = 100L,
    mcmcSamples = 200L,
    mcmcChains = 2L,
    setSeed = TRUE,
    seed = 7L,
    estimateType = "deviation",
    ciLevel = 0.95
  )
  r_blmm_cold <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsBLMM, ds, blmm_opts1,
    cache = cas, cas_threshold_ms = 0
  )
  expect_gte(r_blmm_cold$stats$misses_persisted, 2L)

  blmm_opts2 <- blmm_opts1
  blmm_opts2$estimateType <- "marginalMeans"
  blmm_opts2$ciLevel <- 0.90
  blmm_opts2$modelSummary <- TRUE
  blmm_opts2$fixedEffectEstimate <- TRUE
  blmm_opts2$varianceCorrelationEstimate <- TRUE
  blmm_opts2$randomEffectEstimate <- TRUE
  blmm_opts2$marginalMeansTerms <- list("Chronotype")
  blmm_opts2$plotHorizontalAxis <- list("Chronotype")
  blmm_opts2$plotSeparateLines <- list("TimeOfDay")
  blmm_opts2$plotBackgroundData <- list("Subject")
  blmm_opts2$plotLevelsByColor <- TRUE
  blmm_opts2$plotLegendPosition <- "bottom"

  r_blmm_warm <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsBLMM, ds, blmm_opts2,
    cache = cas, cas_threshold_ms = 0
  )
  expect_gte(r_blmm_warm$stats$hits, 1L)
  expect_true("fixed_effects" %in% r_blmm_warm$node_ids)
  expect_true("marginal_means" %in% r_blmm_warm$node_ids)
  expect_true("plots/effects_1" %in% r_blmm_warm$node_ids)
})

test_that("Layer 3: D11 _end encoding, numeric-level 0/1 factors, trends, contrasts, GLMM/BGLMM families, and all Vega-Lite plots", {
  larks_df <- utils::read.csv(testthat::test_path("fixtures/larks_and_owls.csv"), stringsAsFactors = FALSE)
  td <- tempfile("jasp_mm_l3_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(file.path(td, "cas"))

  # Construct D11 dataset with spaces, punctuation, Unicode, AND integer 0/1 nominal factor!
  enc_df <- data.frame(
    `Sleep (hrs) — Ø`  = larks_df$Sleep,
    `Chrono / Type`    = factor(larks_df$Chronotype),
    `Time [0/1]`       = factor(ifelse(larks_df$TimeOfDay == "Evening", 0L, 1L), levels = c("0", "1")),
    `MEQ Score!`       = as.numeric(larks_df$MEQScore),
    `Gender (M/F)`     = factor(larks_df$Gender),
    `Subj #ID`         = factor(larks_df$Subject),
    check.names        = FALSE,
    stringsAsFactors   = FALSE
  )
  enc <- jaspNg::jasp_make_encoded_dataset(enc_df, file.path(td, "av2"))
  d2t <- enc$display_to_token

  # QML-style wrapped payload for LMM + EMMs + Contrasts + Trends + Separate Plots + all background plot geoms
  base_lmm_qml <- list(
    dependent = list(types = list("scale"), value = d2t[["Sleep (hrs) — Ø"]]),
    fixedVariables = list(
      types = list("nominal", "nominal", "scale", "nominal"),
      value = list(d2t[["Chrono / Type"]], d2t[["Time [0/1]"]], d2t[["MEQ Score!"]], d2t[["Gender (M/F)"]])
    ),
    randomVariables = list(
      types = list("nominal"),
      value = list(d2t[["Subj #ID"]])
    ),
    fixedEffects = list(
      optionKey = "components",
      value = list(
        list(components = list(d2t[["Chrono / Type"]])),
        list(components = list(d2t[["Time [0/1]"]])),
        list(components = list(d2t[["MEQ Score!"]])),
        list(components = list(d2t[["Gender (M/F)"]])),
        list(components = list(d2t[["Chrono / Type"]], d2t[["MEQ Score!"]]))
      )
    ),
    randomEffects = list(list(
      value = d2t[["Subj #ID"]],
      correlations = TRUE,
      randomComponents = list(
        list(value = "Intercept", randomSlopes = TRUE),
        list(value = list(d2t[["Time [0/1]"]]), randomSlopes = TRUE)
      )
    )),
    type = "3",
    testMethod = "satterthwaite",
    factorContrast = "sum",
    modelSummary = TRUE,
    fixedEffectEstimate = TRUE,
    varianceCorrelationEstimate = TRUE,
    randomEffectEstimate = TRUE,
    vovkSellke = TRUE,
    marginalMeansTerms = list(optionKey = "variable", value = list(
      list(variable = list(d2t[["Time [0/1]"]]))
    )),
    marginalMeansDf = "satterthwaite",
    marginalMeansComparison = TRUE,
    marginalMeansComparisonWith = 7.0,
    marginalMeansContrast = TRUE,
    marginalMeansPAdjustment = "holm",
    contrasts = list(
      list(name = "Contrast 1", isContrast = TRUE, values = list("-1", "1"))
    ),
    trendsTrendVariable = list(optionKey = "variable", value = list(d2t[["MEQ Score!"]])),
    trendsVariables = list(optionKey = "variable", value = list(
      list(variable = list(d2t[["Chrono / Type"]]))
    )),
    trendsDf = "satterthwaite",
    trendsComparison = TRUE,
    trendsContrast = TRUE,
    trendsContrasts = list(
      list(name = "Trend Contrast 1", isContrast = TRUE, values = list("-1", "0", "1"))
    ),
    plotHorizontalAxis = list(d2t[["Chrono / Type"]]),
    plotSeparateLines  = list(d2t[["Time [0/1]"]]),
    plotSeparatePlots  = list(d2t[["Gender (M/F)"]]),
    plotBackgroundData = list(d2t[["Subj #ID"]]),
    plotLevelsByColor  = TRUE,
    plotLevelsByShape  = TRUE,
    plotLevelsByLinetype = TRUE,
    plotLegendPosition = "bottom",
    plotCiType = "model",
    plotEstimatesTable = TRUE
  )

  for (geom in c("jitter", "boxplot", "violin", "count")) {
    opts_g <- base_lmm_qml
    opts_g$plotBackgroundElement <- geom
    if (geom == "violin") opts_g$plotCiType <- "within"
    if (geom == "count")  opts_g$plotCiType <- "between"
    r_enc <- jaspNg::jasp_run_analysis(
      jaspMixedModelsNg::MixedModelsLMM, enc$dataset, opts_g,
      cache = cas, cas_threshold_ms = 0
    )
    jaspNg::expect_valid_document(r_enc$document)
    jaspNg::expect_no_leaked_tokens(r_enc$document)
    plots <- Filter(function(n) identical(n$type, "plot"), r_enc$document$nodes)
    expect_equal(length(plots), 3L, info = paste("3 separate plots by Gender for geom", geom))
  }

  # Verify clean numeric-level 0/1 factor EMM + contrast + trends tables
  r_lmm <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsLMM, enc$dataset, base_lmm_qml,
    cache = cas, cas_threshold_ms = 0
  )
  jaspNg::expect_no_leaked_tokens(r_lmm$document)
  expect_true("marginal_means" %in% r_lmm$node_ids)
  expect_true("contrasts_means" %in% r_lmm$node_ids)
  expect_true("trends" %in% r_lmm$node_ids)
  expect_true("contrasts_trends" %in% r_lmm$node_ids)
  emm_rows <- r_lmm$table("marginal_means")$rows
  expect_identical(vapply(emm_rows, `[[`, character(1L), "v02"), c("0", "1"))

  # GLMM Aggregated Binomial test + response vs link EMMs
  bin_agg_df <- data.frame(
    `Success (k)` = c(2L, 5L, 7L, 1L, 8L, 4L, 6L, 3L, 9L, 2L, 5L, 7L),
    `Trials (N)`  = rep(10L, 12L),
    Condition     = factor(rep(c("Ctrl", "Trt"), 6L)),
    Cluster       = factor(rep(paste0("C", 1:6), each = 2L)),
    check.names   = FALSE
  )
  r_bin_agg <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsGLMM, bin_agg_df,
    list(
      dependent = "Success (k)",
      dependentAggregation = "Trials (N)",
      fixedVariables = list("Condition"),
      randomVariables = list("Cluster"),
      family = "binomial",
      link = "logit",
      fixedEffects = list(list(components = list("Condition"))),
      testMethod = "likelihoodRatioTest",
      type = "2",
      modelSummary = TRUE,
      fixedEffectEstimate = TRUE,
      marginalMeansTerms = list("Condition"),
      marginalMeansResponse = TRUE,
      marginalMeansContrast = TRUE,
      contrasts = list(list(name = "Trt vs Ctrl", isContrast = TRUE, values = list("-1", "1")))
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_bin_agg$document)
  expect_true("anova_summary" %in% r_bin_agg$node_ids)
  expect_true("contrasts_means" %in% r_bin_agg$node_ids)

  # Bayesian BLMM on D11 encoded dataset + all 5 MCMC diagnostic plot types (CAS hit on plot toggles!)
  blmm_enc_opts <- list(
    dependent = d2t[["Sleep (hrs) — Ø"]],
    fixedVariables = list(d2t[["Chrono / Type"]], d2t[["Time [0/1]"]]),
    randomVariables = list(d2t[["Subj #ID"]]),
    fixedEffects = list(
      list(components = list(d2t[["Chrono / Type"]])),
      list(components = list(d2t[["Time [0/1]"]]))
    ),
    randomEffects = list(list(
      value = d2t[["Subj #ID"]],
      correlations = TRUE,
      randomComponents = list(list(value = "Intercept", randomSlopes = TRUE))
    )),
    mcmcBurnin = 100L,
    mcmcSamples = 200L,
    mcmcChains = 2L,
    setSeed = TRUE,
    seed = 11L,
    modelSummary = TRUE,
    fixedEffectEstimate = TRUE,
    varianceCorrelationEstimate = TRUE,
    randomEffectEstimate = TRUE,
    mcmcDiagnosticsHorizontal = list(d2t[["Chrono / Type"]]),
    mcmcDiagnosticsVertical   = list(d2t[["Time [0/1]"]]),
    plotHorizontalAxis = list(d2t[["Chrono / Type"]]),
    plotSeparateLines  = list(d2t[["Time [0/1]"]]),
    plotBackgroundData = list(d2t[["Subj #ID"]]),
    plotLevelsByColor  = TRUE,
    plotLegendPosition = "right"
  )
  for (pt in c("traceplot", "histogram", "density", "autocorrelation", "scatterplot")) {
    o_pt <- blmm_enc_opts
    o_pt$mcmcDiagnosticsType <- pt
    r_b_pt <- jaspNg::jasp_run_analysis(
      jaspMixedModelsNg::MixedModelsBLMM, enc$dataset, o_pt,
      cache = cas, cas_threshold_ms = 0
    )
    jaspNg::expect_valid_document(r_b_pt$document)
    jaspNg::expect_no_leaked_tokens(r_b_pt$document)
    if (pt != "traceplot") {
      expect_gte(r_b_pt$stats$hits, 1L)
    }
  }

  # BGLMM Bernoulli quick run on encoded mixed_binary
  bin_df <- utils::read.csv(testthat::test_path("fixtures/mixed_binary.csv"), stringsAsFactors = FALSE)
  r_bglmm <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsBGLMM, bin_df,
    list(
      dependent = "Outcome_bin",
      fixedVariables = list("Cond"),
      randomVariables = list("Subject"),
      family = "bernoulli",
      link = "logit",
      fixedEffects = list(list(components = list("Cond"))),
      mcmcBurnin = 100L,
      mcmcSamples = 200L,
      mcmcChains = 2L,
      setSeed = TRUE,
      seed = 1L,
      modelSummary = TRUE,
      fixedEffectEstimate = TRUE,
      marginalMeansTerms = list("Cond"),
      marginalMeansResponse = TRUE
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_bglmm$document)
  expect_true("marginal_means" %in% r_bglmm$node_ids)
})

test_that("Layer 4: Wave 2C remediation regressions (uncorrelated || slopes, stanova space-delimited decode, plotCiType none & Satterthwaite CI order)", {
  # 1. MM-R-P1-1: .mm_format_stanova_level parses space-delimited & comma-delimited interactions with zero v02 leaks
  s2d <- c(v01 = "trt", v02 = "phase")
  expect_identical(
    jaspMixedModelsNg:::.mm_format_stanova_level("v01 Control v02 Pre", c("v01", "v02"), s2d),
    "Control \u273B Pre"
  )
  expect_identical(
    jaspMixedModelsNg:::.mm_format_stanova_level("v01 Evening, v02 Morning", c("v01", "v02"), s2d),
    "Evening \u273B Morning"
  )
  expect_identical(
    jaspMixedModelsNg:::.mm_format_coef_term("re1.v021", c("v01", "v02"), s2d),
    "phase (1)"
  )

  # 2. MM-R-P0-1 & MM-R-P1-3: uncorrelated || random slopes emit all split Variance/Ranef tables with 0 crashes
  set.seed(42)
  n_g <- 10
  rows_u <- list()
  for (g in seq_len(n_g)) {
    u0 <- stats::rnorm(1, 0, 2); u1 <- stats::rnorm(1, 0, 1)
    for (arm in c("A", "B")) {
      for (rep in 1:4) {
        xv <- (if (arm == "A") 2.0 else -2.0) + 0.4 * rep
        yv <- 10 + (if (arm == "A") 2.0 else -2.0) + 2.5 * xv + u0 + u1 * (if (arm == "A") 1 else -1) + stats::rnorm(1, 0, 0.5)
        rows_u[[length(rows_u) + 1L]] <- data.frame(grp = paste0("G", g), arm = arm, x = xv, y = yv, stringsAsFactors = FALSE)
      }
    }
  }
  df_u <- do.call(rbind, rows_u)
  df_u$grp <- factor(df_u$grp); df_u$arm <- factor(df_u$arm, levels = c("A", "B"))
  r_uncorr <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsLMM, df_u,
    list(
      dependent = "y",
      fixedVariables = list("arm", "x"),
      randomVariables = list("grp"),
      fixedEffects = list(list(components = list("arm")), list(components = list("x"))),
      randomEffects = list(list(
        value = "grp",
        correlations = FALSE,
        randomComponents = list(
          list(value = "Intercept", randomSlopes = TRUE),
          list(value = "arm", randomSlopes = TRUE)
        )
      )),
      testMethod = "likelihoodRatioTest",
      varianceCorrelationEstimate = TRUE,
      randomEffectEstimate = TRUE,
      marginalMeansTerms = list("arm"),
      plotHorizontalAxis = list("arm"),
      plotBackgroundData = list("grp"),
      plotCiType = "none",
      plotEstimatesTable = TRUE
    )
  )
  jaspNg::expect_valid_document(r_uncorr$document)
  jaspNg::expect_no_leaked_tokens(r_uncorr$document, check_ids = TRUE)
  expect_true("variance_components/ve_1" %in% r_uncorr$node_ids)
  expect_true("variance_components/ve_2" %in% r_uncorr$node_ids)
  expect_true("random_effects/re_1" %in% r_uncorr$node_ids)
  # Ensure re1.* decoded to display name ("arm ...") and never leaked safe alias v01
  ve2_term <- r_uncorr$table("variance_components/ve_2")$rows[[1L]]$variable
  expect_true(grepl("arm", ve2_term) && !grepl("v01|re1\\.", ve2_term))

  # 3. MM-Shared-P1-1: plotCiType="none" uses model EMMs (NOT raw cell means)
  emm_r <- r_uncorr$table("marginal_means")$rows
  plt_r <- r_uncorr$table("plots/estimates_table")$rows
  emm_map <- stats::setNames(vapply(emm_r, `[[`, numeric(1L), "estimate"), vapply(emm_r, `[[`, character(1L), "v01"))
  plt_map <- stats::setNames(vapply(plt_r, `[[`, numeric(1L), "mean"), vapply(plt_r, `[[`, character(1L), "x_col"))
  for (k in c("A", "B")) {
    expect_equal(unname(plt_map[k]), unname(emm_map[k]), tolerance = 1e-6)
    raw_m <- mean(df_u$y[df_u$arm == k])
    expect_gt(abs(unname(plt_map[k]) - raw_m), 2.0)
  }
})

test_that("MixedModelsBLMM enforces overridable 25,000-row soft guardrail", {
  set.seed(42)
  n_big <- 25005L
  df_big <- data.frame(
    y = rnorm(n_big),
    g = factor(rep(c("A", "B"), length.out = n_big)),
    grp = factor(rep(c("G1", "G2", "G3"), length.out = n_big))
  )
  res <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsBLMM, df_big,
    list(
      dependent = "y",
      fixedVariables = list("g"),
      randomVariables = list("grp"),
      fixedEffects = list(list(components = list("g"))),
      mcmcChains = 2L,
      mcmcBurnin = 50L,
      mcmcSamples = 100L,
      setSeed = TRUE,
      seed = 1L
    )
  )
  jaspNg::expect_valid_document(res$document)
  lim_nodes <- Filter(
    function(n) identical(n$type, "callout") && !is.null(n$limitInfo),
    res$document$nodes
  )
  expect_equal(length(lim_nodes), 1L)
  expect_equal(lim_nodes[[1L]]$limitInfo$stepId, "bayesian_mixed_model")
  expect_equal(lim_nodes[[1L]]$limitInfo$metric, "rows")
  expect_equal(lim_nodes[[1L]]$limitInfo$actual, n_big)
  expect_equal(lim_nodes[[1L]]$limitInfo$limit, 25000L)
  expect_true(isTRUE(lim_nodes[[1L]]$limitInfo$overridable))
})

test_that("Consolidated jaspNg/jaspGraphsNg APIs: opt_ci, opt_proportion, jasp_qml_type_map, opt_list randomEffects, and KDE/beeswarm plots", {
  set.seed(303)
  df <- data.frame(
    y   = c(rnorm(20, 5, 1), rnorm(20, 7.5, 1)),
    arm = rep(c(0L, 1L), each = 20L),
    grp = factor(rep(paste0("S", 1:10), times = 4L))
  )

  # 1. jasp_qml_type_map(opts, "fixed_variables") treats integer 0/1 declared "nominal" as factor
  r_nom <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsLMM, df,
    list(
      dependent = "y",
      fixedVariables = list(value = list("arm"), types = list("nominal")),
      randomVariables = list("grp"),
      fixedEffects = list(list(components = list("arm"))),
      # randomEffects as a data.frame with nested 1-key randomComponents
      randomEffects = data.frame(
        value = "grp",
        correlations = TRUE,
        randomComponents = I(list(list(list(value = "Intercept")))),
        stringsAsFactors = FALSE
      ),
      marginalMeansTerms = list("arm"),
      marginalMeansCiLevel = "90%",
      plotHorizontalAxis = list("arm"),
      plotBackgroundData = list("grp"),
      plotBackgroundElement = "beeswarm",
      plotTransparency = "70%",
      plotCiLevel = 90
    )
  )
  jaspNg::expect_valid_document(r_nom$document)
  emm_rows <- r_nom$table("marginal_means")$rows
  expect_equal(length(emm_rows), 2L)
  expect_setequal(vapply(emm_rows, function(x) as.character(x[[1L]]), character(1L)), c("0", "1"))

  # Same integer column declared "scale" stays continuous (3 numeric mean +/- SD EMM rows)
  r_scl <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsLMM, df,
    list(
      dependent = "y",
      fixedVariables = list(value = list("arm"), types = list("scale")),
      randomVariables = list("grp"),
      fixedEffects = list(list(components = list("arm"))),
      marginalMeansTerms = list("arm")
    )
  )
  jaspNg::expect_valid_document(r_scl$document)
  scl_rows <- r_scl$table("marginal_means")$rows
  expect_equal(length(scl_rows), 3L)
  expect_true(is.numeric(scl_rows[[1L]][[1L]]))

  # Check that beeswarm plot (jg_beeswarm_offsets) and violin plot (jg_fft_kde) both rendered cleanly
  nom_plots <- Filter(function(n) identical(n$type, "plot"), r_nom$document$nodes)
  expect_true(length(nom_plots) >= 1L)
  r_vio <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsLMM, df,
    list(
      dependent = "y",
      fixedVariables = list(value = list("arm"), types = list("nominal")),
      randomVariables = list("grp"),
      fixedEffects = list(list(components = list("arm"))),
      plotHorizontalAxis = list("arm"),
      plotBackgroundData = list("grp"),
      plotBackgroundElement = "violin",
      plotTransparency = 70
    )
  )
  jaspNg::expect_valid_document(r_vio$document)
  vio_plots <- Filter(function(n) identical(n$type, "plot"), r_vio$document$nodes)
  expect_true(length(vio_plots) >= 1L)
  expect_true(grepl('"type":"area"', jsonlite::toJSON(vio_plots[[1L]]$spec, auto_unbox = TRUE), fixed = TRUE))
})

test_that("Wave 1 P0 regression: plotCiType='mean' on confounded Poisson GLMM uses model response EMMs, not inverted raw means", {
  set.seed(202L)
  clinics <- sprintf("C%02d", 1:16)
  providers <- sprintf("P%02d", 1:8)
  c_int <- stats::setNames(stats::rnorm(length(clinics), 0, 0.25), clinics)
  p_int <- stats::setNames(stats::rnorm(length(providers), 0, 0.15), providers)
  rows <- list()
  idx <- 0L
  for (ci in seq_along(clinics)) {
    c_nm <- clinics[ci]
    for (rep_i in 1:3) {
      p_nm <- providers[((ci + rep_i - 2L) %% length(providers)) + 1L]
      for (th in c("Standard", "Novel")) {
        d_shift <- if (th == "Standard") -0.8 else 0.8
        th_eff  <- if (th == "Standard")  0.28 else -0.28
        dose_z  <- d_shift + stats::rnorm(1L, 0, 0.4)
        eta     <- 1.35 + th_eff + 0.65 * dose_z + unname(c_int[c_nm]) + unname(p_int[p_nm])
        idx <- idx + 1L
        rows[[idx]] <- data.frame(
          symptom_count = as.numeric(stats::rpois(1L, exp(eta))),
          therapy       = th,
          dose_z        = dose_z,
          clinic        = c_nm,
          provider      = p_nm,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  df_p <- do.call(rbind, rows)
  df_p$therapy  <- factor(df_p$therapy, levels = c("Standard", "Novel"))
  df_p$clinic   <- factor(df_p$clinic, levels = clinics)
  df_p$provider <- factor(df_p$provider, levels = providers)

  # Confirm Simpson's reversal on raw clinic-aggregated means: Standard < Novel
  bg <- stats::aggregate(symptom_count ~ clinic + therapy, data = df_p, FUN = mean)
  raw_std <- mean(bg$symptom_count[bg$therapy == "Standard"])
  raw_nov <- mean(bg$symptom_count[bg$therapy == "Novel"])
  expect_lt(raw_std, raw_nov)

  res <- jaspNg::jasp_test_run(
    jaspMixedModelsNg::MixedModelsGLMM, df_p,
    list(
      dependent = "symptom_count",
      fixedVariables = list("therapy", "dose_z"),
      randomVariables = list("clinic", "provider"),
      family = "poisson",
      link = "log",
      fixedEffects = list(
        list(components = list("therapy")),
        list(components = list("dose_z")),
        list(components = list("therapy", "dose_z"))
      ),
      includeIntercept = TRUE,
      randomEffects = list(
        list(
          value = "clinic", correlations = TRUE,
          randomComponents = list(
            list(value = "Intercept", randomSlopes = TRUE),
            list(value = "dose_z", randomSlopes = TRUE)
          )
        ),
        list(
          value = "provider", correlations = TRUE,
          randomComponents = list(
            list(value = "Intercept", randomSlopes = TRUE)
          )
        )
      ),
      type = "3",
      testMethod = "likelihoodRatioTest",
      factorContrast = "sum",
      marginalMeansTerms = list("therapy"),
      marginalMeansResponse = TRUE,
      plotHorizontalAxis = list("therapy"),
      plotBackgroundData = list("clinic"),
      plotBackgroundElement = "boxplot",
      plotCiType = "mean",
      plotCiLevel = 0.95,
      plotEstimatesTable = TRUE,
      plotLevelsByColor = TRUE,
      plotLevelsByShape = TRUE
    )
  )
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)

  emm_r <- res$table("marginal_means")$rows
  emm_map <- stats::setNames(
    vapply(emm_r, function(r) as.numeric(r$estimate), numeric(1L)),
    vapply(emm_r, function(r) as.character(r[[1L]]), character(1L))
  )
  expect_gt(unname(emm_map["Standard"]), unname(emm_map["Novel"]))

  est_r <- res$table("plots/estimates_table")$rows
  est_by_th <- stats::setNames(est_r, vapply(est_r, function(r) as.character(r$x_col), character(1L)))
  expect_gt(est_by_th[["Standard"]]$mean, est_by_th[["Novel"]]$mean)

  for (th in c("Standard", "Novel")) {
    expect_equal(est_by_th[[th]]$mean, unname(emm_map[th]), tolerance = 1e-6)
    cell_vals <- bg$symptom_count[bg$therapy == th]
    se_bg <- stats::sd(cell_vals) / sqrt(length(cell_vals))
    hw <- stats::qt(0.975, df = length(cell_vals) - 1L) * se_bg
    expect_equal(est_by_th[[th]]$lowerCI, unname(emm_map[th]) - hw, tolerance = 1e-6)
    expect_equal(est_by_th[[th]]$upperCI, unname(emm_map[th]) + hw, tolerance = 1e-6)
  }

  plt_node <- Filter(function(n) identical(n$id, "plots/effects_1"), res$document$nodes)[[1L]]
  fg_ly <- Filter(function(ly) {
    vals <- ly$data$values
    (is.data.frame(vals) && "mean" %in% names(vals)) ||
      (is.list(vals) && length(vals) > 0L && is.list(vals[[1L]]) && !is.null(vals[[1L]]$mean))
  }, plt_node$spec$layer)[[1L]]
  fg_vals <- fg_ly$data$values
  fg_map <- if (is.data.frame(fg_vals)) {
    stats::setNames(as.numeric(fg_vals$mean), as.character(fg_vals$x_lbl))
  } else {
    stats::setNames(
      vapply(fg_vals, function(r) as.numeric(r$mean), numeric(1L)),
      vapply(fg_vals, function(r) as.character(r$x_lbl), character(1L))
    )
  }
  expect_gt(unname(fg_map["Standard"]), unname(fg_map["Novel"]))
  expect_equal(unname(fg_map["Standard"]), unname(emm_map["Standard"]), tolerance = 1e-5)
  expect_equal(unname(fg_map["Novel"]), unname(emm_map["Novel"]), tolerance = 1e-5)
})
