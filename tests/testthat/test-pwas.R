fixture <- make_synthetic_pwas()
spec_fixture <- pwas_time_spec(50, covariates = spec$covariates,
                               model = "age_interactions")
fit_fixture <- run_pwas_time(fixture$pheno, fixture$omics, spec_fixture,
                             fixture$preprocessing, verbose = FALSE)

run_fixture <- function(pheno = fixture$pheno, omics = fixture$omics,
                        specification = spec_fixture, cores = 1L) {
  run_pwas_time(pheno, omics, specification, fixture$preprocessing,
                n_cores = cores, verbose = FALSE)
}

# Independent explicit formulas guard the intended scientific specification.
direct_formula <- function(model = "age_interactions", random = TRUE) {
  formula <- if (model == "simple") {
    RESPONSE ~ TIME_YEARS + I(TIME_YEARS^2) + AGE_C + FEMALE +
      AGE_C:FEMALE + TIME_YEARS:FEMALE + I(TIME_YEARS^2):FEMALE + SITE
  } else {
    RESPONSE ~ TIME_YEARS + I(TIME_YEARS^2) + AGE_C + FEMALE +
      AGE_C:FEMALE + TIME_YEARS:FEMALE + I(TIME_YEARS^2):FEMALE +
      TIME_YEARS:AGE_C + I(TIME_YEARS^2):AGE_C +
      TIME_YEARS:AGE_C:FEMALE + I(TIME_YEARS^2):AGE_C:FEMALE + SITE
  }
  if (random) update(formula, . ~ . + (1 + TIME_YEARS | SUBJECT_ID)) else formula
}

direct_data <- function(protein = 6L, center = 50) {
  d <- fixture$pheno
  d$AGE_C <- d$BASELINE_AGE - center
  d$FEMALE <- factor(d$FEMALE, levels = c(0, 1))
  contrasts(d$FEMALE) <- contr.treatment(c("0", "1"))
  d$RESPONSE <- as.numeric(fixture$omics[protein, -1L])
  d
}

testthat::test_that("synthetic trajectories recover quadratic time and sex-specific age modification", {
  testthat::expect_true(all(fit_fixture$model_qc$STATUS == "ok"))
  estimate <- merge(fit_fixture$coefficients, fixture$truth,
    by = c("ANALYTE_NAME", "TERM"), suffixes = c("", "_TRUE"))
  testthat::expect_equal(nrow(estimate), nrow(fixture$truth))
  tolerances <- c(TIME_YEARS = 0.03, "I(TIME_YEARS^2)" = 0.0015,
    "TIME_YEARS:AGE_C" = 0.003, "I(TIME_YEARS^2):AGE_C" = 0.0002,
    "TIME_YEARS:FEMALE1" = 0.04, "I(TIME_YEARS^2):FEMALE1" = 0.002,
    "TIME_YEARS:AGE_C:FEMALE1" = 0.004,
    "I(TIME_YEARS^2):AGE_C:FEMALE1" = 0.0003)
  for (term in names(tolerances)) {
    x <- estimate[estimate$TERM == term, ]
    testthat::expect_lt(max(abs(x$ESTIMATE - x$ESTIMATE_TRUE)), tolerances[[term]])
  }
  # The targeted synthetic age-curvature protein bends in opposite directions
  # across baseline age for men and women; these require different contrasts.
  focal <- subset(fit_fixture$sex_effects,
    ANALYTE_NAME == "synthetic_age_curvature" & EFFECT == "age_time_squared")
  testthat::expect_gt(focal$ESTIMATE[focal$SEX == "men"], 0)
  testthat::expect_lt(focal$ESTIMATE[focal$SEX == "women"], 0)
})

testthat::test_that("both models and sex-specific contrasts agree with independent direct fits", {
  d <- direct_data()
  ctrl <- lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000L))
  for (model in c("simple", "age_interactions")) {
    specification <- pwas_time_spec(50, covariates = spec_fixture$covariates, model = model)
    result <- run_fixture(omics = fixture$omics[6L, ], specification = specification)
    direct <- lmerTest::lmer(direct_formula(model), data = d, REML = FALSE, control = ctrl)
    reported <- result$coefficients
    beta <- lme4::fixef(direct)
    V <- as.matrix(stats::vcov(direct))
    testthat::expect_equal(reported$ESTIMATE, unname(beta[reported$TERM]), tolerance = 1e-7)
    saved_V <- result$covariance$synthetic_combined
    testthat::expect_equal(saved_V, V[rownames(saved_V), colnames(saved_V)], tolerance = 1e-7)
    ct <- summary(direct)$coefficients[reported$TERM, ]
    testthat::expect_equal(reported$SE, unname(ct[, "Std. Error"]), tolerance = 1e-7)
    testthat::expect_equal(reported$DF, unname(ct[, "df"]), tolerance = 1e-7)
    testthat::expect_equal(reported$P_VALUE, unname(ct[, "Pr(>|t|)"]), tolerance = 1e-7)
    testthat::expect_equal(reported$CI_LOW,
      reported$ESTIMATE - qt(.975, reported$DF) * reported$SE)
    testthat::expect_equal(reported$CI_HIGH,
      reported$ESTIMATE + qt(.975, reported$DF) * reported$SE)
    testthat::expect_false(any(grepl("AGE_C^2", reported$TERM, fixed = TRUE)))
    testthat::expect_true("AGE_C:FEMALE1" %in% reported$TERM)
    # At t = 0, the baseline age association uses no age-by-time terms.
    base_terms <- c(time = "TIME_YEARS", time_squared = "I(TIME_YEARS^2)")
    if (model == "age_interactions") {
      base_terms <- c(base_terms, age_time = "TIME_YEARS:AGE_C",
                      age_time_squared = "I(TIME_YEARS^2):AGE_C")
    }
    base_terms <- c(base_terms, age = "AGE_C")
    testthat::expect_identical(result$sex_effects$SEX,
                               rep(c("men", "women"), each = length(base_terms)))
    testthat::expect_identical(result$sex_effects$EFFECT, rep(names(base_terms), 2L))
    for (i in seq_len(nrow(result$sex_effects))) {
      row <- result$sex_effects[i, ]
      base <- base_terms[[row$EFFECT]]
      L <- setNames(rep(0, length(beta)), names(beta))
      L[base] <- 1
      if (row$SEX == "women") L[paste0(base, ":FEMALE1")] <- 1
      expected <- lmerTest::contest1D(direct, L, ddf = "Satterthwaite", confint = TRUE, level = .95)
      testthat::expect_equal(row$ESTIMATE, sum(L * beta), tolerance = 1e-8)
      testthat::expect_equal(row$SE, sqrt(drop(t(L) %*% V %*% L)), tolerance = 1e-8)
      testthat::expect_equal(row$DF, expected[["df"]], tolerance = 1e-7)
      testthat::expect_equal(row$P_VALUE, expected[["Pr(>|t|)"]], tolerance = 1e-7)
      testthat::expect_equal(row$CI_LOW, expected[["lower"]], tolerance = 1e-7)
      testthat::expect_equal(row$CI_HIGH, expected[["upper"]], tolerance = 1e-7)
      testthat::expect_true(row$INFERENCE_OK)
    }
    # Women's age-curvature coefficient is the sum, not the sex-difference term.
    if (model == "age_interactions") {
      women <- subset(result$sex_effects, SEX == "women" & EFFECT == "age_time_squared")
      testthat::expect_gt(abs(women$ESTIMATE - beta[["I(TIME_YEARS^2):AGE_C:FEMALE1"]]), 1e-4)
    }
  }
})

testthat::test_that("centering at 40 estimates age-40 slope and curvature without changing fitted means", {
  specification <- pwas_time_spec(40, covariates = spec_fixture$covariates,
                                  model = "age_interactions")
  result <- run_fixture(omics = fixture$omics[6L, ], specification = specification)
  reported <- result$coefficients
  testthat::expect_equal(result$metadata$specification$age_center, 40)
  testthat::expect_equal(result$metadata$specification$version, "0.4.0")
  testthat::expect_true("I(TIME_YEARS^2)" %in% reported$TERM)
  testthat::expect_false(any(grepl("AGE_C^2", reported$TERM, fixed = TRUE)))

  original <- subset(fit_fixture$coefficients, ANALYTE_NAME == "synthetic_combined")
  beta50 <- stats::setNames(original$ESTIMATE, original$TERM)
  beta40 <- stats::setNames(reported$ESTIMATE, reported$TERM)
  V50 <- fit_fixture$covariance$synthetic_combined
  for (term in c("TIME_YEARS", "I(TIME_YEARS^2)")) {
    at40 <- subset(reported, TERM == term)
    L <- stats::setNames(rep(0, length(beta50)), names(beta50))
    L[c(term, paste0(term, ":AGE_C"))] <- c(1, -10)
    testthat::expect_equal(at40$ESTIMATE, sum(L * beta50), tolerance = 1e-5)
    testthat::expect_equal(at40$SE, sqrt(drop(t(L) %*% V50[names(L), names(L)] %*% L)),
                           tolerance = 1e-5)
  }
  fixed <- direct_formula(random = FALSE)
  X40 <- model.matrix(fixed, direct_data(center = 40))
  X50 <- model.matrix(fixed, direct_data(center = 50))
  testthat::expect_equal(drop(X40[, names(beta40)] %*% beta40),
                         drop(X50[, names(beta50)] %*% beta50), tolerance = 1e-5)
})

testthat::test_that("input age summaries count each participant once and preserve five-year boundaries", {
  keep <- c(1:2, 5:7, 9, 13:14, 17:20)
  p <- fixture$pheno[keep, ]
  ids <- unique(p$SUBJECT_ID)
  ages <- c(0, 5, 10, 35, 120)
  p$BASELINE_AGE <- ages[match(p$SUBJECT_ID, ids)]
  o <- fixture$omics[1L, c("ANALYTE_NAME", p$SAMPLE_ID)]
  qc <- validate_pwas_inputs(p, o, spec_fixture, fixture$preprocessing)$qc
  summary <- qc$baseline_age_summary
  testthat::expect_equal(summary$n_subjects, 5L)
  testthat::expect_equal(unlist(summary[c("min", "q1", "median", "q3", "max")], use.names = FALSE),
                         ages)
  testthat::expect_equal(summary$mean, mean(ages))
  testthat::expect_equal(summary$sd, sd(ages))
  testthat::expect_false(isTRUE(all.equal(summary$mean, mean(p$BASELINE_AGE))))
  testthat::expect_equal(qc$baseline_age_distribution,
    data.frame(AGE_LOWER = ages, AGE_UPPER = ages + 5, N_SUBJECTS = rep(1L, 5)))

  single <- .pwas_age_summary(p[p$SUBJECT_ID == ids[1L], ])
  testthat::expect_equal(single$summary$n_subjects, 1L)
  testthat::expect_equal(single$summary$median, 0)
  testthat::expect_true(is.na(single$summary$sd))
  empty <- .pwas_age_summary(p[FALSE, ])
  testthat::expect_equal(empty$summary$n_subjects, 0L)
  testthat::expect_true(all(is.na(unlist(empty$summary[-1L]))))
  testthat::expect_equal(nrow(empty$distribution), 0L)
})

testthat::test_that("sample order and session contrast options cannot change the result", {
  set.seed(731)
  p <- fixture$pheno[sample(nrow(fixture$pheno)), ]
  o <- fixture$omics[, c(1L, sample(seq.int(2L, ncol(fixture$omics))))]
  old <- options(contrasts = c("contr.sum", "contr.poly")); on.exit(options(old))
  reordered <- run_fixture(p, o)
  for (component in c("coefficients", "sex_effects", "exclusions", "covariance", "age_distribution"))
    testthat::expect_equal(reordered[[component]], fit_fixture[[component]], tolerance = 1e-10)
})

testthat::test_that("missingness is sequential, reconciled, and never resets baseline", {
  p <- fixture$pheno
  o <- fixture$omics[1L, ]
  o[1L, p$SAMPLE_ID[1L]] <- NA_real_ # First participant retains t=5,10,15.
  o[1L, p$SAMPLE_ID[5:7]] <- NA_real_ # Second participant's remaining singleton is excluded.
  p$FEMALE[9L] <- NA_integer_ # Third participant retains three visits.
  result <- run_fixture(p, o)
  testthat::expect_equal(result$model_qc$N_OBS, 634L)
  testthat::expect_equal(result$model_qc$N_SUBJECTS, 159L)
  testthat::expect_equal(result$model_qc$N_SUBJECTS_WITH_BASELINE, 157L)
  testthat::expect_equal(result$exclusions$N_SAMPLES, c(1L, 4L, 1L))
  testthat::expect_equal(sum(result$exclusions$N_SAMPLES) + result$model_qc$N_OBS, nrow(p))
  valid <- validate_pwas_inputs(p, o, spec_fixture, fixture$preprocessing)
  testthat::expect_equal(valid$pheno$AGE_C, valid$pheno$BASELINE_AGE - 50)
  # Direct fit on the explicitly retained rows verifies unchanged t=5/10/15.
  d <- valid$pheno[-c(1L, 5:9), ]
  d$RESPONSE <- as.numeric(o[1L, d$SAMPLE_ID])
  direct <- .pwas_fit(.pwas_formula(spec_fixture), d)$value
  testthat::expect_equal(result$coefficients$ESTIMATE,
    unname(lme4::fixef(direct)[result$coefficients$TERM]), tolerance = 1e-7)
  # The second participant is excluded; baseline loss does not change the first
  # participant's original baseline age or count them fewer times in summaries.
  retained <- p[!duplicated(p$SUBJECT_ID) & p$SUBJECT_ID != p$SUBJECT_ID[5L], ]
  ages <- retained$BASELINE_AGE
  testthat::expect_equal(result$model_qc$BASELINE_AGE_MEDIAN, median(ages))
  testthat::expect_equal(result$model_qc$BASELINE_AGE_Q1, unname(quantile(ages, .25)))
  testthat::expect_equal(result$model_qc$BASELINE_AGE_Q3, unname(quantile(ages, .75)))
  testthat::expect_equal(result$model_qc$BASELINE_AGE_MEAN, mean(ages))
  testthat::expect_equal(result$model_qc$BASELINE_AGE_SD, sd(ages))
  bands <- result$age_distribution
  testthat::expect_equal(sum(bands$N_SUBJECTS), 159L)
  expected <- table(floor(ages / 5) * 5)
  testthat::expect_equal(bands$AGE_LOWER, as.numeric(names(expected)))
  testthat::expect_equal(bands$N_SUBJECTS, as.integer(expected))
  testthat::expect_equal(result$metadata$input_qc$baseline_age_summary$n_subjects, 160L)
})

testthat::test_that("all-missing and constant analytes remain in every fit ledger", {
  o <- fixture$omics[1:2, ]
  bad <- o
  bad$ANALYTE_NAME <- c("all_missing", "constant")
  bad[1L, -1L] <- NA_real_; bad[2L, -1L] <- 2
  result <- run_fixture(omics = rbind(o, bad))
  testthat::expect_equal(nrow(result$model_qc), 4L)
  testthat::expect_equal(tail(result$model_qc$STATUS, 2), c("insufficient_subjects", "constant_abundance"))
  testthat::expect_equal(length(result$covariance), 4L)
  testthat::expect_null(result$covariance$all_missing)
  testthat::expect_true(all(is.na(subset(result$coefficients, ANALYTE_NAME %in% c("all_missing", "constant"))$P_VALUE)))
  testthat::expect_equal(result$model_qc$N_OBS[3L], 0L)
  age_fields <- c("BASELINE_AGE_MIN", "BASELINE_AGE_Q1", "BASELINE_AGE_MEDIAN",
                  "BASELINE_AGE_Q3", "BASELINE_AGE_MAX", "BASELINE_AGE_MEAN", "BASELINE_AGE_SD")
  testthat::expect_true(all(is.na(result$model_qc[3L, age_fields])))
  testthat::expect_false("all_missing" %in% result$age_distribution$ANALYTE_NAME)
  # Retained-sample summaries are available even when the response is constant.
  testthat::expect_equal(result$model_qc$BASELINE_AGE_MEDIAN[4L],
                         median(fixture$pheno$BASELINE_AGE[!duplicated(fixture$pheno$SUBJECT_ID)]))
  testthat::expect_equal(sum(subset(result$age_distribution, ANALYTE_NAME == "constant")$N_SUBJECTS), 160L)
  m <- result$multiplicity
  testthat::expect_equal(m$N_REQUESTED, rep(4L, nrow(m)))
  testthat::expect_equal(m$N_WITHHELD, rep(2L, nrow(m)))
  age <- subset(result$sex_effects, EFFECT == "age" & ANALYTE_NAME %in% bad$ANALYTE_NAME)
  testthat::expect_equal(nrow(age), 4L)
  testthat::expect_false(any(age$INFERENCE_OK))
  testthat::expect_true(all(is.na(age$BH_P_VALUE)))
  testthat::expect_equal(sum(subset(result$exclusions, ANALYTE_NAME == "all_missing")$N_SAMPLES), 640)
  out <- tempfile("pwas-failed-export-")
  on.exit(unlink(out, recursive = TRUE))
  write_pwas_time(result, out)
  exported <- read.csv(file.path(out, "results.csv"), check.names = FALSE)
  testthat::expect_equal(exported$ANALYTE_NAME, result$model_qc$ANALYTE_NAME)
  testthat::expect_equal(tail(exported$STATUS, 2), c("insufficient_subjects", "constant_abundance"))
  testthat::expect_true(all(is.na(tail(exported[["TIME_YEARS__P_VALUE"]], 2))))
})

testthat::test_that("two common visits cannot identify quadratic time", {
  p <- subset(fixture$pheno, TIME_YEARS %in% c(0, 10))
  o <- fixture$omics[1L, c("ANALYTE_NAME", p$SAMPLE_ID)]
  for (model in c("simple", "age_interactions")) {
    for (random in c("intercept_slope", "intercept")) {
      specification <- pwas_time_spec(50, covariates = spec_fixture$covariates,
                                       random_effects = random, model = model)
      result <- run_fixture(p, o, specification = specification)
      testthat::expect_lt(result$model_qc$FIXED_RANK, result$model_qc$N_FIXED)
      testthat::expect_equal(result$model_qc$STATUS, "rank_deficient")
      testthat::expect_true(all(is.na(result$coefficients$P_VALUE)))
      testthat::expect_true(all(is.na(result$sex_effects$P_VALUE)))
    }
  }
})

testthat::test_that("two varying visits may identify fixed terms but cannot support random slopes", {
  p <- subset(fixture$pheno, TIME_YEARS %in% c(0, 10))
  p$TIME_YEARS[p$TIME_YEARS > 0] <- rep(c(8, 12, 16), length.out = 160L)
  o <- fixture$omics[1L, c("ANALYTE_NAME", p$SAMPLE_ID)]
  result <- run_fixture(p, o)
  testthat::expect_equal(result$model_qc$FIXED_RANK, result$model_qc$N_FIXED)
  testthat::expect_equal(result$model_qc$STATUS, "insufficient_random_effect_observations")
  testthat::expect_true(all(is.na(result$coefficients$P_VALUE)))
  testthat::expect_true(all(is.na(result$sex_effects$P_VALUE)))
})

testthat::test_that("singular random slopes retain direct-fit inference and BH adjustment with flags", {
  p <- fixture$pheno
  t <- p$TIME_YEARS
  i <- rep(seq_len(160), each = 4)
  y <- sin(i) + .04 * t + rep(c(-1, 3, -3, 1), 160) * (.07 + .02 * sin(i))
  o <- fixture$omics[1:2, ]; o[1L, -1L] <- y
  result <- testthat::expect_message(
    run_pwas_time(p, o, spec_fixture, fixture$preprocessing),
    "2/2 analytes have complete coefficient inference")
  testthat::expect_equal(result$model_qc$FULL_SINGULAR, c(TRUE, FALSE))
  testthat::expect_equal(result$model_qc$STATUS, c("singular", "ok"))
  reported <- subset(result$coefficients, ANALYTE_NAME == o$ANALYTE_NAME[1L])
  testthat::expect_true(all(reported$STATUS == "singular"))
  testthat::expect_true(all(reported$INFERENCE_OK))
  testthat::expect_true(all(is.finite(as.matrix(reported[c("DF", "CI_LOW", "CI_HIGH", "P_VALUE")]))))

  d <- p
  d$AGE_C <- d$BASELINE_AGE - 50
  d$FEMALE <- factor(d$FEMALE, levels = c(0, 1))
  d$RESPONSE <- y
  direct <- suppressMessages(lmerTest::lmer(
    direct_formula(),
    data = d, REML = FALSE,
    control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000L))))
  testthat::expect_true(lme4::isSingular(direct))
  ct <- summary(direct, ddf = "Satterthwaite")$coefficients[reported$TERM, ]
  testthat::expect_equal(reported$P_VALUE, unname(ct[, "Pr(>|t|)"]), tolerance = 1e-7)
  testthat::expect_equal(reported$DF, unname(ct[, "df"]), tolerance = 1e-7)
  testthat::expect_equal(reported$CI_LOW,
    unname(ct[, "Estimate"] - qt(.975, ct[, "df"]) * ct[, "Std. Error"]), tolerance = 1e-7)
  testthat::expect_equal(reported$CI_HIGH,
    unname(ct[, "Estimate"] + qt(.975, ct[, "df"]) * ct[, "Std. Error"]), tolerance = 1e-7)
  for (term in unique(result$coefficients$TERM)) {
    tab <- subset(result$coefficients, TERM == term)
    testthat::expect_equal(tab$BH_P_VALUE, p.adjust(tab$P_VALUE, "BH"))
  }
  testthat::expect_true(all(result$multiplicity$N_VALID_P == 2L))
  testthat::expect_true(all(result$multiplicity$N_WITHHELD == 0L))
  testthat::expect_equal(result$metadata$specification$random_effects, "intercept_slope")
  testthat::expect_equal(result$metadata$specification$singular_policy, "flag_only")

  out <- tempfile("pwas-singular-export-")
  on.exit(unlink(out, recursive = TRUE))
  write_pwas_time(result, out)
  exported <- read.csv(file.path(out, "results.csv"), check.names = FALSE)
  testthat::expect_equal(exported$FULL_SINGULAR, c(TRUE, FALSE))
  testthat::expect_equal(exported$STATUS, c("singular", "ok"))
  testthat::expect_true(all(is.finite(exported[["TIME_YEARS__P_VALUE"]])))
  testthat::expect_true(all(is.finite(exported[["TIME_YEARS__CI_LOW"]])))
  testthat::expect_true(all(is.finite(exported[["TIME_YEARS__CI_HIGH"]])))
})

testthat::test_that("each BH family uses exactly its valid p values", {
  for (term in unique(fit_fixture$coefficients$TERM)) {
    tab <- subset(fit_fixture$coefficients, TERM == term)
    testthat::expect_equal(tab$BH_P_VALUE, p.adjust(tab$P_VALUE, "BH"))
  }
  for (sex in unique(fit_fixture$sex_effects$SEX)) {
    for (effect in unique(fit_fixture$sex_effects$EFFECT)) {
      tab <- subset(fit_fixture$sex_effects, SEX == sex & EFFECT == effect)
      testthat::expect_equal(tab$BH_P_VALUE, p.adjust(tab$P_VALUE, "BH"))
    }
  }
})

with_fit_override <- function(replacement, expr) {
  env <- environment(run_pwas_time)
  original <- get(".pwas_fit", envir = env)
  assign(".pwas_fit", replacement, envir = env)
  on.exit(assign(".pwas_fit", original, envir = env))
  force(expr)
}

testthat::test_that("paired models share retained observations and resume independent checkpoints", {
  out <- tempfile("pwas-model-pair-")
  on.exit(unlink(out, recursive = TRUE))
  o <- fixture$omics[1:2, ]
  o[1L, 2L] <- NA_real_
  o[2L, 6:8] <- NA_real_
  original <- .pwas_fit
  calls <- 0L
  counting <- function(formula, data) {
    calls <<- calls + 1L
    original(formula, data)
  }
  run <- function() run_pwas_time_models(fixture$pheno, o, spec_fixture,
    fixture$preprocessing, verbose = FALSE, output_dir = out, checkpoint_every = 1L)
  paired <- with_fit_override(counting, run())
  testthat::expect_equal(calls, 4L)
  testthat::expect_named(paired, c("simple", "age_interactions"))
  testthat::expect_setequal(list.files(out), c("simple", "age_interactions"))
  for (component in c("exclusions", "visit_coverage", "age_distribution"))
    testthat::expect_equal(paired$simple[[component]], paired$age_interactions[[component]])
  for (field in c("ANALYTE_NAME", "N_OBS", "N_SUBJECTS", "N_SUBJECTS_WITH_BASELINE"))
    testthat::expect_equal(paired$simple$model_qc[[field]], paired$age_interactions$model_qc[[field]])
  testthat::expect_equal(paired$age_interactions$model_qc$N_FIXED - paired$simple$model_qc$N_FIXED,
                         rep(4L, 2))
  for (model in names(paired)) {
    result <- paired[[model]]
    testthat::expect_equal(result$metadata$specification$model, model)
    testthat::expect_identical(result$metadata$pipeline_version, "0.6.0")
    testthat::expect_identical(result$metadata$specification$version, "0.4.0")
    testthat::expect_true(result$metadata$checkpoint$complete)
    testthat::expect_setequal(list.files(file.path(out, model)), c("result.rds", "results.csv"))
    exported <- read.csv(file.path(out, model, "results.csv"), check.names = FALSE)
    for (sex in c("men", "women")) {
      family <- subset(result$multiplicity,
                       COMPONENT == "sex_effects" & FAMILY == paste(sex, "/ age"))
      testthat::expect_equal(family$N_VALID_P, 2L)
      age <- subset(result$sex_effects, SEX == sex & EFFECT == "age")
      testthat::expect_identical(age$ANALYTE_NAME, exported$ANALYTE_NAME)
      for (field in c("ESTIMATE", "SE", "DF", "P_VALUE", "BH_P_VALUE"))
        testthat::expect_equal(exported[[paste0("SEX_", sex, "__age__", field)]],
                               age[[field]], tolerance = 1e-12)
      for (effect in unique(result$sex_effects$EFFECT)) {
        rows <- subset(result$sex_effects, SEX == sex & EFFECT == effect)
        testthat::expect_equal(rows$BH_P_VALUE, p.adjust(rows$P_VALUE, "BH"))
      }
    }
  }
  calls <- 0L
  resumed <- with_fit_override(counting, run())
  testthat::expect_equal(calls, 0L)
  testthat::expect_equal(resumed, paired)
  testthat::expect_error(run_pwas_time_models(fixture$pheno, o, spec_fixture,
    fixture$preprocessing, verbose = FALSE, output_dir = file.path(out, "simple")),
    "contains single-model results")
})

testthat::test_that("each eligible protein gets exactly one full-model fit", {
  original <- .pwas_fit
  calls <- 0L
  replacement <- function(formula, data) {
    calls <<- calls + 1L
    testthat::expect_equal(deparse(formula), deparse(.pwas_formula(spec_fixture)))
    original(formula, data)
  }
  result <- with_fit_override(replacement, run_fixture(omics = fixture$omics[1:2, ]))
  testthat::expect_equal(calls, 2L)
  testthat::expect_false(any(c("tests", "contrasts") %in% names(result)))
  testthat::expect_false(any(c("contrasts", "contrast_inference", "association_inference") %in%
                             names(result$metadata$specification)))
  testthat::expect_equal(result$metadata$inference, list(coefficients = "Satterthwaite t",
    sex_effects = "Satterthwaite t contrasts"))
})

testthat::test_that("nonconvergence remains distinct from singularity and withholds inference", {
  original <- .pwas_fit
  replacement <- function(formula, data) {
    captured <- original(formula, data)
    captured$value@optinfo$conv$lme4$messages <- "Model failed to converge (injected diagnostic)"
    captured
  }
  result <- with_fit_override(replacement, run_fixture(omics = fixture$omics[1L, ]))
  testthat::expect_equal(result$model_qc$STATUS, "nonconverged")
  testthat::expect_false(result$model_qc$FULL_CONVERGED)
  testthat::expect_false(result$model_qc$FULL_SINGULAR)
  testthat::expect_true(all(is.na(result$coefficients$P_VALUE)))
  testthat::expect_true(all(is.na(result$sex_effects$P_VALUE)))
  testthat::expect_true(all(is.na(result$sex_effects$BH_P_VALUE)))
})

testthat::test_that("input errors are explicit and do not reveal identifiers", {
  check <- function(p = fixture$pheno, o = fixture$omics, pattern) {
    testthat::expect_error(run_fixture(p, o), pattern)
  }
  p <- fixture$pheno; p$SAMPLE_ID[2L] <- p$SAMPLE_ID[1L]
  check(p = p, pattern = "duplicate samples")
  check(o = fixture$omics[, -2L], pattern = "match exactly")
  p <- fixture$pheno; p$TIME_YEARS[1L] <- 1
  check(p = p, pattern = "TIME_YEARS = 0")
  p <- fixture$pheno; p$BASELINE_AGE[2L] <- p$BASELINE_AGE[2L] + 1
  check(p = p, pattern = "BASELINE_AGE must remain constant")
  p <- fixture$pheno; p$TIME_YEARS[2L] <- 0
  check(p = p, pattern = "duplicate participant-time")
  o <- fixture$omics; o[1L, 2L] <- Inf
  check(o = o, pattern = "infinite")
  p <- fixture$pheno; p$SITE <- as.character(p$SITE); p$SITE[1L] <- "UNKNOWN"
  check(p = p, pattern = "undeclared label")
  testthat::expect_error(pwas_time_spec(50, covariates = list(TIME_YEARS = list(type = "numeric", timing = "baseline"))), "reserved")
  for (name in c(".", "...", "..1", "SEX_men__time")) {
    declaration <- stats::setNames(list(list(type = "numeric", timing = "time_varying")), name)
    testthat::expect_error(pwas_time_spec(50, covariates = declaration), "reserved")
  }
  s <- spec_fixture; s$fit_method <- "REML"
  testthat::expect_error(run_fixture(specification = s), "Fixed specification policies")
  testthat::expect_error(run_pwas_time(fixture$pheno, fixture$omics, spec_fixture, list()), "preprocessing requires")
  testthat::expect_error(run_fixture(cores = 0), "positive integer")
  for (model in list("unknown", NA_character_, c("simple", "age_interactions")))
    testthat::expect_error(pwas_time_spec(50, model = model), "model must be")
  p <- fixture$pheno; p$SITEB <- rep(seq_len(160), each = 4)
  s <- pwas_time_spec(50, covariates = c(spec_fixture$covariates,
    list(SITEB = list(type = "numeric", timing = "baseline"))))
  testthat::expect_error(run_fixture(p, specification = s), "duplicate model coefficient names")
  p <- fixture$pheno
  p$SEX <- ifelse(p$FEMALE == 1L, "_men__time", "reference")
  s <- pwas_time_spec(50, covariates = c(spec_fixture$covariates,
    list(SEX = list(type = "factor", timing = "baseline",
                    levels = c("reference", "_men__time"), reference = "reference"))))
  testthat::expect_error(run_fixture(p, specification = s), "reserved SEX_ coefficient names")
  p <- fixture$pheno; p$SAMPLE_ID[1L] <- "secret_example_identifier"
  error <- tryCatch(run_fixture(p), error = conditionMessage)
  testthat::expect_false(grepl("secret_example_identifier", error, fixed = TRUE))
})

testthat::test_that("serialization is inspectable and cannot overwrite earlier results", {
  out <- tempfile("pwas-test-")
  on.exit(unlink(out, recursive = TRUE))
  # The CSV must align by analyte and term even if coefficient rows are reordered.
  shuffled <- fit_fixture
  shuffled$coefficients <- shuffled$coefficients[rev(seq_len(nrow(shuffled$coefficients))), ]
  shuffled$sex_effects <- shuffled$sex_effects[rev(seq_len(nrow(shuffled$sex_effects))), ]
  paths <- write_pwas_time(shuffled, out)
  testthat::expect_true(all(file.exists(paths)))
  testthat::expect_setequal(list.files(out), c("result.rds", "results.csv"))
  restored <- readRDS(file.path(out, "result.rds"))
  testthat::expect_equal(restored, shuffled)
  exported <- read.csv(file.path(out, "results.csv"), check.names = FALSE)
  testthat::expect_equal(nrow(exported), nrow(fixture$omics))
  testthat::expect_equal(exported$ANALYTE_NAME, fit_fixture$model_qc$ANALYTE_NAME)
  testthat::expect_equal(exported$N_OBS, fit_fixture$model_qc$N_OBS)
  for (term in unique(fit_fixture$coefficients$TERM)) {
    rows <- subset(fit_fixture$coefficients, TERM == term)
    rows <- rows[match(exported$ANALYTE_NAME, rows$ANALYTE_NAME), ]
    for (field in c("ESTIMATE", "SE", "DF", "CI_LOW", "CI_HIGH", "P_VALUE", "BH_P_VALUE", "INFERENCE_OK"))
      testthat::expect_equal(exported[[paste0(term, "__", field)]], rows[[field]], tolerance = 1e-12)
  }
  for (sex in unique(fit_fixture$sex_effects$SEX)) {
    for (effect in unique(fit_fixture$sex_effects$EFFECT)) {
      rows <- subset(fit_fixture$sex_effects, SEX == sex & EFFECT == effect)
      rows <- rows[match(exported$ANALYTE_NAME, rows$ANALYTE_NAME), ]
      for (field in c("ESTIMATE", "SE", "DF", "CI_LOW", "CI_HIGH", "P_VALUE",
                      "BH_P_VALUE", "INFERENCE_OK", "STATUS"))
        testthat::expect_equal(exported[[paste0("SEX_", sex, "__", effect, "__", field)]],
                               rows[[field]], tolerance = 1e-12)
    }
  }
  testthat::expect_error(write_pwas_time(fit_fixture, out), "not empty")
  text <- paste(capture.output(dput(restored)), collapse = "\n")
  testthat::expect_false(grepl("synthetic_person_|synthetic_sample_", text))
  testthat::expect_true(all(c("lme4", "lmerTest", "Matrix") %in% names(restored$metadata$package_versions)))
  testthat::expect_equal(length(restored$metadata$code$source_md5), 5L)
})

testthat::test_that("parallel fitting uses distinct workers and reproduces serial output", {
  testthat::skip_if(.Platform$OS.type != "unix")
  result <- run_fixture(cores = 2L)
  testthat::expect_equal(length(result$metadata$observed_worker_pids), 2L)
  testthat::expect_false(Sys.getpid() %in% result$metadata$observed_worker_pids)
  for (component in c("coefficients", "sex_effects", "covariance", "age_distribution"))
    testthat::expect_equal(result[[component]], fit_fixture[[component]], tolerance = 1e-10)
})

testthat::test_that("interrupted runs resume from saved proteins and finalize BH only at completion", {
  out <- tempfile("pwas-resume-")
  on.exit(unlink(out, recursive = TRUE))
  original <- .pwas_fit
  calls <- 0L
  interrupted <- function(formula, data) {
    calls <<- calls + 1L
    if (calls == 3L) stop("simulated interruption")
    original(formula, data)
  }
  run <- function(p = fixture$pheno, o = fixture$omics, s = spec_fixture,
                  preprocessing = fixture$preprocessing) {
    run_pwas_time(p, o, s, preprocessing, output_dir = out,
                  checkpoint_every = 2L, verbose = FALSE)
  }
  testthat::expect_error(with_fit_override(interrupted, run()), "simulated interruption")
  partial <- readRDS(file.path(out, "result.rds"))
  testthat::expect_equal(partial$metadata$checkpoint$n_completed, 2L)
  testthat::expect_equal(partial$metadata$checkpoint$n_total, 6L)
  testthat::expect_false(partial$metadata$checkpoint$complete)
  testthat::expect_equal(partial$model_qc$ANALYTE_NAME, fixture$omics$ANALYTE_NAME[1:2])
  testthat::expect_setequal(unique(partial$age_distribution$ANALYTE_NAME), fixture$omics$ANALYTE_NAME[1:2])
  testthat::expect_equal(partial$metadata$input_qc$baseline_age_summary,
                         fit_fixture$metadata$input_qc$baseline_age_summary)
  testthat::expect_true(all(is.finite(partial$coefficients$P_VALUE)))
  testthat::expect_true(all(is.na(partial$coefficients$BH_P_VALUE)))
  testthat::expect_true(all(is.finite(partial$sex_effects$P_VALUE)))
  testthat::expect_true(all(is.na(partial$sex_effects$BH_P_VALUE)))
  csv <- read.csv(file.path(out, "results.csv"), check.names = FALSE)
  testthat::expect_equal(nrow(csv), 2L)
  testthat::expect_true(all(is.na(csv[["TIME_YEARS__BH_P_VALUE"]])))
  testthat::expect_true(all(is.na(csv[["SEX_women__age_time_squared__BH_P_VALUE"]])))
  testthat::expect_equal(nrow(subset(partial$sex_effects, EFFECT == "age")), 4L)
  testthat::expect_equal(csv[["SEX_women__age__BH_P_VALUE"]], rep(NA, 2L))

  saved_hashes <- tools::md5sum(list.files(out, full.names = TRUE))
  altered <- fixture$omics; altered[1, 2] <- altered[1, 2] + 1
  testthat::expect_error(run(o = altered), "Checkpoint inputs")
  altered_spec <- spec_fixture; altered_spec$age_center <- 45
  testthat::expect_error(run(s = altered_spec), "Checkpoint inputs")
  altered_spec <- spec_fixture; altered_spec$model <- "simple"
  testthat::expect_error(run(s = altered_spec), "Checkpoint inputs")
  altered_preprocessing <- fixture$preprocessing
  altered_preprocessing$normalization <- "Changed normalization"
  testthat::expect_error(run(preprocessing = altered_preprocessing), "Checkpoint inputs")
  testthat::expect_equal(tools::md5sum(list.files(out, full.names = TRUE)), saved_hashes)

  calls <- 0L
  counting <- function(formula, data) {
    calls <<- calls + 1L
    original(formula, data)
  }
  resumed <- with_fit_override(counting, run())
  testthat::expect_equal(calls, 4L)
  testthat::expect_true(resumed$metadata$checkpoint$complete)
  for (component in c("coefficients", "sex_effects", "covariance", "exclusions", "visit_coverage", "age_distribution", "multiplicity"))
    testthat::expect_equal(resumed[[component]], fit_fixture[[component]], tolerance = 1e-10)
  testthat::expect_equal(readRDS(file.path(out, "result.rds")), resumed)
  testthat::expect_setequal(list.files(out, all.files = TRUE, no.. = TRUE), c("result.rds", "results.csv"))
  csv <- read.csv(file.path(out, "results.csv"), check.names = FALSE)
  testthat::expect_equal(csv$ANALYTE_NAME, fixture$omics$ANALYTE_NAME)
  testthat::expect_true(all(is.finite(csv[["TIME_YEARS__BH_P_VALUE"]])))
  women_age <- subset(fit_fixture$sex_effects, SEX == "women" & EFFECT == "age")
  testthat::expect_equal(csv[["SEX_women__age__BH_P_VALUE"]], p.adjust(women_age$P_VALUE, "BH"),
                         tolerance = 1e-12)
  calls <- 0L
  restored <- with_fit_override(counting, run())
  testthat::expect_equal(calls, 0L)
  testthat::expect_equal(restored, resumed)
})

testthat::test_that("checkpoint ETA uses only work completed since the current invocation started", {
  resumed <- .pwas_progress_message(200L, 1000L, 100L, 120, 60)
  testthat::expect_equal(resumed,
    "[PWAS_Time] Saved 200/1000 analytes (20.0%); elapsed 2m 00s; ETA ~8m 00s.")
  testthat::expect_match(.pwas_progress_message(1000L, 1000L, 100L, 3661, 500),
                         "elapsed 1h 01m 01s; ETA ~0s.", fixed = TRUE)
  testthat::expect_match(.pwas_progress_message(100L, 1000L, 100L, 120, 0),
                         "ETA ~pending", fixed = TRUE)
})

testthat::test_that("parallel checkpoints preserve results and report progress with ETA", {
  testthat::skip_if(.Platform$OS.type != "unix")
  out <- tempfile("pwas-parallel-checkpoint-")
  on.exit(unlink(out, recursive = TRUE))
  messages <- character()
  result <- withCallingHandlers(
    run_pwas_time(fixture$pheno, fixture$omics, spec_fixture, fixture$preprocessing,
                  n_cores = 2L, output_dir = out, checkpoint_every = 3L, verbose = TRUE),
    message = function(condition) {
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleMessage")
    })
  testthat::expect_true(result$metadata$checkpoint$complete)
  testthat::expect_gte(length(result$metadata$observed_worker_pids), 2L)
  testthat::expect_false(Sys.getpid() %in% result$metadata$observed_worker_pids)
  for (component in c("coefficients", "sex_effects", "covariance", "age_distribution"))
    testthat::expect_equal(result[[component]], fit_fixture[[component]], tolerance = 1e-10)
  progress <- messages[grepl("[PWAS_Time] Saved ", messages, fixed = TRUE)]
  testthat::expect_length(progress, 2L)
  testthat::expect_match(progress[1L], "Saved 3/6 analytes (50.0%); elapsed ", fixed = TRUE)
  testthat::expect_match(progress[1L], "; ETA ~", fixed = TRUE)
  testthat::expect_match(progress[2L], "Saved 6/6 analytes (100.0%); elapsed ", fixed = TRUE)
  testthat::expect_match(progress[2L], "; ETA ~0s.", fixed = TRUE)
})

testthat::test_that("checkpointing preserves earlier exports and rejects invalid batch sizes", {
  out <- tempfile("pwas-old-export-")
  on.exit(unlink(out, recursive = TRUE))
  write_pwas_time(fit_fixture, out)
  saved_hashes <- tools::md5sum(list.files(out, full.names = TRUE))
  testthat::expect_error(run_pwas_time(fixture$pheno, fixture$omics, spec_fixture,
    fixture$preprocessing, output_dir = out, verbose = FALSE), "not a resumable checkpoint")
  testthat::expect_equal(tools::md5sum(list.files(out, full.names = TRUE)), saved_hashes)
  for (size in c(0, NA_real_, Inf, 1.5)) {
    testthat::expect_error(run_pwas_time(fixture$pheno, fixture$omics, spec_fixture,
      fixture$preprocessing, output_dir = out, checkpoint_every = size, verbose = FALSE),
      "checkpoint_every must be a positive integer")
  }
})
