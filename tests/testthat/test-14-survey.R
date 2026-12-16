# Agreement with the survey package: as_svydesign(), the estimators of
# surv_lineage_prevalence() and the intervals of surv_design_ci().

# Three regions with unequal sequencing rates over six weeks. Region_C has
# one to three sequences in a week and none in one week, so the case covers
# cells with a single sequence and an empty cell.
survey_case <- function(seed = 2026) {
  sim <- surv_simulate(n_regions = 3, n_weeks = 6,
                       sequencing_rates = c(0.2, 0.05, 0.02),
                       total_positive_per_week = 4000, seed = seed)
  design <- surv_design(sim$sequences, ~ region,
                        sim$population[c("region", "seq_rate")],
                        sim$population)
  list(sim = sim, design = design)
}

by_period <- function(des, ...) {
  out <- survey::svyby(~surv_target, ~surv_period, des, survey::svymean, ...)
  data.frame(time = as.character(out$surv_period), est = out$surv_target,
             se = out$se)
}

test_that("as_svydesign carries over records, weights and strata", {
  skip_if_not_installed("survey")
  case <- survey_case()
  des <- as_svydesign(case$design, lineage = "BA.5")
  expect_s3_class(des, "survey.design2")
  v <- des$variables
  expect_equal(nrow(v), case$design$n_obs)
  rate <- case$sim$population$seq_rate[
    match(v$region, case$sim$population$region)
  ]
  expect_equal(v$surv_rate, rate)
  expect_equal(v$surv_weight, 1 / rate)
  expect_equal(as.numeric(stats::weights(des)), 1 / rate)
  expect_equal(v$surv_period, v$epiweek)
  expect_equal(v$surv_stratum, paste(v$region, v$epiweek, sep = " | "))
  expect_equal(v$surv_target, as.numeric(v$lineage == "BA.5"))
  # one sampling unit per sequence
  expect_equal(nrow(unique(des$cluster)), nrow(v))
  expect_false("surv_target" %in% names(as_svydesign(case$design)$variables))
  expect_false("surv_fpc" %in% names(v))
})

test_that("as_svydesign follows the time argument", {
  skip_if_not_installed("survey")
  case <- survey_case()
  monthly <- as_svydesign(case$design, time = "month")$variables
  expect_equal(monthly$surv_period,
               format(monthly$collection_date, "%Y-%m"))
  plain <- as_svydesign(case$design, time = NULL)$variables
  expect_false("surv_period" %in% names(plain))
  expect_equal(plain$surv_stratum, plain$region)
})

test_that("as_svydesign rejects unusable input", {
  skip_if_not_installed("survey")
  case <- survey_case()
  expect_error(as_svydesign(case$sim$sequences), "surv_design")
  expect_error(as_svydesign(case$design, time = "no_such_column"),
               "not recognized")
  expect_warning(as_svydesign(case$design, lineage = "no_such_lineage"),
                 "not found")
  clash <- case$design
  clash$data$surv_weight <- 1
  expect_error(as_svydesign(clash), "surv_weight")
  clash <- case$design
  clash$data$surv_fpc <- 1
  expect_error(as_svydesign(clash), "surv_fpc")
})

test_that("as_svydesign treats missing time values as the estimators do", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  case <- survey_case()
  rebuild <- function(sequences) {
    surv_design(sequences, ~ region,
                case$sim$population[c("region", "seq_rate")],
                case$sim$population)
  }
  # No collection date: both functions leave the records out of every
  # period, with the same warning, whatever the time setting. Before, they
  # formed the epiweek "NA-WNA" and were an error for a month or a date.
  undated <- case$sim$sequences
  gone <- which(undated$region == "Region_A")[1:6]
  undated$collection_date[gone] <- NA
  design <- rebuild(undated)
  left_out <- "6 records with a missing time value were left out"
  for (time in c("epiweek", "month", "date")) {
    expect_warning(
      ours <- surv_lineage_prevalence(design, "BA.5", time = time,
                                      min_obs = 1L)$estimates,
      left_out
    )
    expect_warning(
      des <- as_svydesign(design, time = time, lineage = "BA.5"),
      left_out
    )
    expect_equal(nrow(des$variables), design$n_obs - 6L)
    expect_false(anyNA(des$variables$surv_period))
    expect_identical(des$variables$sequence_id,
                     undated$sequence_id[-gone])
    ref <- by_period(des)
    expect_equal(as.character(ours$time), ref$time)
    expect_equal(ours$prevalence, ref$est, tolerance = 1e-12)
    expect_equal(ours$se, ref$se, tolerance = 1e-10)
  }
  # the correction uses the numbers of sequences that are left
  expect_warning(
    des <- as_svydesign(design, lineage = "BA.5", fpc = TRUE), left_out
  )
  v <- des$variables
  n_cell <- as.numeric(table(v$surv_stratum)[v$surv_stratum])
  expect_equal(v$surv_fpc, n_cell / v$surv_rate)
  # without periods no record is left out
  des <- expect_no_warning(as_svydesign(design, time = NULL))
  expect_equal(nrow(des$variables), design$n_obs)
})

# The design of survey_case() in which four sequences have no lineage: one
# of the three of Region_C in the first week and, in the second week, the
# only one of Region_C and two of Region_A. `kept` is the design without
# them.
untyped_case <- function() {
  case <- survey_case()
  sequences <- case$sim$sequences
  weeks <- sort(unique(sequences$epiweek))
  in_cell <- function(week, region) {
    which(sequences$epiweek == weeks[week] & sequences$region == region)
  }
  gone <- c(in_cell(1, "Region_C")[1], in_cell(2, "Region_C"),
            in_cell(2, "Region_A")[1:2])
  sequences$lineage[gone] <- NA
  design <- surv_design(sequences, ~ region,
                        case$sim$population[c("region", "seq_rate")],
                        case$sim$population)
  list(gone = gone, design = design,
       kept = surv_filter(design, !is.na(lineage)))
}

test_that("as_svydesign leaves out a sequence without a lineage", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  case <- untyped_case()
  for (fpc in c(FALSE, TRUE)) {
    method <- if (fpc) "horvitz_thompson" else "hajek"
    expect_warning(
      ours <- surv_lineage_prevalence(case$design, "BA.5", method = method,
                                      min_obs = 1L)$estimates,
      "4 sequences with a missing lineage were left out"
    )
    expect_false(anyNA(ours$prevalence))
    # Before, the four sequences were kept with `surv_target` NA: svymean()
    # gave NA for their two weeks, and with na.rm = TRUE another standard
    # error, as survey still counted them in the samples of their strata.
    expect_warning(
      des <- as_svydesign(case$design, lineage = "BA.5", fpc = fpc),
      "4 sequences with a missing lineage were left out"
    )
    expect_identical(nrow(des$variables), case$design$n_obs - 4L)
    expect_false(anyNA(des$variables$surv_target))
    ref <- by_period(des)
    expect_equal(ours$prevalence, ref$est, tolerance = 1e-12)
    expect_equal(ours$se, ref$se, tolerance = 1e-10)
    # the design is the one built after removing the sequences
    expect_equal(des$variables,
                 as_svydesign(case$kept, lineage = "BA.5", fpc = fpc)$variables)
  }
  # without `lineage`, every sequence is kept
  expect_identical(nrow(as_svydesign(case$design)$variables),
                   case$design$n_obs)
  # with no lineage at all, the survey design would have no rows
  none <- case$design
  none$data$lineage <- NA_character_
  expect_error(as_svydesign(none, lineage = "BA.5"),
               "No sequence with a time value has a lineage")
  expect_error(as_svydesign(none, time = NULL, lineage = "BA.5"),
               "No sequence has a lineage")
})

test_that("surv_design_ci counts the strata of sequences with a lineage", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  case <- untyped_case()
  for (fpc in c(FALSE, TRUE)) {
    method <- if (fpc) "horvitz_thompson" else "hajek"
    prev <- suppressWarnings(
      surv_lineage_prevalence(case$design, "BA.5", method = method,
                              conf_level = 0.9)
    )
    logit <- surv_design_ci(prev)
    beta <- surv_design_ci(prev, method = "beta")
    expect_false(anyNA(logit$ci_lower))
    des <- as_svydesign(case$kept, lineage = "BA.5", fpc = fpc)
    for (i in seq_len(nrow(logit))) {
      sub <- subset(des, surv_period == logit$time[i])
      # In the second week, Region_C has no sequence with a lineage, so
      # two strata are left. Before, the bounds of the two weeks were NA.
      expect_equal(logit$df[i], survey::degf(sub))
      ref <- function(m) {
        as.numeric(attr(survey::svyciprop(~I(surv_target == 1), sub,
                                          method = m, level = 0.9), "ci"))
      }
      expect_equal(c(logit$ci_lower[i], logit$ci_upper[i]), ref("xlogit"),
                   tolerance = 1e-10)
      expect_equal(c(beta$ci_lower[i], beta$ci_upper[i]), ref("beta"),
                   tolerance = 1e-10)
    }
    expect_identical(logit, surv_design_ci(
      surv_lineage_prevalence(case$kept, "BA.5", method = method,
                              conf_level = 0.9)
    ))
  }
})

test_that("surv_design_ci leaves out a stratum without any lineage", {
  # The two strata of the hand-made design below and a third, C, with two
  # sequences that have no lineage: 8 - 2 = 6 degrees of freedom, not
  # 8 - 3.
  design <- make_stratified_design(
    list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0), C = c(0, 0)),
    n_positive = c(8, 16, 8)
  )
  design$data$lineage[design$data$region == "C"] <- NA
  expect_warning(
    prev <- surv_lineage_prevalence(design, "target"),
    "2 sequences with a missing lineage were left out"
  )
  ci <- surv_design_ci(prev)
  expect_equal(ci$df, 6)
  two <- make_stratified_design(list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0)),
                                n_positive = c(8, 16))
  expect_equal(ci, surv_design_ci(surv_lineage_prevalence(two, "target")))

  # no sequence has a lineage: no period and no interval
  design$data$lineage <- NA_character_
  prev <- suppressWarnings(surv_lineage_prevalence(design, "target"))
  expect_warning(none <- surv_design_ci(prev), "has no periods")
  expect_identical(nrow(none), 0L)
  expect_named(none, names(ci))
})

test_that("as_svydesign ignores a data column named seq_rate", {
  skip_if_not_installed("survey")
  case <- survey_case()
  plain <- as_svydesign(case$design, lineage = "BA.5")
  named <- case$design
  named$data$seq_rate <- 0.5
  des <- as_svydesign(named, lineage = "BA.5")
  expect_equal(des$variables$surv_rate, plain$variables$surv_rate)
  expect_equal(des$variables$surv_weight, plain$variables$surv_weight)
  # the column of the data is passed on as it is
  expect_equal(des$variables$seq_rate, rep(0.5, nrow(des$variables)))
})

test_that("Hajek agrees with svymean in every period", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  for (seed in c(2026, 7)) {
    case <- survey_case(seed)
    for (lin in c("BA.5", "BA.2.86")) {
      ours <- surv_lineage_prevalence(case$design, lin, min_obs = 1L)
      ref <- by_period(as_svydesign(case$design, lineage = lin))
      expect_equal(ours$estimates$time, ref$time)
      expect_equal(ours$estimates$prevalence, ref$est, tolerance = 1e-12)
      expect_equal(ours$estimates$se, ref$se, tolerance = 1e-10)
    }
  }
})

test_that("Horvitz-Thompson agrees with svymean under the fpc", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  case <- survey_case()
  ours <- surv_lineage_prevalence(case$design, "BA.5", min_obs = 1L,
                                  method = "horvitz_thompson")
  ref <- by_period(as_svydesign(case$design, lineage = "BA.5", fpc = TRUE))
  expect_equal(ours$estimates$prevalence, ref$est, tolerance = 1e-12)
  expect_equal(ours$estimates$se, ref$se, tolerance = 1e-10)
  # without the correction the standard error is that of "hajek", larger
  no_fpc <- by_period(as_svydesign(case$design, lineage = "BA.5"))
  expect_true(all(ours$estimates$se < no_fpc$se))
})

test_that("the fpc is passed as population sizes", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  case <- survey_case()
  des <- as_svydesign(case$design, lineage = "BA.5", fpc = TRUE)
  v <- des$variables
  n_cell <- as.numeric(table(v$surv_stratum)[v$surv_stratum])
  expect_equal(v$surv_fpc, n_cell / v$surv_rate)
  # the same standard errors as with the rates as sampling fractions
  fractions <- survey::svydesign(ids = ~1, strata = ~surv_stratum,
                                 weights = ~surv_weight, fpc = ~surv_rate,
                                 data = v)
  expect_equal(by_period(des)$se, by_period(fractions)$se,
               tolerance = 1e-12)
})

test_that("fpc = TRUE works when every sequencing rate is 1", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  sim <- surv_simulate(n_regions = 2, n_weeks = 3, seed = 1,
                       sequencing_rates = c(1, 1),
                       total_positive_per_week = 60)
  design <- surv_design(sim$sequences, ~ region,
                        c(Region_A = 1, Region_B = 1), sim$population)
  ours <- surv_lineage_prevalence(design, "BA.5",
                                  method = "horvitz_thompson")$estimates
  # survey reads a column of ones as population sizes and fails
  ref <- by_period(as_svydesign(design, lineage = "BA.5", fpc = TRUE))
  expect_equal(ref$time, ours$time)
  expect_equal(ref$est, ours$prevalence, tolerance = 1e-12)
  # every case is sequenced: no sampling variance
  expect_equal(ref$se, rep(0, 3))
  expect_equal(ours$se, ref$se)
})

test_that("fpc = TRUE is an error when every population size is one", {
  skip_if_not_installed("survey")
  # One sequence in every cell of region and week, all rates 1: survey
  # reads the sizes, all 1, as sampling fractions and fails.
  sequences <- data.frame(
    region = rep(c("A", "B"), 2),
    lineage = c("x", "y", "x", "x"),
    collection_date = as.Date("2024-01-01") + c(0, 0, 7, 7)
  )
  population <- data.frame(region = c("A", "B"), seq_rate = 1)
  design <- surv_design(sequences, ~ region, population, population,
                        date_reported = NULL)
  expect_error(as_svydesign(design, lineage = "x", fpc = TRUE),
               "population of one")
  expect_error(as_svydesign(design, fpc = TRUE), "fpc = FALSE")
  # every case is sequenced: the standard error it would give is 0
  ours <- surv_lineage_prevalence(design, "x", method = "horvitz_thompson",
                                  min_obs = 1L)$estimates
  expect_equal(ours$se, c(0, 0))
  des <- as_svydesign(design, lineage = "x")
  expect_s3_class(des, "survey.design2")
  expect_equal(nrow(des$variables), 4L)
  # one cell with two sequences is enough for survey to read sizes
  more <- surv_design(rbind(sequences, sequences[1, ]), ~ region,
                      population, population, date_reported = NULL)
  des <- as_svydesign(more, lineage = "x", fpc = TRUE)
  expect_equal(des$variables$surv_fpc, c(2, 1, 1, 1, 2))
})

test_that("a period subset of the design gives the same as svyby", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  case <- survey_case()
  ours <- surv_lineage_prevalence(case$design, "BA.5")$estimates
  des <- as_svydesign(case$design, lineage = "BA.5")
  week <- ours$time[2]
  ref <- survey::svymean(~surv_target, subset(des, surv_period == week))
  expect_equal(ours$prevalence[2], as.numeric(stats::coef(ref)),
               tolerance = 1e-12)
  expect_equal(ours$se[2], as.numeric(survey::SE(ref)), tolerance = 1e-10)
})

test_that("with time = NULL periods are domains with another variance", {
  skip_if_not_installed("survey")
  case <- survey_case()
  ours <- surv_lineage_prevalence(case$design, "BA.5",
                                  min_obs = 1L)$estimates
  des <- as_svydesign(case$design, time = NULL, lineage = "BA.5")
  dom <- survey::svyby(~surv_target, ~epiweek, des, survey::svymean)
  # the same point estimates
  expect_equal(ours$prevalence, dom$surv_target, tolerance = 1e-12)
  # the domain variance centers the residuals over all sequences of a
  # stratum, not over those of the period
  expect_true(all(abs(ours$se - dom$se) > 1e-6))
  expect_equal(ours$se, dom$se, tolerance = 0.1)
})

test_that("post-stratified agrees with survey::postStratify", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  case <- survey_case()
  # the week in which Region_C has no sequences is flagged, with a warning
  expect_warning(
    ours <- surv_lineage_prevalence(case$design, "BA.5",
                                    method = "poststratified")$estimates,
    "no sequences"
  )
  des <- as_svydesign(case$design, lineage = "BA.5")
  pop <- data.frame(region = case$sim$population$region,
                    Freq = case$sim$population$pop_total)
  complete <- ours$time[ours$flag == "ok"]
  expect_length(complete, 5L)
  for (week in complete) {
    ps <- survey::postStratify(subset(des, surv_period == week),
                               ~region, pop)
    ref <- survey::svymean(~surv_target, ps)
    row <- ours$time == week
    expect_equal(ours$prevalence[row], as.numeric(stats::coef(ref)),
                 tolerance = 1e-12)
    expect_equal(ours$se[row], as.numeric(survey::SE(ref)),
                 tolerance = 1e-10)
  }
})

test_that("surv_design_ci agrees with svyciprop", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  case <- survey_case()
  for (fpc in c(FALSE, TRUE)) {
    method <- if (fpc) "horvitz_thompson" else "hajek"
    prev <- surv_lineage_prevalence(case$design, "BA.5", method = method,
                                    conf_level = 0.9)
    logit <- surv_design_ci(prev)
    beta <- surv_design_ci(prev, method = "beta")
    des <- as_svydesign(case$design, lineage = "BA.5", fpc = fpc)
    for (i in seq_len(nrow(logit))) {
      sub <- subset(des, surv_period == logit$time[i])
      expect_equal(logit$df[i], survey::degf(sub))
      ref <- function(m) {
        as.numeric(attr(survey::svyciprop(~I(surv_target == 1), sub,
                                          method = m, level = 0.9), "ci"))
      }
      ours <- c(logit$ci_lower[i], logit$ci_upper[i])
      expect_equal(ours, ref("xlogit"), tolerance = 1e-10)
      expect_equal(ours, ref("logit"), tolerance = 1e-6)
      expect_equal(c(beta$ci_lower[i], beta$ci_upper[i]), ref("beta"),
                   tolerance = 1e-10)
    }
  }
})

test_that("surv_design_ci works by hand on a two-stratum design", {
  # Stratum A: weight 2, indicators 1, 0, 0, 0; stratum B: weight 4,
  # indicators 1, 1, 1, 0. Prevalence 14/24, se sqrt(5)/12, 8 - 2 = 6
  # degrees of freedom.
  design <- make_stratified_design(list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0)),
                                   n_positive = c(8, 16))
  prev <- surv_lineage_prevalence(design, "target")
  ci <- surv_design_ci(prev)
  expect_named(ci, c("time", "lineage", "prevalence", "se", "df",
                     "ci_lower", "ci_upper", "ci_method"))
  p <- 14 / 24
  se <- sqrt(5) / 12
  half <- stats::qt(0.975, 6) * se / (p * (1 - p))
  expect_equal(ci$df, 6)
  expect_equal(ci$ci_lower, stats::plogis(stats::qlogis(p) - half),
               tolerance = 1e-12)
  expect_equal(ci$ci_upper, stats::plogis(stats::qlogis(p) + half),
               tolerance = 1e-12)
  expect_equal(ci$ci_method, "logit")
  # a higher level gives a wider interval, and the level of the object is
  # the default
  wide <- surv_design_ci(prev, conf_level = 0.99)
  expect_lt(wide$ci_lower, ci$ci_lower)
  expect_gt(wide$ci_upper, ci$ci_upper)
  # Korn-Graubard: effective size p (1 - p) / se^2 = 7, times
  # (qt(0.025, 7) / qt(0.025, 6))^2
  n_eff <- 7 * (stats::qt(0.025, 7) / stats::qt(0.025, 6))^2
  beta <- surv_design_ci(prev, method = "beta")
  expect_equal(beta$ci_lower,
               stats::qbeta(0.025, n_eff * p, n_eff * (1 - p) + 1),
               tolerance = 1e-12)
  expect_equal(beta$ci_upper,
               stats::qbeta(0.975, n_eff * p + 1, n_eff * (1 - p)),
               tolerance = 1e-12)
})

test_that("surv_design_ci gives NA where the variance has no information", {
  # no target sequence: prevalence 0 and se 0
  none <- make_stratified_design(list(A = c(0, 0, 0), B = c(0, 0, 0)),
                                 n_positive = c(6, 12))
  ci <- surv_design_ci(surv_lineage_prevalence(none, "other"))
  expect_equal(ci$prevalence, 1)
  expect_true(is.na(ci$ci_lower) && is.na(ci$ci_upper))
  # periods below min_obs have no estimate
  thin <- make_stratified_design(list(A = c(1, 0), B = c(1, 0)),
                                 n_positive = c(4, 8))
  ci <- surv_design_ci(surv_lineage_prevalence(thin, "target"))
  expect_true(is.na(ci$prevalence) && is.na(ci$ci_lower))
  # one sequence per stratum: no degrees of freedom
  single <- make_stratified_design(list(A = 1, B = 0), n_positive = c(4, 8))
  ci <- surv_design_ci(surv_lineage_prevalence(single, "target",
                                               min_obs = 1L))
  expect_equal(ci$df, 0)
  expect_true(is.na(ci$ci_lower) && is.na(ci$ci_upper))
  expect_error(surv_design_ci(none), "surv_prevalence")
})

test_that("surv_design_ci uses n - 1 degrees of freedom for naive", {
  design <- make_stratified_design(list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0)),
                                   n_positive = c(8, 16))
  ci <- surv_design_ci(surv_naive_prevalence(design, "target"))
  expect_equal(ci$df, 7)
  half <- stats::qt(0.975, 7) * sqrt(0.25 / 8) / 0.25
  expect_equal(ci$ci_upper, stats::plogis(half), tolerance = 1e-12)
})

test_that("the stored Wilson interval is not a svyciprop interval", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")
  case <- survey_case()
  prev <- surv_lineage_prevalence(case$design, "BA.5")$estimates
  des <- as_svydesign(case$design, lineage = "BA.5")
  sub <- subset(des, surv_period == prev$time[1])
  # Wilson on the Kish effective sample size, as documented
  w <- stats::weights(sub)[stats::weights(sub) > 0]
  n_kish <- sum(w)^2 / sum(w^2)
  expect_equal(prev$effective_n[1], n_kish, tolerance = 1e-10)
  # survey's "wilson" uses p (1 - p) / se^2 and a t quantile instead
  ref <- as.numeric(attr(survey::svyciprop(~I(surv_target == 1), sub,
                                           method = "wilson"), "ci"))
  n_design <- prev$prevalence[1] * (1 - prev$prevalence[1]) / prev$se[1]^2
  expect_gt(abs(n_design - n_kish), 1)
  expect_gt(max(abs(c(prev$ci_lower[1], prev$ci_upper[1]) - ref)), 1e-4)
})

test_that("as_svydesign stops when no sequence has a time value", {
  skip_if_not_installed("survey")
  case <- survey_case()
  undated <- case$sim$sequences
  undated$collection_date <- as.Date(NA)
  undated$batch <- NA_character_
  design <- surv_design(undated, ~ region,
                        case$sim$population[c("region", "seq_rate")],
                        case$sim$population)
  # Before, survey stopped with an error about 'rowSums'.
  for (time in c("epiweek", "month", "date", "batch")) {
    # an error only: the warning about records left out is not given
    expect_no_warning(
      expect_error(as_svydesign(design, time = time, lineage = "BA.5"),
                   "No sequence has a time value"),
      class = "survinger_missing_time"
    )
    expect_error(as_svydesign(design, time = time, fpc = TRUE),
                 "`time = NULL` builds the design without periods")
  }
  des <- expect_no_warning(as_svydesign(design, time = NULL,
                                        lineage = "BA.5"))
  expect_equal(nrow(des$variables), design$n_obs)
})

test_that("surv_design_ci has no rows when there is no period", {
  case <- survey_case()
  undated <- case$sim$sequences
  undated$collection_date <- as.Date(NA)
  design <- surv_design(undated, ~ region,
                        case$sim$population[c("region", "seq_rate")],
                        case$sim$population)
  full <- surv_design_ci(surv_lineage_prevalence(case$design, "BA.5"))
  for (time in c("epiweek", "month", "date")) {
    suppressWarnings({
      prev <- surv_lineage_prevalence(design, "BA.5", time = time)
      naive <- surv_naive_prevalence(design, "BA.5", time = time)
    })
    for (method in c("logit", "beta")) {
      expect_warning(ci <- surv_design_ci(prev, method),
                     "has no periods, so no interval is computed")
      expect_identical(nrow(ci), 0L)
      expect_named(ci, names(full))
      expect_identical(vapply(ci[-1], typeof, ""),
                       vapply(full[-1], typeof, ""))
      expect_warning(ci <- surv_design_ci(naive, method), "has no periods")
      expect_named(ci, names(full))
    }
  }
})
