test_that("adjusted prevalence runs end-to-end", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 77)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  delay <- surv_estimate_delay(d)
  adj <- surv_adjusted_prevalence(d, delay, "BA.2.86")
  expect_s3_class(adj, "surv_adjusted")
  expect_true(nrow(adj$estimates) > 0)
  vals <- adj$estimates$prevalence[!is.na(adj$estimates$prevalence)]
  expect_true(all(vals >= 0 & vals <= 1))
})

test_that("adjusted has both components", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 78)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  delay <- surv_estimate_delay(d)
  adj <- surv_adjusted_prevalence(d, delay, "BA.2.86")
  expect_s3_class(adj$design_component, "surv_prevalence")
  expect_s3_class(adj$delay_component, "surv_nowcast")
})

test_that("print.surv_adjusted works", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 79)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  delay <- surv_estimate_delay(d)
  adj <- surv_adjusted_prevalence(d, delay, "BA.2.86")
  expect_no_error(print(adj))
})

test_that("adjusted prevalence is the same with weights 2 and 4 or 20 and 40", {
  # Stratum A: 4 of 8 positives sequenced (weight 2), 1 target. Stratum B:
  # 4 of 16 sequenced (weight 4), 3 targets. All sequences share a collection
  # date, so one reporting probability r applies to both strata and cancels:
  # (2 * 1 + 4 * 3) / (2 * 4 + 4 * 4) = 7/12.
  targets <- list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0))
  delays <- rep(1:4, 2)
  design <- make_stratified_design(targets, c(8, 16), delays = delays)
  design10 <- make_stratified_design(targets, c(80, 160), delays = delays)
  delay <- surv_estimate_delay(design, distribution = "poisson")
  adj <- surv_adjusted_prevalence(design, delay, "target")$estimates
  adj10 <- surv_adjusted_prevalence(design10, delay, "target")$estimates
  expect_equal(adj$prevalence, 7 / 12, tolerance = 1e-12)
  expect_equal(adj10$prevalence, 7 / 12, tolerance = 1e-12)

  # The last report is 4 days after collection. Design variance
  # (4 * 2^2 + 4 * 4^2) p (1 - p) / 24^2 = p (1 - p) / 7.2, delay variance
  # (2^2 * 1 + 4^2 * 3) (1 - r) / 24^2 = 52 (1 - r) / 576; weights 20 and 40
  # multiply numerators and denominators by 100.
  r <- surv_reporting_probability(delay, 4)
  se <- sqrt((7 / 12) * (5 / 12) / 7.2 + 52 * (1 - r) / 576)
  expect_equal(adj$se, se, tolerance = 1e-10)
  expect_equal(adj10$se, se, tolerance = 1e-10)

  z <- stats::qnorm(0.975)
  bounds <- c(max(0, 7 / 12 - z * se), min(1, 7 / 12 + z * se))
  expect_equal(c(adj$ci_lower, adj$ci_upper), bounds, tolerance = 1e-10)
  expect_equal(c(adj10$ci_lower, adj10$ci_upper), bounds, tolerance = 1e-10)
  expect_gte(adj$ci_lower, 0)
  expect_lte(adj$ci_upper, 1)
})

test_that("bootstrap_n gives a warning and the delta-method result", {
  targets <- list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0))
  design <- make_stratified_design(targets, c(8, 16), delays = rep(1:4, 2))
  delay <- surv_estimate_delay(design, distribution = "poisson")
  expect_no_warning(
    adj <- surv_adjusted_prevalence(design, delay, "target", bootstrap_n = 0L)
  )
  expect_warning(
    adj_boot <- surv_adjusted_prevalence(design, delay, "target",
                                         bootstrap_n = 200L),
    "no bootstrap is implemented"
  )
  expect_equal(adj_boot$estimates, adj$estimates)
  # Before, the warning said only that the argument is not used.
  w <- tryCatch(
    surv_adjusted_prevalence(design, delay, "target", bootstrap_n = 200L),
    warning = function(w) w
  )
  expect_s3_class(w, "deprecatedWarning")
  msg <- gsub("\\s+", " ", conditionMessage(w))
  expect_match(msg, "`bootstrap_n` is deprecated and ignored", fixed = TRUE)
  expect_match(msg, "does not include the uncertainty of the fitted delay",
               fixed = TRUE)
})

test_that("adjusted prevalence uses the delay of each stratum", {
  # Stratum A: weight 2, 1 target among 4 sequences. Stratum B: weight 4,
  # 3 targets among 4 sequences. All sequences are collected on one day and
  # the last report is 4 days later.
  targets <- list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0))
  design <- make_stratified_design(targets, c(8, 16), delays = rep(1:4, 2))

  # The same delay in both strata: the reporting probability cancels, as it
  # does with a fit without strata.
  pooled <- surv_adjusted_prevalence(design, make_poisson_delay_fit(6),
                                     "target")$estimates
  same <- surv_adjusted_prevalence(design,
                                   make_poisson_delay_fit(c(A = 6, B = 6)),
                                   "target")$estimates
  expect_equal(pooled$prevalence, 7 / 12, tolerance = 1e-12)
  expect_equal(same, pooled, tolerance = 1e-12)

  # Poisson delays with mean 2 in A and 6 in B: reporting probabilities
  # ppois(4, 2) = 7 exp(-2) and ppois(4, 6) = 115 exp(-6).
  r_a <- 7 * exp(-2)
  r_b <- 115 * exp(-6)
  fit <- make_poisson_delay_fit(c(A = 2, B = 6))
  result <- surv_adjusted_prevalence(design, fit, "target")
  adj <- result$estimates
  p <- (2 * 1 / r_a + 4 * 3 / r_b) / (2 * 4 / r_a + 4 * 4 / r_b)
  expect_equal(adj$prevalence, p, tolerance = 1e-12)
  expect_gt(adj$prevalence - 7 / 12, 0.05)

  # Design variance as without delays, p0 (1 - p0) / 7.2 with p0 = 7/12;
  # delay variance sum(w^2 y (1 - r) / r^2) / sum(w n / r)^2.
  var_design <- (7 / 12) * (5 / 12) / 7.2
  var_delay <- (2^2 * 1 * (1 - r_a) / r_a^2 + 4^2 * 3 * (1 - r_b) / r_b^2) /
    (2 * 4 / r_a + 4 * 4 / r_b)^2
  expect_equal(adj$se, sqrt(var_design + var_delay), tolerance = 1e-12)
  expect_equal(adj$n_obs_raw, 8)
  expect_equal(adj$n_obs_adjusted, 4 / r_a + 4 / r_b, tolerance = 1e-12)
  expect_equal(adj$mean_report_prob, (r_a + r_b) / 2, tolerance = 1e-12)

  # The count nowcast attached to the result uses the strata as well.
  expect_equal(result$delay_component$estimates$n_estimated,
               1 / r_a + 3 / r_b, tolerance = 1e-12)
})

test_that("mean_report_prob weights the cells by their numbers of records", {
  # Stratum A: 6 sequences, 1 of the target lineage; stratum B: 3
  # sequences, 2 of them. All are collected on one day and the last report
  # is 4 days later. Poisson delays with mean 2 in A and 6 in B give the
  # reporting probabilities 7 exp(-2) and 115 exp(-6).
  targets <- list(A = c(1, 0, 0, 0, 0, 0), B = c(1, 1, 0))
  design <- make_stratified_design(targets, c(12, 12),
                                   delays = c(1, 2, 4, 0, 3, 1, 2, 1, 3))
  r_a <- 7 * exp(-2)
  r_b <- 115 * exp(-6)
  adj <- surv_adjusted_prevalence(design,
                                  make_poisson_delay_fit(c(A = 2, B = 6)),
                                  "target")$estimates
  expect_equal(adj$mean_report_prob, (6 * r_a + 3 * r_b) / 9,
               tolerance = 1e-12)
  expect_gt(abs(adj$mean_report_prob - (r_a + r_b) / 2), 0.1)
  # weights 2 and 4
  expect_equal(adj$prevalence,
               (2 * 1 / r_a + 4 * 2 / r_b) / (2 * 6 / r_a + 4 * 3 / r_b),
               tolerance = 1e-12)
  expect_equal(adj$n_obs_adjusted, 6 / r_a + 3 / r_b, tolerance = 1e-12)
})

test_that("adjusted prevalence uses the records available on the fit's date", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
  rates <- sim$population[c("region", "seq_rate")]
  d <- surv_design(sim$sequences, ~ region, rates, sim$population)
  ref <- max(sim$sequences$report_date) - 30
  fit <- suppressMessages(surv_estimate_delay(d, ref_date = ref))
  expect_message(
    adj <- surv_adjusted_prevalence(d, fit, "BA.2.86"),
    "Setting aside 116 records not collected and reported by 2024-03-23"
  )
  # The same as with the data cut by hand.
  cut <- sim$sequences[sim$sequences$report_date <= ref, ]
  d_cut <- surv_design(cut, ~ region, rates, sim$population)
  expect_no_message(by_hand <- surv_adjusted_prevalence(d_cut, fit, "BA.2.86"))
  expect_equal(adj$estimates, by_hand$estimates)
  expect_equal(adj$design_component$estimates,
               by_hand$design_component$estimates)
  expect_equal(adj$delay_component$estimates,
               by_hand$delay_component$estimates)
  expect_equal(sum(adj$estimates$n_obs_raw), nrow(cut))

  # Reporting probabilities at the days from the median collection date of
  # each week and region to the fit's reference date.
  dat <- as.data.frame(d_cut$data)
  w <- 1 / rates$seq_rate[match(dat$region, rates$region)]
  y <- as.numeric(dat$lineage == "BA.2.86")
  cell <- paste(dat$epiweek, dat$region)
  med <- tapply(as.numeric(dat$collection_date), cell, stats::median)[cell]
  days <- pmax(as.integer(as.numeric(ref) - med), 0L)
  r <- pmax(surv_reporting_probability(fit, days), 0.01)
  prevalence <- tapply(w * y / r, dat$epiweek, sum) /
    tapply(w / r, dat$epiweek, sum)
  expect_equal(adj$estimates$prevalence,
               as.numeric(prevalence[adj$estimates$time]), tolerance = 1e-12)
  nowcast_days <- as.integer(
    ref - adj$delay_component$estimates$median_collection
  )
  expect_equal(adj$delay_component$estimates$days_ago, nowcast_days)
})

test_that("a fit dated after the last report is used as the reference date", {
  # All sequences are collected on 2024-01-01 and reported one to four days
  # later. The fit is dated 2024-01-15, ten days after the last report and
  # on a day without reports, so the reporting probability is that of a
  # delay of 14 days, not of 4.
  targets <- list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0))
  design <- make_stratified_design(targets, c(8, 16), delays = rep(1:4, 2))
  fit <- make_poisson_delay_fit(6)
  fit$diagnostics$ref_date <- as.Date("2024-01-15")
  adj <- surv_adjusted_prevalence(design, fit, "target")
  r14 <- stats::ppois(14, 6)
  expect_gt(abs(r14 - stats::ppois(4, 6)), 0.5)
  expect_equal(adj$estimates$mean_report_prob, r14, tolerance = 1e-12)
  expect_equal(adj$estimates$n_obs_adjusted, 8 / r14, tolerance = 1e-12)
  # the delay component is taken at the same date, not at the last report
  expect_identical(adj$delay_component$estimates$days_ago, 14L)
  expect_equal(adj$delay_component$estimates$report_prob, r14,
               tolerance = 1e-12)
})

test_that("a record collected after the fit's date is set aside", {
  # The third record of region A is collected on 2024-01-20 and reported on
  # 2024-01-10, a negative delay. Its report date is on or before the fit's
  # date of 2024-01-15 but its collection date is not, so it was not
  # available on that date and is left out.
  sequences <- data.frame(
    region = c("A", "A", "A", "B", "B", "B"),
    lineage = c("target", "other", "target", "target", "other", "other"),
    collection_date = as.Date(c("2024-01-01", "2024-01-01", "2024-01-20",
                                "2024-01-01", "2024-01-01", "2024-01-01")),
    report_date = as.Date(c("2024-01-03", "2024-01-04", "2024-01-10",
                            "2024-01-03", "2024-01-04", "2024-01-05"))
  )
  population <- data.frame(region = c("A", "B"), n_positive = c(30, 30),
                           n_sequenced = c(3, 3))
  design <- surv_design(sequences, ~ region, ~ n_sequenced / n_positive,
                        population, date_reported = "report_date")
  fit <- make_poisson_delay_fit(6)
  fit$diagnostics$ref_date <- as.Date("2024-01-15")
  expect_message(
    adj <- surv_adjusted_prevalence(design, fit, "target"),
    "Setting aside 1 record not collected and reported by 2024-01-15"
  )
  expect_identical(nrow(adj$estimates), 1L)
  expect_equal(sum(adj$estimates$n_obs_raw), 5)
  # one target of two records in region A and one of three in region B, with
  # the same weight and the same reporting probability in both
  expect_equal(adj$estimates$prevalence, 0.4, tolerance = 1e-12)
})

test_that("the as-of cut updates the counts of sequences per stratum", {
  # Region C has a population size of zero and all of its records are
  # reported after the fit's date, so it has no sequences once the data are
  # cut. A post-stratified design component, which stops for a stratum of
  # size zero that has sequences, then runs as it does on data cut by hand.
  sequences <- tibble::tibble(
    region = c(rep("A", 6), rep("B", 6), rep("C", 3)),
    lineage = c(rep(c("X", "Y"), 3), rep(c("X", "Y"), 3), "X", "Y", "Y"),
    collection_date = as.Date("2024-01-01") + c(0:5, 0:5, 0:2),
    report_date = as.Date("2024-01-01") + c(2:7, 2:7, 40:42)
  )
  population <- tibble::tibble(
    region = c("A", "B", "C"), n_positive = c(60, 60, 30),
    pop_total = c(600, 400, 0), seq_rate = 0.1
  )
  d <- surv_design(sequences, ~ region, population[c("region", "seq_rate")],
                   population)
  expect_identical(d$strata_info$n_sequenced_obs, c(6L, 6L, 3L))
  ref <- as.Date("2024-01-20")
  cut_design <- suppressMessages(.design_at_reporting_cutoff(d, ref))
  expect_identical(cut_design$strata_info$n_sequenced_obs, c(6L, 6L, 0L))
  expect_identical(cut_design$n_obs, 12L)
  expect_identical(names(cut_design$strata_info), names(d$strata_info))

  fit <- make_poisson_delay_fit(3)
  fit$diagnostics$ref_date <- ref
  adj <- suppressMessages(
    surv_adjusted_prevalence(d, fit, "X", prevalence_method = "poststratified")
  )
  kept <- sequences[sequences$report_date <= ref, ]
  d_cut <- surv_design(kept, ~ region, population[c("region", "seq_rate")],
                       population)
  by_hand <- surv_adjusted_prevalence(d_cut, fit, "X",
                                      prevalence_method = "poststratified")
  expect_equal(adj$estimates, by_hand$estimates)
  expect_equal(adj$design_component$estimates,
               by_hand$design_component$estimates)
})

test_that("adjusted prevalence needs report dates", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
  rates <- sim$population[c("region", "seq_rate")]
  fit <- make_poisson_delay_fit(8)
  sequences <- sim$sequences
  sequences$report_date <- as.Date(NA)
  d <- surv_design(sequences, ~ region, rates, sim$population)
  expect_error(surv_adjusted_prevalence(d, fit, "BA.2.86"),
               "No record in the design data has a report date")
  no_column <- surv_design(sim$sequences, ~ region, rates, sim$population,
                           date_reported = NULL)
  expect_error(surv_adjusted_prevalence(no_column, fit, "BA.2.86"),
               "no report date column")
  # a fit dated before every record
  early <- fit
  early$diagnostics$ref_date <- as.Date("2020-01-01")
  expect_error(
    suppressMessages(
      surv_adjusted_prevalence(surv_design(sim$sequences, ~ region, rates,
                                           sim$population),
                               early, "BA.2.86")
    ),
    "No record was collected and reported by 2020-01-01"
  )
})

test_that("the method label names the delay method that was used", {
  targets <- list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0))
  design <- make_stratified_design(targets, c(8, 16), delays = rep(1:4, 2))
  fit <- make_poisson_delay_fit(6)
  direct <- surv_adjusted_prevalence(design, fit, "target")
  expect_identical(direct$method, "design:hajek+delay:direct")
  expect_warning(
    em <- surv_adjusted_prevalence(design, fit, "target",
                                   nowcast_method = "em"),
    "deprecated"
  )
  expect_identical(em$method, "design:hajek+delay:direct")
  expect_equal(em$estimates, direct$estimates)
})

test_that("delay strata that are not design strata are used within cells", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 77)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  pooled <- surv_estimate_delay(d)
  adj_pooled <- surv_adjusted_prevalence(d, pooled, "BA.2.86")$estimates

  # Equal delays in every sample source: the pooled result.
  same <- repeat_delay_fit(pooled, d, "source_type")
  expect_equal(surv_adjusted_prevalence(d, same, "BA.2.86")$estimates,
               adj_pooled, tolerance = 1e-10)

  # A much slower source changes the estimate of incomplete periods.
  slow <- same
  slow$parameters$mu[slow$parameters$stratum == "wastewater"] <- 25
  adj_slow <- surv_adjusted_prevalence(d, slow, "BA.2.86")$estimates
  expect_gt(max(abs(adj_slow$prevalence - adj_pooled$prevalence)), 1e-3)
  expect_true(all(adj_slow$n_obs_adjusted >= adj_pooled$n_obs_adjusted))
})

test_that("adjusted prevalence weights by weight over reporting probability", {
  skip_if_not_installed("survey")
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 77)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  fit <- surv_estimate_delay(d, strata = ~ region)
  adj <- surv_adjusted_prevalence(d, fit, "BA.2.86")$estimates

  # Per record: design weight over the reporting probability of its region
  # at the days from the median collection date of its week and region to
  # the last report date.
  dat <- as.data.frame(d$data)
  dat$w <- 1 / d$strata_info$seq_rate[match(dat$region, d$strata_info$region)]
  dat$y <- as.numeric(dat$lineage == "BA.2.86")
  ref <- max(dat$report_date)
  cell <- paste(dat$epiweek, dat$region)
  med <- tapply(as.numeric(dat$collection_date), cell, stats::median)[cell]
  days <- pmax(as.integer(as.numeric(ref) - med), 0L)
  r <- pmax(surv_reporting_probability(fit, days, dat$region), 0.01)
  dat$w_delay <- dat$w / r

  des <- survey::svydesign(ids = ~1, weights = ~w_delay, data = dat)
  by_week <- survey::svyby(~y, ~epiweek, des, survey::svymean)
  expect_equal(adj$time, as.character(by_week$epiweek))
  expect_equal(adj$prevalence, by_week$y, tolerance = 1e-10)
})
