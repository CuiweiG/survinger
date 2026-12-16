sim_design <- function(seed, n_regions = 3, n_weeks = 12, ...) {
  sim <- surv_simulate(n_regions = n_regions, n_weeks = n_weeks, seed = seed,
                       ...)
  surv_design(sim$sequences, ~ region,
              sim$population[c("region", "seq_rate")], sim$population)
}

test_that("delay estimation recovers known negbin parameters", {
  # 3553 records with negative binomial delays, mean 10 and size 3. The
  # reference date is the last report date, so hardly any delay is hidden
  # and the estimate of the mean is close to the sample mean, whose
  # standard error is sqrt((10 + 100 / 3) / n) = 0.11. The standard error
  # of size from the observed information is 0.09, and over 60 simulated
  # data sets of this kind its estimates had a standard deviation of 0.10.
  # Both bounds are about four standard errors.
  d <- sim_design(99, n_weeks = 20, delay_params = list(mu = 10, size = 3))
  fit <- surv_estimate_delay(d, distribution = "negbin")
  expect_s3_class(fit, "surv_delay_fit")
  expect_gt(nrow(d$data), 3000)
  se_mu <- sqrt((10 + 100 / 3) / nrow(d$data))
  expect_lt(abs(fit$parameters$mu - 10), 4 * se_mu)
  expect_lt(abs(fit$parameters$size - 3), 0.4)
  expect_true(fit$parameters$converged)
})

test_that("the truncated likelihood recovers the delays as of a date", {
  # 8000 records collected over 28 days, negative binomial delays with mean
  # 10 and size 3. As of day 27, 5142 of them are reported, and their mean
  # delay is 7.7. Over 150 simulated data sets of this kind the estimates
  # had standard deviations of 0.16 (mean) and 0.10 (size); the bounds are
  # about four standard deviations. A fit without the truncation term
  # would return a mean near 7.7.
  withr::local_seed(77)
  n <- 8000
  collection <- sample(0:27, n, replace = TRUE)
  delay <- stats::rnbinom(n, mu = 10, size = 3)
  d <- make_delay_design(collection, delay)
  suppressMessages(
    fit <- surv_estimate_delay(d, distribution = "negbin",
                               ref_date = as.Date("2024-01-01") + 27)
  )
  expect_equal(fit$data_summary$n, sum(collection + delay <= 27))
  expect_lt(fit$data_summary$mean_delay, 8.5)
  expect_lt(abs(fit$parameters$mu - 10), 0.6)
  expect_lt(abs(fit$parameters$size - 3), 0.4)
  expect_true(fit$parameters$converged)
})

test_that("the parametric fits are truncated at max_delay as well", {
  # 4000 records collected on days 0 to 59, reference date day 59, and
  # max_delay 10: a record is used only if its delay is at most 10 and at
  # most its truncation time. Over 200 simulated data sets of each kind the
  # estimates had means of 8.01 (Poisson lambda), 8.07 and 3.00 (negative
  # binomial mu and size) and 2.001 and 0.500 (log-normal meanlog and
  # sdlog), with standard deviations of 0.076, 0.42, 0.23, 0.020 and 0.013;
  # the bounds are about four standard deviations. With the truncation at
  # the truncation time alone the means were 7.07, 5.39, 9.40, 1.819 and
  # 0.378.
  ref <- as.Date("2024-01-01") + 59
  draw <- function(dist) {
    withr::with_seed(2027, {
      collection <- sample(0:59, 4000, replace = TRUE)
      delay <- switch(dist,
        poisson = stats::rpois(4000, 8),
        negbin = stats::rnbinom(4000, mu = 8, size = 3),
        lognormal = floor(stats::rlnorm(4000, meanlog = 2, sdlog = 0.5))
      )
    })
    d <- make_delay_design(collection, delay)
    suppressMessages(
      surv_estimate_delay(d, distribution = dist, max_delay = 10L,
                          ref_date = ref)
    )$parameters
  }
  p <- draw("poisson")
  expect_lt(abs(p$lambda - 8), 0.3)
  p <- draw("negbin")
  expect_lt(abs(p$mu - 8), 1.7)
  expect_lt(abs(p$size - 3), 0.95)
  p <- draw("lognormal")
  expect_lt(abs(p$meanlog - 2), 0.08)
  expect_lt(abs(p$sdlog - 0.5), 0.05)
})

test_that("the default ref_date is the last report among the delays used", {
  # Delays 1, 2 and 3 are used; the record with a delay of 70, reported on
  # day 70, is above max_delay and does not set the reference date.
  d <- make_delay_design(collection_day = c(0, 0, 0, 0), delay = c(1, 2, 3, 70))
  fit <- surv_estimate_delay(d, distribution = "poisson")
  expect_equal(fit$diagnostics$ref_date, as.Date("2024-01-01") + 3)
  expect_equal(fit$data_summary$n, 3)
})

test_that("reporting probability is monotonically increasing", {
  d <- sim_design(50, n_regions = 2, n_weeks = 10)
  fit <- surv_estimate_delay(d)
  probs <- surv_reporting_probability(fit, delta = 0:60)
  expect_true(all(diff(probs) >= -1e-10))
})

test_that("reporting probability approaches 1", {
  d <- sim_design(51, n_regions = 2, n_weeks = 10)
  fit <- surv_estimate_delay(d)
  expect_true(surv_reporting_probability(fit, delta = 120L) > 0.99)
})

test_that("nowcast inflates recent counts", {
  d <- sim_design(60)
  fit <- surv_estimate_delay(d)
  nc <- surv_nowcast_lineage(d, fit, "BA.2.86")
  expect_s3_class(nc, "surv_nowcast")
  recent <- nc$estimates[nc$estimates$is_nowcast, ]
  if (nrow(recent) > 0) {
    expect_true(all(recent$n_estimated >= recent$n_observed - 0.1))
  }
})

test_that("print.surv_delay_fit works", {
  d <- sim_design(62, n_regions = 2, n_weeks = 8)
  fit <- surv_estimate_delay(d)
  expect_no_error(print(fit))
})

test_that("poisson delay distribution works", {
  d <- sim_design(70, n_weeks = 15)
  fit <- surv_estimate_delay(d, distribution = "poisson")
  expect_s3_class(fit, "surv_delay_fit")
  expect_equal(fit$distribution, "poisson")
  probs <- surv_reporting_probability(fit, delta = 0:30)
  expect_true(all(diff(probs) >= -1e-10))
})

test_that("lognormal delay distribution works", {
  d <- sim_design(71, n_weeks = 15)
  fit <- surv_estimate_delay(d, distribution = "lognormal")
  expect_s3_class(fit, "surv_delay_fit")
  probs <- surv_reporting_probability(fit, delta = 0:30)
  expect_true(all(diff(probs) >= -1e-10))
})

# ---- Nonparametric estimator ----

test_that("a nonparametric fit has one row per stratum", {
  d <- sim_design(1)
  fit <- surv_estimate_delay(d, distribution = "nonparametric")
  p <- fit$parameters
  expect_equal(nrow(p), 1)
  expect_equal(p$stratum, "all")
  expect_identical(names(p), c("stratum", "distribution", "pmf", "cdf",
                               "converged", "max_observable"))
  expect_type(p$pmf, "list")
  expect_type(p$cdf, "list")
  expect_length(p$pmf[[1]], 61)
  expect_length(p$cdf[[1]], 61)
  expect_equal(sum(p$pmf[[1]]), 1)
  expect_equal(p$cdf[[1]], cumsum(p$pmf[[1]]))
  expect_equal(p$max_observable, 60)

  by_region <- surv_estimate_delay(d, distribution = "nonparametric",
                                   strata = ~ region)
  expect_equal(by_region$parameters$stratum,
               c("Region_A", "Region_B", "Region_C"))
  expect_equal(lengths(by_region$parameters$cdf), rep(61L, 3))
  expect_false(isTRUE(all.equal(by_region$parameters$cdf[[1]],
                                by_region$parameters$cdf[[2]])))
})

test_that("nonparametric reporting probability is the fitted cdf", {
  d <- sim_design(1)
  fit <- surv_estimate_delay(d, distribution = "nonparametric")
  delta <- c(0, 3, 7, 14, 30, 60)
  p <- surv_reporting_probability(fit, delta)
  expect_equal(p, fit$parameters$cdf[[1]][delta + 1])
  expect_true(all(p >= 0 & p <= 1))
  expect_true(all(diff(p[1:5]) > 0.01))
  expect_true(all(diff(surv_reporting_probability(fit, 0:60)) >= 0))
  expect_equal(surv_reporting_probability(fit, c(60, 61, 200)), rep(1, 3))

  # The reference date is the last report date, so few of the 895 delays
  # are hidden and the estimate stays near their empirical distribution:
  # 0.008, 0.135, 0.417, 0.778, 0.990 and 1 at these values of delta.
  delays <- as.integer(d$data$report_date - d$data$collection_date)
  empirical <- vapply(delta, function(x) mean(delays <= x), numeric(1))
  expect_lt(max(abs(p - empirical)), 0.02)
})

test_that("without truncation the nonparametric estimate is the ecdf", {
  # All records are collected on one day, so every truncation time equals
  # the largest delay and no delay is hidden.
  delays <- c(0, 2, 2, 3, 5, 5, 5, 9)
  fit <- surv_estimate_delay(make_delay_design(0, delays),
                             distribution = "nonparametric")
  expect_equal(surv_reporting_probability(fit, 0:9),
               stats::ecdf(delays)(0:9), tolerance = 1e-12)
  expect_equal(fit$parameters$max_observable, 9)
  expect_equal(surv_reporting_probability(fit, 10:12), rep(1, 3))

  # A reference date 100 days after the last report: every truncation time
  # is above max_delay.
  d <- sim_design(1)
  delays <- as.integer(d$data$report_date - d$data$collection_date)
  expect_lte(max(delays), 60)
  fit <- surv_estimate_delay(d, distribution = "nonparametric",
                             ref_date = max(d$data$report_date) + 100)
  expect_equal(surv_reporting_probability(fit, 0:60),
               stats::ecdf(delays)(0:60), tolerance = 1e-12)
})

test_that("the nonparametric estimate multiplies the reverse-time steps", {
  # (delay, truncation time): (0, 1), (1, 1), (1, 3), (2, 3), (0, 3), (3, 3).
  # g(3): of the 4 records with truncation time >= 3, all have delay <= 3
  #       and 1 has delay 3: 1/4.
  # g(2): 3 records with truncation time >= 2 and delay <= 2, 1 with
  #       delay 2: 1/3.
  # g(1): 4 records with truncation time >= 1 and delay <= 1, 2 with
  #       delay 1: 1/2.
  # F(3) = 1, F(2) = 3/4, F(1) = 3/4 * 2/3 = 1/2, F(0) = 1/2 * 1/2 = 1/4.
  # The empirical distribution of the six delays is 2/6, 4/6, 5/6, 1.
  delays <- c(0, 1, 1, 2, 0, 3)
  trunc_times <- c(1, 1, 3, 3, 3, 3)
  fit <- .fit_delay_nonparametric(delays, trunc_times, max_delay = 5L)
  expect_equal(fit$cdf[[1]], c(1 / 4, 1 / 2, 3 / 4, 1, 1, 1))
  expect_equal(fit$pmf[[1]], c(1 / 4, 1 / 4, 1 / 4, 1 / 4, 0, 0))
  expect_equal(fit$max_observable, 3L)

  # The same records through the exported function. The last report is on
  # day 3, the default reference date.
  d <- make_delay_design(3 - trunc_times, delays)
  fit <- surv_estimate_delay(d, distribution = "nonparametric", max_delay = 5L)
  expect_equal(surv_reporting_probability(fit, 0:5),
               c(1 / 4, 1 / 2, 3 / 4, 1, 1, 1))
})

test_that("the nonparametric estimate maximizes the truncated likelihood", {
  withr::local_seed(5)
  collection <- sample(0:9, 300, replace = TRUE)
  delay <- sample(0:5, 300, replace = TRUE,
                  prob = c(0.10, 0.20, 0.25, 0.20, 0.15, 0.10))
  seen <- collection + delay <= 9
  delays <- delay[seen]
  trunc_times <- 9 - collection[seen]
  fit <- .fit_delay_nonparametric(delays, trunc_times, max_delay = 5L)

  # Log-likelihood of right-truncated delays: sum of log f(D) - log F(T),
  # with T cut at max_delay; maximized numerically over the probabilities.
  loglik <- function(pmf) {
    sum(log(pmf[delays + 1])) -
      sum(log(cumsum(pmf)[pmin(trunc_times, 5) + 1]))
  }
  softmax <- function(theta) exp(c(0, theta)) / sum(exp(c(0, theta)))
  best <- stats::optim(rep(0, 5), function(theta) -loglik(softmax(theta)),
                       method = "BFGS",
                       control = list(reltol = 1e-14, maxit = 1000))
  expect_lt(max(abs(fit$pmf[[1]] - softmax(best$par))), 1e-5)
  expect_gte(loglik(fit$pmf[[1]]), -best$value - 1e-8)
  expect_gt(loglik(fit$pmf[[1]]),
            loglik(diff(c(0, ipw_delay_cdf(delays, trunc_times, 5L)))) + 1)
})

test_that("the nonparametric estimate recovers a truncated distribution", {
  # 6000 records collected over 30 days, negative binomial delays with mean
  # 8 and size 3; the 4442 reported by day 29 are in the data. The largest
  # observable delay is 29, and the target is the distribution of the
  # delay given that it is at most 29. Over 300 simulated data sets of
  # this kind the largest error of the estimate over delays 0 to 29 was
  # between 0.004 and 0.034 (0.026 or less in 99 percent of them), and
  # that of the weighting iteration of versions up to 0.1.1 between 0.12
  # and 0.16. The bounds, 0.04 and 0.10, lie between the two ranges.
  withr::local_seed(20240101)
  n <- 6000
  collection <- sample(0:29, n, replace = TRUE)
  delay <- stats::rnbinom(n, mu = 8, size = 3)
  d <- make_delay_design(collection, delay)
  suppressMessages(
    fit <- surv_estimate_delay(d, distribution = "nonparametric",
                               ref_date = as.Date("2024-01-01") + 29)
  )
  expect_equal(fit$parameters$max_observable, 29)
  truth <- stats::pnbinom(0:29, mu = 8, size = 3) /
    stats::pnbinom(29, mu = 8, size = 3)
  estimate <- surv_reporting_probability(fit, 0:29)
  expect_lt(max(abs(estimate - truth)), 0.04)

  seen <- collection + delay <= 29
  weighted <- ipw_delay_cdf(delay[seen], 29L - collection[seen], 60L)[1:30]
  expect_gt(max(abs(weighted - truth)), 0.10)
})

test_that("delays that no truncation time links give a warning", {
  # A record collected 2 days before the reference date with delay 1 and a
  # record collected 10 days before it with delay 8. No record that could
  # have shown a delay of 8 has a shorter one, so the share of delay 1 is
  # not identified and the estimate puts all probability on 8. No record
  # has delay <= d <= truncation time for d = 0 and d = 3 to 7.
  expect_warning(
    fit <- .fit_delay_nonparametric(c(1, 8), c(2, 10), max_delay = 60L),
    "not identified"
  )
  expect_equal(fit$cdf[[1]][1:11], c(rep(0, 8), 1, 1, 1))
  expect_equal(fit$max_observable, 10L)

  # Delays below the smallest observed delay have empty risk sets too; the
  # estimate gives them probability 0 without a warning.
  expect_no_warning(
    fit <- .fit_delay_nonparametric(c(5, 5, 7), c(10, 10, 10), 60L)
  )
  expect_equal(fit$cdf[[1]][1:8], c(0, 0, 0, 0, 0, 2 / 3, 2 / 3, 1))
})

test_that("print, summary, tidy and plot work for a nonparametric fit", {
  d <- sim_design(1)
  fit <- surv_estimate_delay(d, distribution = "nonparametric")
  utils::capture.output(lines <- cli::cli_fmt(print(fit)))
  expect_match(paste(lines, collapse = " "), "at most 60 days")
  expect_no_error(summary(fit))
  expect_equal(nrow(tidy(fit)), 1)
  expect_equal(plot(fit)$data$probability, fit$parameters$pmf[[1]])

  by_region <- surv_estimate_delay(d, distribution = "nonparametric",
                                   strata = ~ region)
  expect_no_error(utils::capture.output(cli::cli_fmt(print(by_region))))
})

test_that("print() calls the mean delay the mean observed delay", {
  d <- sim_design(1)
  fit <- surv_estimate_delay(d)
  utils::capture.output(lines <- cli::cli_fmt(print(fit)))
  shown <- paste(lines, collapse = " ")
  # Before, "Mean delay:", which read as the mean of the fitted
  # distribution.
  expected <- paste0("Mean observed delay: ",
                     round(fit$data_summary$mean_delay, 1),
                     " days (not corrected for truncation)")
  expect_match(shown, expected, fixed = TRUE)
  expect_identical(glance(fit)$mean_delay, fit$data_summary$mean_delay)
})

test_that("the delay plot shows every stratum up to max_delay", {
  d <- sim_design(1)
  # Before, only the first stratum was drawn, for delays 0 to 60.
  fit <- surv_estimate_delay(d, strata = ~ region, max_delay = 30L)
  p <- plot(fit)
  expect_identical(sort(unique(p$data$stratum)), sort(fit$parameters$stratum))
  expect_identical(nrow(p$data), nrow(fit$parameters) * 31L)
  expect_identical(range(p$data$delay), c(0L, 30L))
  for (s in fit$parameters$stratum) {
    params <- fit$parameters[fit$parameters$stratum == s, ]
    expect_equal(p$data$probability[p$data$stratum == s],
                 stats::dnbinom(0:30, mu = params$mu, size = params$size))
  }
  expect_s3_class(p$facet, "FacetWrap")

  np <- surv_estimate_delay(d, distribution = "nonparametric",
                            strata = ~ region, max_delay = 40L)
  p <- plot(np)
  for (i in seq_len(nrow(np$parameters))) {
    in_s <- p$data$stratum == np$parameters$stratum[i]
    expect_equal(p$data$probability[in_s], np$parameters$pmf[[i]])
  }
  # without strata: one panel, delays 0 to max_delay
  pooled <- surv_estimate_delay(d, max_delay = 90L)
  p <- plot(pooled)
  expect_identical(range(p$data$delay), c(0L, 90L))
  expect_identical(unique(p$data$stratum), "all")
  expect_s3_class(p$facet, "FacetNull")
})

# ---- As-of analysis ----

test_that("a delay fit as of ref_date uses the records reported by then", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
  rates <- sim$population[c("region", "seq_rate")]
  d <- surv_design(sim$sequences, ~ region, rates, sim$population)
  ref <- max(sim$sequences$report_date) - 30
  late <- sim$sequences$report_date > ref
  expect_equal(sum(late), 116)
  # Five of the late records were collected after ref_date as well.
  expect_equal(sum(sim$sequences$collection_date > ref), 5)
  d_cut <- surv_design(sim$sequences[!late, ], ~ region, rates,
                       sim$population)

  for (dist in c("negbin", "poisson", "lognormal", "nonparametric")) {
    expect_message(
      as_of <- surv_estimate_delay(d, distribution = dist, ref_date = ref),
      "116 records not reported by 2024-03-23"
    )
    expect_no_message(
      by_hand <- surv_estimate_delay(d_cut, distribution = dist,
                                     ref_date = ref)
    )
    expect_equal(as_of$parameters, by_hand$parameters)
    expect_equal(as_of$data_summary, by_hand$data_summary)
    expect_equal(as_of$data_summary$n, sum(!late))
    expect_equal(as_of$diagnostics$n_set_aside, 116)
    expect_equal(by_hand$diagnostics$n_set_aside, 0)
  }

  full <- surv_estimate_delay(d)
  as_of <- suppressMessages(surv_estimate_delay(d, ref_date = ref))
  expect_false(isTRUE(all.equal(as_of$parameters$mu, full$parameters$mu,
                                tolerance = 1e-3)))
  expect_error(surv_estimate_delay(d, ref_date = c(ref, ref)), "single date")
  expect_error(surv_estimate_delay(d, ref_date = "not a date"), "single date")
  expect_error(
    suppressMessages(surv_estimate_delay(d, ref_date = "2020-01-01")),
    "No valid delay"
  )
})

test_that("the default reference date sets no record aside", {
  d <- sim_design(1)
  expect_no_message(fit <- surv_estimate_delay(d))
  expect_no_message(
    explicit <- surv_estimate_delay(d, ref_date = max(d$data$report_date))
  )
  expect_equal(explicit$parameters, fit$parameters)
  expect_equal(fit$diagnostics$ref_date, max(d$data$report_date))
  expect_equal(fit$diagnostics$n_set_aside, 0)

  expect_no_message(nc <- surv_nowcast_lineage(d, fit, "BA.2.86"))
  expect_no_message(
    nc_explicit <- surv_nowcast_lineage(d, fit, "BA.2.86",
                                        ref_date = max(d$data$report_date))
  )
  expect_equal(nc_explicit$estimates, nc$estimates)
})

test_that("records without a report date are left out of the delay fit", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
  rates <- sim$population[c("region", "seq_rate")]
  pending <- c(3, 50, 400)
  sequences <- sim$sequences
  sequences$report_date[pending] <- NA
  d <- surv_design(sequences, ~ region, rates, sim$population)
  d_reported <- surv_design(sim$sequences[-pending, ], ~ region, rates,
                            sim$population)
  fit <- surv_estimate_delay(d)
  expect_equal(fit$data_summary$n, nrow(sim$sequences) - 3)
  expect_equal(fit$parameters, surv_estimate_delay(d_reported)$parameters)
})

test_that("the default nowcast sets aside the records without a report date", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
  rates <- sim$population[c("region", "seq_rate")]
  sequences <- sim$sequences
  sequences$report_date[c(3, 50, 400)] <- NA
  d <- surv_design(sequences, ~ region, rates, sim$population)
  fit <- surv_estimate_delay(d)
  last <- max(sequences$report_date, na.rm = TRUE)
  expect_message(
    nc <- surv_nowcast_lineage(d, fit),
    paste("Setting aside 3 records not reported by", format(last))
  )
  expect_equal(sum(nc$estimates$n_observed), nrow(sequences) - 3)
  explicit <- suppressMessages(surv_nowcast_lineage(d, fit, ref_date = last))
  expect_equal(nc$estimates, explicit$estimates)
})

test_that("a nowcast without any report date is an error", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
  sequences <- sim$sequences
  sequences$report_date <- as.Date(NA)
  d <- surv_design(sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  fit <- make_poisson_delay_fit(8)
  expect_error(surv_nowcast_lineage(d, fit),
               "No record in the design data has a report date")
  expect_error(surv_nowcast_lineage(d, fit, ref_date = "2024-03-01"),
               "No record in the design data has a report date")
})

test_that("a nowcast as of ref_date counts the records reported by then", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
  rates <- sim$population[c("region", "seq_rate")]
  d <- surv_design(sim$sequences, ~ region, rates, sim$population)
  ref <- max(sim$sequences$report_date) - 30
  cut <- sim$sequences[sim$sequences$report_date <= ref, ]
  d_cut <- surv_design(cut, ~ region, rates, sim$population)
  fit <- surv_estimate_delay(d_cut, ref_date = ref)

  expect_message(
    as_of <- surv_nowcast_lineage(d, fit, "BA.2.86", ref_date = ref),
    "116 records not reported by 2024-03-23"
  )
  expect_no_message(
    by_hand <- surv_nowcast_lineage(d_cut, fit, "BA.2.86", ref_date = ref)
  )
  expect_equal(as_of$estimates, by_hand$estimates)
  expect_equal(sum(as_of$estimates$n_observed),
               sum(cut$lineage == "BA.2.86"))
  expect_true(all(as_of$estimates$days_ago >= 0))

  # Without ref_date all records are counted, as of the last report date.
  full <- surv_nowcast_lineage(d, fit, "BA.2.86")
  expect_equal(sum(full$estimates$n_observed),
               sum(sim$sequences$lineage == "BA.2.86"))
  expect_gt(sum(full$estimates$n_observed), sum(as_of$estimates$n_observed))

  expect_warning(
    none <- suppressMessages(
      surv_nowcast_lineage(d, fit, ref_date = "2020-01-01")
    ),
    "empty nowcast"
  )
  expect_equal(nrow(none$estimates), 0)
})

# ---- Stratified delay fits ----

test_that("stratified delay estimation works", {
  d <- sim_design(73, n_weeks = 15)
  fit <- surv_estimate_delay(d, strata = ~ region)
  expect_equal(fit$parameters$stratum, c("Region_A", "Region_B", "Region_C"))
  expect_equal(fit$strata, "region")

  # Each row is the fit to the records of its region.
  in_b <- d$data$region == "Region_B"
  sim <- surv_simulate(n_regions = 3, n_weeks = 15, seed = 73)
  d_b <- surv_design(sim$sequences[in_b, ], ~ region,
                     sim$population[c("region", "seq_rate")], sim$population)
  alone <- surv_estimate_delay(d_b, ref_date = fit$diagnostics$ref_date)
  expect_equal(fit$parameters$mu[2], alone$parameters$mu)
  expect_equal(fit$parameters$size[2], alone$parameters$size)
})

test_that("delay strata are in the order of the levels, not of the data", {
  # The first records are of region B.
  d <- make_delay_design(collection_day = c(0, 1, 2, 0, 1, 2),
                         delay = c(3, 4, 5, 1, 2, 1),
                         region = c("B", "B", "B", "A", "A", "A"))
  fit <- surv_estimate_delay(d, distribution = "poisson", strata = ~ region)
  expect_identical(fit$parameters$stratum, c("A", "B"))
  expect_lt(fit$parameters$lambda[1], fit$parameters$lambda[2])
  # with a factor, the order of its levels
  d$data$region <- factor(d$data$region, levels = c("B", "A"))
  fit <- surv_estimate_delay(d, distribution = "poisson", strata = ~ region)
  expect_identical(fit$parameters$stratum, c("B", "A"))
})

test_that("records with a missing delay stratum are left out with a message", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
  rates <- sim$population[c("region", "seq_rate")]
  sequences <- sim$sequences
  sequences$source_type[5] <- NA
  d <- surv_design(sequences, ~ region, rates, sim$population)
  expect_message(
    fit <- surv_estimate_delay(d, strata = ~ source_type),
    "Leaving out 1 record with a missing value of a delay stratification"
  )
  expect_equal(fit$data_summary$n, nrow(sequences) - 1)
  expect_equal(fit$parameters$stratum, c("clinical", "sentinel", "wastewater"))
  d_without <- surv_design(sequences[-5, ], ~ region, rates, sim$population)
  expect_no_message(
    without <- surv_estimate_delay(d_without, strata = ~ source_type,
                                   ref_date = fit$diagnostics$ref_date)
  )
  expect_equal(fit$parameters, without$parameters)
  expect_equal(fit$data_summary, without$data_summary)

  # The nowcast and the adjusted prevalence need a delay stratum for every
  # record.
  expect_error(surv_nowcast_lineage(d, fit),
               "1 record of the design data has a missing value")
  expect_error(surv_adjusted_prevalence(d, fit, "BA.2.86"),
               "1 record of the design data has a missing value")
  expect_no_error(surv_nowcast_lineage(d_without, fit))
})

test_that("a stratified fit needs a stratum for the reporting probability", {
  d <- sim_design(1)
  fit <- surv_estimate_delay(d, strata = ~ region)
  expect_error(surv_reporting_probability(fit, 7),
               "Region_A.*Region_B.*Region_C")
  expect_error(surv_reporting_probability(fit, 7), "stratum")

  mu <- fit$parameters$mu
  size <- fit$parameters$size
  by_region <- vapply(
    fit$parameters$stratum,
    function(s) surv_reporting_probability(fit, 7, stratum = s), numeric(1)
  )
  expect_equal(unname(by_region), stats::pnbinom(7, mu = mu, size = size))
  expect_gt(diff(range(by_region)), 0.01)

  # One stratum per element of delta.
  expect_equal(
    surv_reporting_probability(fit, c(7, 7, 14),
                               c("Region_C", "Region_A", "Region_C")),
    c(by_region[[3]], by_region[[1]],
      stats::pnbinom(14, mu = mu[3], size = size[3]))
  )
  expect_error(surv_reporting_probability(fit, 7, stratum = "Region_Z"),
               "Region_Z")
  expect_error(
    surv_reporting_probability(fit, c(7, 8, 9), c("Region_A", "Region_B")),
    "length"
  )

  # A fit without strata needs none.
  pooled <- surv_estimate_delay(d)
  expect_equal(
    surv_reporting_probability(pooled, c(7, 14)),
    stats::pnbinom(c(7, 14), mu = pooled$parameters$mu,
                   size = pooled$parameters$size)
  )
  expect_equal(surv_reporting_probability(pooled, 7, stratum = "all"),
               surv_reporting_probability(pooled, 7))
  expect_error(surv_reporting_probability(pooled, 7, stratum = "Region_A"),
               "Region_A")
})

test_that("a stratified nowcast adds the nowcasts of the delay strata", {
  # Region A: 3 sequences, 2 of the target lineage. Region B: 5 sequences,
  # 3 of the target lineage. All are collected on one day and the last
  # report is 4 days later, so days_ago is 4. Poisson delays with mean 2 in
  # A and 6 in B give the reporting probabilities
  # ppois(4, 2) = exp(-2) * (1 + 2 + 2 + 4/3 + 2/3) = 7 exp(-2) and
  # ppois(4, 6) = exp(-6) * (1 + 6 + 18 + 36 + 54) = 115 exp(-6).
  design <- make_stratified_design(
    list(A = c(1, 1, 0), B = c(1, 1, 1, 0, 0)),
    n_positive = c(6, 10), delays = c(1, 2, 4, 0, 3, 4, 2, 1)
  )
  fit <- make_poisson_delay_fit(c(A = 2, B = 6))
  r_a <- 7 * exp(-2)
  r_b <- 115 * exp(-6)
  z <- stats::qnorm(0.975)

  est <- surv_nowcast_lineage(design, fit, "target")$estimates
  n_hat <- 2 / r_a + 3 / r_b
  se <- sqrt(2 * (1 - r_a) / r_a^2 + 3 * (1 - r_b) / r_b^2)
  expect_equal(est$n_observed, 5)
  expect_equal(est$days_ago, 4)
  expect_equal(est$n_estimated, n_hat, tolerance = 1e-12)
  expect_equal(est$se, se, tolerance = 1e-12)
  expect_equal(est$report_prob, 5 / n_hat, tolerance = 1e-12)
  expect_equal(est$ci_lower, max(0, n_hat - z * se), tolerance = 1e-12)
  expect_equal(est$ci_upper, n_hat + z * se, tolerance = 1e-12)

  all_lineages <- surv_nowcast_lineage(design, fit)$estimates
  expect_equal(all_lineages$n_estimated, 3 / r_a + 5 / r_b,
               tolerance = 1e-12)

  # The delay of region A alone, or of region B alone, gives other counts.
  expect_gt(abs(n_hat - 5 / r_a), 1)
  expect_gt(abs(n_hat - 5 / r_b), 1)

  # Without strata: n / r, with the binomial variance n (1 - r) / r^2.
  pooled <- surv_nowcast_lineage(design, make_poisson_delay_fit(6),
                                 "target")$estimates
  expect_equal(pooled$n_estimated, 5 / r_b, tolerance = 1e-12)
  expect_equal(pooled$se, sqrt(5 * (1 - r_b)) / r_b, tolerance = 1e-12)
  expect_equal(pooled$report_prob, r_b, tolerance = 1e-12)
})

test_that("equal delays in every stratum give the pooled nowcast", {
  d <- sim_design(1)
  pooled <- surv_estimate_delay(d)
  same <- repeat_delay_fit(pooled, d, "region")
  expect_equal(surv_nowcast_lineage(d, same, "BA.2.86")$estimates,
               surv_nowcast_lineage(d, pooled, "BA.2.86")$estimates,
               tolerance = 1e-12)
  expect_equal(surv_nowcast_lineage(d, same)$estimates,
               surv_nowcast_lineage(d, pooled)$estimates,
               tolerance = 1e-12)

  # A fit by region is not the same as its first region applied to all.
  # As of the last collection date the recent weeks are incomplete, and
  # the two nowcasts differ by up to 1.8 sequences.
  by_region <- surv_estimate_delay(d, strata = ~ region)
  first_only <- pooled
  first_only$parameters$mu <- by_region$parameters$mu[1]
  first_only$parameters$size <- by_region$parameters$size[1]
  ref <- max(d$data$collection_date)
  suppressMessages({
    stratified <- surv_nowcast_lineage(d, by_region, ref_date = ref)$estimates
    first <- surv_nowcast_lineage(d, first_only, ref_date = ref)$estimates
  })
  expect_gt(max(abs(stratified$n_estimated - first$n_estimated)), 1)
  expect_equal(stratified$n_observed, first$n_observed)
})

test_that("a stratified delay fit must cover the design data", {
  design <- make_stratified_design(
    list(A = c(1, 1, 0), B = c(1, 1, 1, 0, 0), C = c(1, 0)),
    n_positive = c(6, 10, 4), delays = c(1, 2, 4, 0, 3, 4, 2, 1, 2, 3)
  )
  fit <- make_poisson_delay_fit(c(A = 2, B = 6))
  expect_error(surv_nowcast_lineage(design, fit, "target"),
               "No fitted delay.*C")
  expect_error(surv_adjusted_prevalence(design, fit, "target"),
               "No fitted delay.*C")

  by_lab <- make_poisson_delay_fit(c(lab1 = 2, lab2 = 6), strata_var = "lab")
  expect_error(surv_nowcast_lineage(design, by_lab, "target"), "lab")
  expect_error(surv_adjusted_prevalence(design, by_lab, "target"), "lab")
})

test_that("delay strata from two variables are fitted and matched", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
  # No sentinel sequences in Region_A: 8 of the 9 combinations are left.
  sequences <- sim$sequences[!(sim$sequences$region == "Region_A" &
                                 sim$sequences$source_type == "sentinel"), ]
  d <- surv_design(sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  fit <- surv_estimate_delay(d, distribution = "poisson",
                             strata = ~ region + source_type)
  expect_equal(nrow(fit$parameters), 8)
  expect_true("Region_B.sentinel" %in% fit$parameters$stratum)
  expect_false("Region_A.sentinel" %in% fit$parameters$stratum)

  in_cell <- sequences$region == "Region_B" &
    sequences$source_type == "sentinel"
  expect_equal(
    surv_reporting_probability(fit, 7, "Region_B.sentinel"),
    stats::ppois(7, fit$parameters$lambda[
      fit$parameters$stratum == "Region_B.sentinel"
    ])
  )
  # A Poisson fit with hardly any truncation is close to the mean delay.
  expect_equal(
    fit$parameters$lambda[fit$parameters$stratum == "Region_B.sentinel"],
    mean(as.integer(sequences$report_date -
                      sequences$collection_date)[in_cell]),
    tolerance = 0.05
  )

  nc <- surv_nowcast_lineage(d, fit)$estimates
  expect_equal(sum(nc$n_observed), nrow(sequences))
  expect_true(all(nc$n_estimated >= nc$n_observed))
})

# ---- Deprecated method ----

test_that("method = \"em\" is deprecated and returns the direct nowcast", {
  d <- sim_design(61)
  fit <- surv_estimate_delay(d)
  # As of the last collection date the recent weeks are incomplete, so a
  # standard error scaled by another power of the reporting probability
  # would differ from the direct one.
  ref <- max(d$data$collection_date)
  suppressMessages({
    expect_no_warning(
      nc_d <- surv_nowcast_lineage(d, fit, "BA.2.86", ref_date = ref,
                                   method = "direct")
    )
    expect_warning(
      nc_e <- surv_nowcast_lineage(d, fit, "BA.2.86", ref_date = ref,
                                   method = "em"),
      "deprecated"
    )
  })
  expect_identical(nc_e, nc_d)
  expect_equal(nc_e$method, "direct")
  expect_true(any(nc_d$estimates$report_prob < 0.9))
  expect_true(any(nc_d$estimates$se > 0))
})

test_that("surv_nowcast_lineage takes one lineage name or NULL", {
  d <- sim_design(60)
  fit <- make_poisson_delay_fit(8)
  # Before, a missing value gave one row that counted every record, and
  # several names were recycled along the records.
  expect_error(surv_nowcast_lineage(d, fit, NA_character_), "lineage")
  expect_error(surv_nowcast_lineage(d, fit, c("BA.5", "XBB.1.5")),
               "lineage")
  expect_error(surv_nowcast_lineage(d, fit, 5), "lineage")
  expect_s3_class(surv_nowcast_lineage(d, fit, NULL), "surv_nowcast")
})
