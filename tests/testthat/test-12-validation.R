# ============================================================
# Validation tests backing README claims
# ============================================================

test_that("Hajek matches survey::svymean on simulated data", {
  skip_if_not_installed("survey")
  withr::local_options(survey.lonely.psu = "certainty")

  sim <- surv_simulate(n_regions = 5, n_weeks = 12, seed = 100)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")],
                   sim$population)

  # The survey design built from the records, independently of
  # as_svydesign(): weight 1 / sequencing rate of the region.
  dat <- as.data.frame(d$data)
  rate <- sim$population$seq_rate[match(dat$region, sim$population$region)]
  dat$w <- 1 / rate
  dat$y <- as.numeric(dat$lineage == "BA.2.86")

  # Before, the mean of the weekly estimates was compared with the pooled
  # survey estimate, with a tolerance of 0.05. Each week is a stratified
  # sample of its own, so the strata are region by week.
  dat$cell <- paste(dat$region, dat$epiweek)
  by_week <- survey::svydesign(ids = ~1, strata = ~cell, weights = ~w,
                               data = dat)
  ref <- survey::svyby(~y, ~epiweek, by_week, survey::svymean)
  prev <- surv_lineage_prevalence(d, "BA.2.86", method = "hajek",
                                  min_obs = 1L)$estimates
  expect_identical(prev$time, as.character(ref$epiweek))
  expect_equal(prev$prevalence, ref$y, tolerance = 1e-8)
  expect_equal(prev$se, ref$se, tolerance = 1e-8)

  # pooled over the weeks: one period, the regions as strata
  pooled_design <- d
  pooled_design$data$pooled <- "all weeks"
  pooled <- surv_lineage_prevalence(pooled_design, "BA.2.86",
                                    time = "pooled")$estimates
  svy <- survey::svydesign(ids = ~1, strata = ~region, weights = ~w,
                           data = dat)
  svy_result <- survey::svymean(~y, svy)
  expect_equal(pooled$prevalence, as.numeric(coef(svy_result)),
               tolerance = 1e-8)
  expect_equal(pooled$se, as.numeric(survey::SE(svy_result)),
               tolerance = 1e-8)
})

test_that("the Wilson interval of the package has near-nominal coverage", {
  # Before, the test computed an interval of its own. It now uses
  # .wilson_ci(), which the estimators use, and the coverage is computed
  # exactly from the binomial distribution instead of by simulation.
  z <- stats::qnorm(0.975)
  wilson <- function(x, n) {
    c(.wilson_ci(x / n, n, z, "lower"), .wilson_ci(x / n, n, z, "upper"))
  }
  # the score interval of prop.test() without continuity correction
  for (n in c(10, 57, 100)) {
    for (x in unique(c(0, 1, n %/% 3, n - 1, n))) {
      ref <- suppressWarnings(stats::prop.test(x, n, correct = FALSE))
      expect_equal(wilson(x, n), as.numeric(ref$conf.int), tolerance = 1e-8)
    }
  }

  coverage <- function(n, p) {
    covered <- vapply(0:n, function(x) {
      ci <- wilson(x, n)
      ci[1] <= p && p <= ci[2]
    }, logical(1))
    sum(stats::dbinom(0:n, n, p) * covered)
  }
  grid <- expand.grid(n = c(50, 100, 200),
                      p = c(0.02, 0.05, 0.1, 0.15, 0.3, 0.5))
  covered <- mapply(coverage, grid$n, grid$p)
  # Brown, Cai and DasGupta (2001): the coverage of the Wilson interval
  # oscillates around the nominal level, with dips for p near 0.
  expect_gt(min(covered), 0.92)
  expect_lt(max(covered), 0.98)
  expect_gt(mean(covered), 0.94)
  expect_lt(mean(covered), 0.96)
})

test_that("Delay MLE recovers true parameters at n = 5000", {
  withr::local_seed(123)
  true_mu <- 10
  true_size <- 3
  n <- 5000

  delays <- rnbinom(n, mu = true_mu, size = true_size)
  # No truncation (all observed)
  trunc_times <- rep(100L, n)

  # Use internal delay fitter
  params <- survinger:::.fit_delay_single(delays, trunc_times,
                                           "negbin", max_delay = 60)

  # Recovery within 5% relative error
  mu_error <- abs(params$mu - true_mu) / true_mu
  size_error <- abs(params$size - true_size) / true_size

  expect_lt(mu_error, 0.05)
  expect_lt(size_error, 0.15)  # size harder to estimate
  expect_true(params$converged)
})
