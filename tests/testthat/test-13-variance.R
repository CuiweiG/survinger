# Standard errors of the design-weighted estimators, checked against the
# stratified design-based variance and against the survey package.

variance_case <- function() {
  sim <- surv_simulate(n_regions = 3, n_weeks = 3,
                       sequencing_rates = c(0.2, 0.05, 0.02), seed = 2026)
  design <- surv_design(sim$sequences, ~ region,
                        sim$population[c("region", "seq_rate")], sim$population)
  week_data <- function(t) {
    d <- sim$sequences[sim$sequences$epiweek == t, ]
    rate <- sim$population$seq_rate[match(d$region, sim$population$region)]
    data.frame(region = d$region, y = as.numeric(d$lineage == "BA.2.86"),
               rate = rate, w = 1 / rate)
  }
  times <- unique(sort(sim$sequences$epiweek))
  # survey needs two or more sequences per stratum; a week with no target
  # sequence would make every standard error zero.
  usable <- vapply(times, function(t) {
    d <- week_data(t)
    all(table(d$region) >= 2) && any(d$y == 1)
  }, logical(1))
  list(design = design, time = times[usable][1],
       data = week_data(times[usable][1]))
}

test_that("Horvitz-Thompson se equals the stratified design-based variance", {
  # survinger 0.1.0 and 0.1.1 divided var(w * y) by (n_h - 1) a second time,
  # so the reported se was too small by a factor of about sqrt(n_h - 1).
  case <- variance_case()
  expect_false(is.na(case$time))
  d <- case$data
  ht <- surv_lineage_prevalence(case$design, "BA.2.86",
                                method = "horvitz_thompson")
  se <- ht$estimates$se[ht$estimates$time == case$time]
  # Stratified SRSWOR variance of the estimated total,
  # sum_h N_h^2 (1 - f_h) s_h^2 / n_h, with f_h the sequencing rate and
  # N_h = n_h / f_h; the prevalence divides the total by sum(w).
  v <- sum(vapply(split(d, d$region), function(s) {
    n_h <- nrow(s)
    f_h <- s$rate[1]
    (n_h / f_h)^2 * (1 - f_h) * stats::var(s$y) / n_h
  }, numeric(1)))
  expect_equal(se, sqrt(v) / sum(d$w), tolerance = 1e-10)

  skip_if_not_installed("survey")
  d$N_h <- stats::ave(d$w, d$region, FUN = length) * d$w
  des <- survey::svydesign(ids = ~1, strata = ~region, weights = ~w,
                           fpc = ~N_h, data = d)
  ref <- as.numeric(survey::SE(survey::svytotal(~y, des))) / sum(d$w)
  expect_equal(se, ref, tolerance = 1e-8)
})

test_that("Hajek estimate and se agree with survey::svymean", {
  skip_if_not_installed("survey")
  case <- variance_case()
  d <- case$data
  hj <- surv_lineage_prevalence(case$design, "BA.2.86", method = "hajek")
  row <- hj$estimates$time == case$time
  des <- survey::svydesign(ids = ~1, strata = ~region, weights = ~w, data = d)
  ref <- survey::svymean(~y, des)
  expect_equal(hj$estimates$prevalence[row], as.numeric(stats::coef(ref)),
               tolerance = 1e-10)
  expect_equal(hj$estimates$se[row], as.numeric(survey::SE(ref)),
               tolerance = 1e-8)
})

# ---- Weight scaling ----
# Hand-made design (see make_stratified_design). Stratum A: 4 of 8 positives
# sequenced, weight 2, target indicators 1, 0, 0, 0. Stratum B: 4 of 16
# sequenced, weight 4, indicators 1, 1, 1, 0. The sample variance of the
# indicator is 1/4 in both strata. Stratum sizes 80 and 160 give weights 20
# and 40.

scaling_targets <- list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0))

test_that("Hajek and post-stratified se are the same at both weight scales", {
  for (scale in c(1, 10)) {
    design <- make_stratified_design(scaling_targets,
                                     n_positive = c(8, 16) * scale)
    # Hajek: the residuals w (y - p) / sum(w) hold the weights only as
    # w / sum(w) = 2/24 and 4/24 (20/240 and 40/240), so the variance is
    # 4 * (2/24)^2 * 1/4 + 4 * (4/24)^2 * 1/4 = 5/144.
    hajek <- surv_lineage_prevalence(design, "target")$estimates
    expect_equal(hajek$se, sqrt(5) / 12, tolerance = 1e-12)
    # Post-stratified: shares 1/3 and 2/3, stratum prevalences 1/4 and 3/4,
    # (1/3)^2 * 3/16 / 3 + (2/3)^2 * 3/16 / 3 = 5/144.
    ps <- surv_lineage_prevalence(design, "target",
                                  method = "poststratified")$estimates
    expect_equal(ps$se, sqrt(5) / 12, tolerance = 1e-12)
  }
})

test_that("Horvitz-Thompson se follows the weights", {
  ht <- lapply(c(1, 10), function(scale) {
    design <- make_stratified_design(scaling_targets,
                                     n_positive = c(8, 16) * scale)
    est <- surv_lineage_prevalence(design, "target",
                                   method = "horvitz_thompson")$estimates
    size <- sum(design$weights$weight * design$strata_info$n_sequenced_obs)
    list(size = size, total = est$prevalence * size, se = est$se)
  })
  # The package returns the ratio; the total sum(w * y) is the ratio times
  # sum(w): 2 * 1 + 4 * 3 = 14, then 20 * 1 + 40 * 3 = 140.
  expect_equal(ht[[1]]$size, 24)
  expect_equal(ht[[2]]$size, 240)
  expect_equal(ht[[1]]$total, 14, tolerance = 1e-12)
  expect_equal(ht[[2]]$total, 140, tolerance = 1e-12)
  # Variance of the total, sum_h N_h^2 (1 - f_h) s_h^2 / n_h with
  # f_h = 1 / w_h and s_h^2 / n_h = 1/16.
  # Weights 2 and 4: 8^2 * (1/2) / 16 + 16^2 * (3/4) / 16 = 2 + 12 = 14.
  # Weights 20 and 40: 80^2 * (19/20) / 16 + 160^2 * (39/40) / 16
  #   = 380 + 1560 = 1940.
  # The se of the prevalence divides by sum(w).
  expect_equal(ht[[1]]$se, sqrt(14) / 24, tolerance = 1e-12)
  expect_equal(ht[[2]]$se, sqrt(1940) / 240, tolerance = 1e-12)
  # Larger weights mean smaller sampling fractions, so the se is not the same.
  expect_gt(ht[[2]]$se, ht[[1]]$se)
})
