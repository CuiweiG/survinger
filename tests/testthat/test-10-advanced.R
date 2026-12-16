test_that("surv_prevalence_by produces per-group estimates", {
  sim <- surv_simulate(n_regions = 4, n_weeks = 8, seed = 1)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  # BA.5 has sequences in every region. Before, the test used BA.2.86,
  # which Region_A does not have, and checked only the structure.
  by_region <- expect_no_warning(surv_prevalence_by(d, "BA.5", by = "region"))
  expect_s3_class(by_region, "tbl_df")
  expect_identical(sort(unique(by_region$group)),
                   paste0("Region_", LETTERS[1:4]))
  expect_true(all(by_region$lineage == "BA.5"))
  expect_true(all(is.finite(by_region$prevalence)))
  expect_true(all(by_region$prevalence >= 0 & by_region$prevalence <= 1))
  expect_true(any(by_region$prevalence > 0))
  # the estimates of a group are those of the design of its sequences
  for (g in unique(by_region$group)) {
    one <- surv_lineage_prevalence(surv_filter(d, region == g), "BA.5",
                                   min_obs = 1L)$estimates
    ours <- by_region[by_region$group == g, ]
    expect_identical(ours$time, one$time)
    expect_equal(ours$prevalence, one$prevalence)
    expect_equal(ours$se, one$se)
    expect_identical(ours$n_obs, one$n_obs)
  }
})

test_that("a lineage that is not in the data gives one warning", {
  sim <- surv_simulate(n_regions = 4, n_weeks = 8, seed = 1)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  # BA.2.86 is in the data but not among the sequences of Region_A. Before,
  # that group gave a warning that the lineage was not found in data.
  in_a <- sim$sequences$region == "Region_A"
  expect_true("BA.2.86" %in% sim$sequences$lineage[!in_a])
  expect_false("BA.2.86" %in% sim$sequences$lineage[in_a])
  by_region <- expect_no_warning(surv_prevalence_by(d, "BA.2.86", "region"))
  expect_true(all(by_region$prevalence[by_region$group == "Region_A"] == 0))

  # Before, the warning came once per group or per estimator.
  n_not_found <- function(expr) {
    n <- 0L
    withCallingHandlers(
      expr,
      warning = function(w) {
        if (grepl("not found in data", conditionMessage(w))) n <<- n + 1L
        invokeRestart("muffleWarning")
      },
      message = function(m) invokeRestart("muffleMessage")
    )
    n
  }
  fit <- surv_estimate_delay(d)
  expect_identical(n_not_found(surv_prevalence_by(d, "XBB.9", "region")), 1L)
  expect_identical(n_not_found(surv_sensitivity(d, "XBB.9")), 1L)
  expect_identical(n_not_found(surv_sensitivity(d, "XBB.9", fit)), 1L)
  expect_identical(n_not_found(surv_adjusted_prevalence(d, fit, "XBB.9")), 1L)
  expect_identical(n_not_found(surv_quality(d, "XBB.9")), 1L)
  expect_identical(n_not_found(surv_report(d, "XBB.9")), 1L)
  expect_identical(n_not_found(surv_lineage_prevalence(d, "XBB.9")), 1L)
  expect_warning(surv_prevalence_by(d, "XBB.9", "region"),
                 class = "survinger_lineage_not_found")
})

test_that("surv_sensitivity returns all methods", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 8, seed = 2)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  sens <- surv_sensitivity(d, "BA.2.86")
  expect_s3_class(sens, "tbl_df")
  expect_true(all(c("naive", "hajek", "poststratified") %in% sens$method))
})

test_that("surv_sensitivity includes adjusted when delay_fit provided", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 3)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  delay <- surv_estimate_delay(d)
  sens <- surv_sensitivity(d, "BA.2.86", delay_fit = delay)
  expect_true("adjusted" %in% sens$method)
})

test_that("surv_power_curve returns correct structure", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 8, seed = 4)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  pc <- surv_power_curve(d)
  expect_s3_class(pc, "surv_power_curve")
  expect_true(nrow(pc$curve) > 0)
  expect_true(nrow(pc$thresholds) == 3)
  expect_true(all(pc$curve$detection >= 0 & pc$curve$detection <= 1))
})

test_that("surv_power_curve plot works", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 8, seed = 5)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  pc <- surv_power_curve(d)
  p <- plot(pc)
  expect_s3_class(p, "ggplot")
})

test_that("surv_power_curve print works", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 8, seed = 6)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  pc <- surv_power_curve(d)
  expect_no_error(print(pc))
})
