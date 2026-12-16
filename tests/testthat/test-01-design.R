test_that("surv_design creates valid object from data frame rates", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 1)
  design <- surv_design(
    data = sim$sequences, strata = ~ region,
    sequencing_rate = sim$population[c("region", "seq_rate")],
    population = sim$population
  )
  expect_s3_class(design, "surv_design")
  expect_equal(design$n_strata, 3)
  expect_true(design$n_obs > 0)
})

test_that("surv_design creates valid object from named vector rates", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 2)
  rates <- setNames(sim$population$seq_rate, sim$population$region)
  design <- surv_design(
    data = sim$sequences, strata = ~ region,
    sequencing_rate = rates, population = sim$population
  )
  expect_s3_class(design, "surv_design")
})

test_that("weights equal inverse of sequencing rate", {
  sim <- surv_simulate(n_regions = 4, n_weeks = 6, seed = 3)
  design <- surv_design(
    data = sim$sequences, strata = ~ region,
    sequencing_rate = sim$population[c("region", "seq_rate")],
    population = sim$population
  )
  expected <- 1 / design$strata_info$seq_rate
  expect_equal(design$weights$weight, expected, tolerance = 1e-10)
})

test_that("epiweek column is added", {
  sim <- surv_simulate(n_regions = 2, n_weeks = 3, seed = 4)
  design <- surv_design(
    data = sim$sequences, strata = ~ region,
    sequencing_rate = sim$population[c("region", "seq_rate")],
    population = sim$population
  )
  expect_true("epiweek" %in% names(design$data))
})

test_that("source_type is stored when provided", {
  sim <- surv_simulate(n_regions = 2, n_weeks = 3, seed = 5)
  design <- surv_design(
    data = sim$sequences, strata = ~ region,
    sequencing_rate = sim$population[c("region", "seq_rate")],
    population = sim$population, source_type = "source_type"
  )
  expect_equal(design$col_source_type, "source_type")
})

test_that("surv_update_rates recalculates weights", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 10)
  design <- surv_design(
    data = sim$sequences, strata = ~ region,
    sequencing_rate = sim$population[c("region", "seq_rate")],
    population = sim$population
  )
  old_wt <- design$weights$weight
  new_r <- sim$population[c("region", "seq_rate")]
  new_r$seq_rate <- new_r$seq_rate * 2
  updated <- surv_update_rates(design, new_r)
  expect_true(all(updated$weights$weight != old_wt))
})

test_that("surv_set_weights overrides", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 11)
  design <- surv_design(
    data = sim$sequences, strata = ~ region,
    sequencing_rate = sim$population[c("region", "seq_rate")],
    population = sim$population
  )
  updated <- surv_set_weights(design, rep(1.0, 3))
  expect_true(all(updated$weights$weight == 1.0))
})

test_that("surv_set_weights rejects invalid weights", {
  design <- make_stratified_design(list(A = c(1, 0), B = c(1, 1)),
                                   n_positive = c(4, 8))
  expect_error(surv_set_weights(design, c(0, 0)), "positive")
  expect_error(surv_set_weights(design, c(-1, 1)), ">= 0")
  expect_error(surv_set_weights(design, c(NA, 1)), "missing")
  expect_error(surv_set_weights(design, c(NaN, 1)), "missing")
  expect_error(surv_set_weights(design, c(Inf, 1)), "finite")
  expect_error(surv_set_weights(design, c(-Inf, 1)))
  expect_error(surv_set_weights(design, 1), "length")
  expect_error(surv_set_weights(design, c("1", "2")), "numeric")

  # A zero weight is allowed as long as another weight is positive.
  updated <- surv_set_weights(design, c(0, 3))
  expect_equal(updated$weights$weight, c(0, 3))
  expect_equal(updated$weights$weight_normalized, c(0, 2))
})

test_that("sequencing rates cannot produce zero, negative or missing weights", {
  design <- make_stratified_design(list(A = c(1, 0), B = c(1, 1)),
                                   n_positive = c(4, 8))
  expect_error(surv_update_rates(design, c(A = NA, B = 0.5)), "NA")
  expect_error(surv_update_rates(design, c(A = NaN, B = 0.5)), "NA")
  # Rates outside (0, 1] are moved to 0.001 or 1 with a warning, so the
  # weights stay between 1 and 1000.
  bad_rates <- list(c(A = 0, B = 0), c(A = -0.5, B = 0.5), c(A = Inf, B = 0.5))
  for (bad in bad_rates) {
    expect_warning(updated <- surv_update_rates(design, bad), "Clamping")
    w <- updated$weights$weight
    expect_true(all(is.finite(w) & w >= 1 & w <= 1000))
    est <- surv_lineage_prevalence(updated, "target", min_obs = 1L)$estimates
    expect_true(is.finite(est$prevalence))
  }
})

test_that("surv_design rejects missing columns", {
  sim <- surv_simulate(n_regions = 2, n_weeks = 2, seed = 20)
  expect_error(
    surv_design(
      data = sim$sequences, strata = ~ nonexistent,
      sequencing_rate = sim$population[c("region", "seq_rate")],
      population = sim$population
    ), "not found"
  )
})

test_that("surv_design rejects non-formula strata", {
  sim <- surv_simulate(n_regions = 2, n_weeks = 2, seed = 21)
  expect_error(surv_design(
    data = sim$sequences, strata = "region",
    sequencing_rate = sim$population[c("region", "seq_rate")],
    population = sim$population
  ))
})

test_that("print and summary do not error", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 30)
  design <- surv_design(
    data = sim$sequences, strata = ~ region,
    sequencing_rate = sim$population[c("region", "seq_rate")],
    population = sim$population, source_type = "source_type"
  )
  expect_no_error(print(design))
  s <- summary(design)
  expect_s3_class(s, "summary.surv_design")
  expect_no_error(print(s))
})

test_that("surv_design with formula sequencing_rate works", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 40)
  pop <- sim$population
  design <- surv_design(
    data = sim$sequences, strata = ~ region,
    sequencing_rate = ~ n_sequenced / n_positive,
    population = pop
  )
  expect_s3_class(design, "surv_design")
  expect_true(all(design$strata_info$seq_rate > 0))
})

test_that("surv_design stops if a stratum of the data has no population row", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 1)
  rates <- sim$population[c("region", "seq_rate")]

  expect_error(
    surv_design(sim$sequences, ~ region, rates, sim$population[1:2, ]),
    "population.*Region_C"
  )
  expect_error(
    surv_design(sim$sequences, ~ region, rates, sim$population[2, ]),
    "Region_A.*Region_C"
  )
  expect_error(
    surv_design(sim$sequences, ~ region, ~ n_sequenced / n_positive,
                sim$population[1:2, ]),
    "Region_C"
  )

  # A stratum without a sequencing rate is named as well.
  expect_error(
    surv_design(sim$sequences, ~ region, rates[1:2, ], sim$population),
    "sequencing_rate.*Region_C"
  )

  # Two stratification variables: the missing combination is named.
  pop2 <- expand.grid(region = sim$population$region,
                      source_type = c("clinical", "wastewater", "sentinel"),
                      stringsAsFactors = FALSE)
  pop2$seq_rate <- 0.1
  expect_no_error(
    surv_design(sim$sequences, ~ region + source_type, pop2, pop2)
  )
  expect_error(
    surv_design(sim$sequences, ~ region + source_type, pop2[-5, ], pop2[-5, ]),
    "Region_B:wastewater"
  )

  # A population stratum without sequences is allowed, as before.
  no_c <- sim$sequences[sim$sequences$region != "Region_C", ]
  design <- surv_design(no_c, ~ region, rates, sim$population)
  expect_equal(design$strata_info$n_sequenced_obs[3], 0)
  expect_false(anyNA(design$weights$weight))
})
