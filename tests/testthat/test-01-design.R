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

test_that("surv_set_weights is deprecated and stores the weights", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 11)
  design <- surv_design(
    data = sim$sequences, strata = ~ region,
    sequencing_rate = sim$population[c("region", "seq_rate")],
    population = sim$population
  )
  expect_warning(updated <- surv_set_weights(design, c(1, 2, 3)),
                 class = "deprecatedWarning")
  expect_equal(updated$weights$weight, c(1, 2, 3))
  # the weights enter no estimate
  expect_identical(surv_lineage_prevalence(updated, "BA.5")$estimates,
                   surv_lineage_prevalence(design, "BA.5")$estimates)
})

test_that("the deprecation warning of surv_set_weights says what to use", {
  design <- make_stratified_design(list(A = c(1, 0), B = c(1, 1)),
                                   n_positive = c(4, 8))
  # Before, there was no warning.
  w <- tryCatch(surv_set_weights(design, c(1, 2)),
                warning = function(w) w)
  expect_s3_class(w, "deprecatedWarning")
  msg <- gsub("\\s+", " ", conditionMessage(w))
  expect_match(msg, "surv_set_weights()` is deprecated", fixed = TRUE)
  expect_match(msg, "will be removed in survinger 0.2.0", fixed = TRUE)
  expect_match(msg, "do not enter any estimate", fixed = TRUE)
  expect_match(msg, "surv_update_rates()", fixed = TRUE)
  # a call with invalid weights gives the warning before the error
  expect_warning(expect_error(surv_set_weights(design, c(0, 0)), "positive"),
                 class = "deprecatedWarning")
})

test_that("surv_set_weights rejects invalid weights", {
  design <- make_stratified_design(list(A = c(1, 0), B = c(1, 1)),
                                   n_positive = c(4, 8))
  set_weights <- function(...) {
    withCallingHandlers(
      surv_set_weights(...),
      deprecatedWarning = function(w) invokeRestart("muffleWarning")
    )
  }
  expect_error(set_weights(design, c(0, 0)), "positive")
  expect_error(set_weights(design, c(-1, 1)), ">= 0")
  expect_error(set_weights(design, c(NA, 1)), "missing")
  expect_error(set_weights(design, c(NaN, 1)), "missing")
  expect_error(set_weights(design, c(Inf, 1)), "finite")
  expect_error(set_weights(design, c(-Inf, 1)))
  expect_error(set_weights(design, 1), "length")
  expect_error(set_weights(design, c("1", "2")), "numeric")

  # A zero weight is allowed as long as another weight is positive.
  updated <- set_weights(design, c(0, 3))
  expect_equal(updated$weights$weight, c(0, 3))
  expect_equal(updated$weights$weight_normalized, c(0, 2))
})

# The message of the error of `expr`, with every run of white space as one
# space, so that a wrapped line does not matter.
error_text <- function(expr) {
  msg <- tryCatch({
    expr
    ""
  }, error = function(e) conditionMessage(e))
  gsub("\\s+", " ", msg)
}

test_that("sequencing rates outside (0, 1] are an error naming the strata", {
  design <- make_stratified_design(list(A = c(1, 0), B = c(1, 1)),
                                   n_positive = c(4, 8))
  # Before, rates <= 0 were moved to 0.001 and rates above 1, also Inf, to
  # 1, with a warning; only missing rates were an error, without the
  # strata.
  cases <- list(
    list(c(A = NA, B = 0.5), "A (NA)"),
    list(c(A = NaN, B = 0.5), "A (NaN)"),
    list(c(A = 0, B = 0.5), "A (0)"),
    list(c(A = -0.5, B = 0.5), "A (-0.5)"),
    list(c(A = Inf, B = 0.5), "A (Inf)"),
    list(c(A = 1.5, B = 0.5), "A (1.5)"),
    list(c(A = 0.5, B = -Inf), "B (-Inf)"),
    list(c(A = 0, B = 2), "A (0) and B (2)")
  )
  for (case in cases) {
    msg <- error_text(surv_update_rates(design, case[[1]]))
    expect_match(msg, "not greater than 0 and at most 1", fixed = TRUE)
    expect_match(msg, case[[2]], fixed = TRUE)
  }
  expect_match(error_text(surv_update_rates(design, c(A = 0, B = 2))),
               "2 strata have", fixed = TRUE)

  # A rate above 1 by rounding error only is taken as 1.
  updated <- expect_no_warning(
    surv_update_rates(design, c(A = 1 + 1e-12, B = 0.5))
  )
  expect_identical(updated$strata_info$seq_rate, c(1, 0.5))
  expect_identical(updated$weights$weight, c(1, 2))
  expect_match(error_text(surv_update_rates(design, c(A = 1 + 1e-6, B = 1))),
               "A (1.000001)", fixed = TRUE)

  # surv_design() applies the same rule to every form of the rates
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 10)
  rates <- sim$population[c("region", "seq_rate")]
  rates$seq_rate[2] <- 0
  expect_match(
    error_text(surv_design(sim$sequences, ~ region, rates, sim$population)),
    "Region_B (0)", fixed = TRUE
  )
  vec <- stats::setNames(sim$population$seq_rate, sim$population$region)
  vec[["Region_C"]] <- -1
  expect_match(
    error_text(surv_design(sim$sequences, ~ region, vec, sim$population)),
    "Region_C (-1)", fixed = TRUE
  )
  pop <- sim$population
  pop$n_sequenced[1] <- pop$n_positive[1] + 5L
  expect_match(
    error_text(surv_design(sim$sequences, ~ region,
                           ~ n_sequenced / n_positive, pop)),
    "Region_A (1.", fixed = TRUE
  )
})

test_that("the rate error says what to do with a stratum without sequences", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 10)
  pop <- rbind(sim$population, sim$population[3, ])
  pop$region[4] <- "Region_Z"
  pop$n_sequenced[4] <- 0L
  advice <- paste("A stratum without sequences can be left out of",
                  "`population`, or given the rate it is planned to have.")
  # Before, the error named the stratum and its rate only.
  msg <- error_text(surv_design(sim$sequences, ~ region,
                                ~ n_sequenced / n_positive, pop))
  expect_match(msg, "1 stratum has a sequencing rate", fixed = TRUE)
  expect_match(msg, "Region_Z (0)", fixed = TRUE)
  expect_match(msg, advice, fixed = TRUE)
  # either way works
  expect_no_error(surv_design(sim$sequences, ~ region,
                              ~ n_sequenced / n_positive, pop[1:3, ]))
  planned <- data.frame(region = pop$region,
                        seq_rate = c(sim$population$seq_rate, 0.05))
  expect_no_error(surv_design(sim$sequences, ~ region, planned, pop))
  # a stratum without sequences or cases has the rate 0 / 0
  pop$n_positive[4] <- 0L
  msg <- error_text(surv_design(sim$sequences, ~ region,
                                ~ n_sequenced / n_positive, pop))
  expect_match(msg, "Region_Z (NaN)", fixed = TRUE)
  expect_match(msg, advice, fixed = TRUE)

  # The advice is given for a rate of 0, not for a rate that cannot come
  # from a stratum without sequences.
  design <- make_stratified_design(list(A = c(1, 0), B = c(1, 1)),
                                   n_positive = c(4, 8))
  expect_match(error_text(surv_update_rates(design, c(A = 0, B = 0.5))),
               advice, fixed = TRUE)
  expect_match(error_text(surv_update_rates(design, c(A = 0, B = 2))),
               advice, fixed = TRUE)
  for (rates in list(c(A = 1.5, B = 0.5), c(A = -0.5, B = 0.5),
                     c(A = NA, B = 0.5), c(A = Inf, B = 0.5))) {
    msg <- error_text(surv_update_rates(design, rates))
    expect_match(msg, "not greater than 0 and at most 1", fixed = TRUE)
    expect_no_match(msg, "without sequences", fixed = TRUE)
  }
})


test_that("duplicated strata in the population or the rates are an error", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 10)
  rates <- sim$population[c("region", "seq_rate")]
  # Before, none of these was checked: a second row of a stratum gave the
  # design an extra stratum, and a second element of a vector was ignored.
  pop2 <- rbind(sim$population, sim$population[2, ])
  msg <- error_text(surv_design(sim$sequences, ~ region, rates, pop2))
  expect_match(msg, "1 stratum has more than one row in `population`",
               fixed = TRUE)
  expect_match(msg, "Region_B", fixed = TRUE)

  rates2 <- rbind(rates, rates[1, ])
  rates2$seq_rate[4] <- 0.9
  msg <- error_text(surv_design(sim$sequences, ~ region, rates2,
                                sim$population))
  expect_match(msg, "1 stratum has more than one rate in `sequencing_rate`",
               fixed = TRUE)
  expect_match(msg, "Region_A", fixed = TRUE)
  vec <- c(stats::setNames(rates$seq_rate, rates$region), Region_C = 0.9)
  msg <- error_text(surv_design(sim$sequences, ~ region, vec,
                                sim$population))
  expect_match(msg, "more than one rate in `sequencing_rate`", fixed = TRUE)
  expect_match(msg, "Region_C", fixed = TRUE)
  # rows for strata that are not in the population are not used
  extra <- rbind(rates, data.frame(region = c("Z", "Z"), seq_rate = 0.5))
  expect_no_error(surv_design(sim$sequences, ~ region, extra, sim$population))

  d <- surv_design(sim$sequences, ~ region, rates, sim$population)
  msg <- error_text(surv_update_rates(d, rates2))
  expect_match(msg, "more than one rate in `new_rates`", fixed = TRUE)
  expect_match(msg, "Region_A", fixed = TRUE)
  msg <- error_text(surv_update_rates(d, vec))
  expect_match(msg, "more than one rate in `new_rates`", fixed = TRUE)
})

test_that("surv_update_rates names the strata without a rate", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 10)
  rates <- sim$population[c("region", "seq_rate")]
  d <- surv_design(sim$sequences, ~ region, rates, sim$population)
  # Before, the error was "Sequencing rates contain NA values."
  msg <- error_text(surv_update_rates(d, rates[-2, ]))
  expect_match(msg, "1 stratum of `design` has no rate in `new_rates`",
               fixed = TRUE)
  expect_match(msg, "Region_B", fixed = TRUE)
  vec <- stats::setNames(rates$seq_rate, rates$region)
  msg <- error_text(surv_update_rates(d, vec[-c(1, 3)]))
  expect_match(msg, "2 strata of `design` have no rate in `new_rates`",
               fixed = TRUE)
  expect_match(msg, "Region_A", fixed = TRUE)
  expect_match(msg, "Region_C", fixed = TRUE)
  msg <- error_text(surv_update_rates(d, unname(vec)))
  expect_match(msg, "3 strata of `design` have no rate", fixed = TRUE)
  # the order of the rows does not matter, and extra strata are not used
  shuffled <- rbind(rates[c(3, 1, 2), ],
                    data.frame(region = "Z", seq_rate = 0.5))
  expect_identical(surv_update_rates(d, shuffled)$weights, d$weights)
  expect_identical(surv_update_rates(d, rev(vec))$weights, d$weights)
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
