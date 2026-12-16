test_that("surv_simulate produces expected structure", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 1)
  expect_type(sim, "list")
  expect_named(sim, c("sequences", "population", "truth", "parameters"))
  expect_s3_class(sim$sequences, "tbl_df")
  expect_true(all(c("sequence_id", "region", "source_type", "lineage",
                     "collection_date", "report_date", "epiweek") %in%
                    names(sim$sequences)))
  expect_true(nrow(sim$sequences) > 0)
  expect_s3_class(sim$population, "tbl_df")
  expect_equal(nrow(sim$population), 3)
  expect_true(all(sim$population$seq_rate > 0))
  expect_true(all(sim$population$seq_rate <= 1))
})

test_that("surv_simulate is reproducible with seed", {
  sim1 <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 42)
  sim2 <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 42)
  expect_identical(sim1$sequences, sim2$sequences)
})

test_that("surv_simulate uses custom sequencing rates", {
  rates <- c(0.5, 0.01, 0.001)
  sim <- surv_simulate(n_regions = 3, n_weeks = 10,
                       sequencing_rates = rates, seed = 1)
  by_region <- table(sim$sequences$region)
  expect_true(by_region["Region_A"] > by_region["Region_C"] * 3)
})

test_that("simulated delays are non-negative", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 1)
  delays <- as.integer(sim$sequences$report_date - sim$sequences$collection_date)
  expect_true(all(delays >= 0))
})

test_that("true prevalence sums to ~1 per region-week", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 8, seed = 1)
  sums <- sim$truth |>
    dplyr::group_by(.data$epiweek, .data$region) |>
    dplyr::summarise(total = sum(.data$true_prevalence), .groups = "drop")
  expect_true(all(abs(sums$total - 1) < 0.01))
})

test_that("a sequencing rate of 0 is an error", {
  # Before, rates that were all 0 returned a table without rows or columns
  # and a warning from the conversion of an infinite population size to
  # integer.
  expect_error(
    surv_simulate(n_regions = 2, n_weeks = 3, seed = 1,
                  sequencing_rates = c(0, 0)),
    "Every element of `sequencing_rates` must be positive"
  )
  expect_error(
    surv_simulate(n_regions = 2, n_weeks = 3, seed = 1,
                  sequencing_rates = c(0, 0), as_of = "2024-03-01"),
    "must be positive"
  )
  # Before, a rate of 0 in one region was allowed, and the population had
  # a sequencing rate of 0, which surv_design() does not accept.
  expect_error(
    surv_simulate(n_regions = 2, n_weeks = 3, seed = 1,
                  sequencing_rates = c(0, 0.2)),
    "Region_A"
  )
})

test_that("every simulated sequencing rate can be used by surv_design", {
  # Region_A draws no sequence. Before, its rate in the population was 0.
  sim <- surv_simulate(n_regions = 2, n_weeks = 3, seed = 1,
                       sequencing_rates = c(1e-9, 0.2))
  expect_identical(unique(sim$sequences$region), "Region_B")
  pop <- sim$population
  expect_identical(pop$n_sequenced[1], 0L)
  expect_identical(pop$seq_rate[1], 1e-9)
  # a region with sequences keeps the share of its cases that were
  # sequenced
  expect_identical(pop$seq_rate[2], pop$n_sequenced[2] / pop$n_positive[2])
  d <- expect_no_warning(
    surv_design(sim$sequences, ~ region, pop[c("region", "seq_rate")], pop)
  )
  expect_identical(d$strata_info$seq_rate, pop$seq_rate)

  # the default rates, over many seeds
  for (seed in 1:40) {
    rates <- surv_simulate(n_regions = 5, n_weeks = 4, seed = seed,
                           total_positive_per_week = 200)$population$seq_rate
    expect_true(all(rates > 0 & rates <= 1))
  }
})

test_that("missing sequencing rates are an argument error", {
  # Before, the call stopped later, where the number of sequences of a
  # region was missing.
  for (rates in list(c(0, NA, 0), c(0.1, NA, 0.2), c(0.1, NaN, 0.2))) {
    expect_error(
      surv_simulate(n_regions = 3, n_weeks = 2, seed = 1,
                    sequencing_rates = rates),
      "sequencing_rates.*missing values"
    )
  }
})

test_that("no sequence drawn by chance gives an empty table and a warning", {
  usual <- surv_simulate(n_regions = 2, n_weeks = 2, seed = 1)
  args <- list(n_regions = 2, n_weeks = 2, total_positive_per_week = 2,
               sequencing_rates = c(1e-9, 1e-9), seed = 1)
  # Before, the list had a table without columns.
  expect_warning(sim <- do.call(surv_simulate, args),
                 "No sequence was drawn")
  expect_named(sim, c("sequences", "population", "truth", "parameters"))
  expect_identical(sim$sequences, usual$sequences[0, ])
  expect_identical(sim$population$n_sequenced, c(0L, 0L))
  # the rates of sequencing_rates, as no case was sequenced
  expect_identical(sim$population$seq_rate, c(1e-9, 1e-9))
  expect_true(all(sim$truth$n_sequenced == 0L))
  expect_equal(nrow(sim$truth), 2 * 2 * 4)
  # one warning
  seen <- 0L
  again <- withCallingHandlers(
    do.call(surv_simulate, args),
    warning = function(w) {
      seen <<- seen + 1L
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(seen, 1L)
  expect_identical(again$sequences, usual$sequences[0, ])
  # also with a reporting cut-off, which then sets no sequence aside
  seen <- 0L
  cut <- withCallingHandlers(
    do.call(surv_simulate, c(args, list(as_of = "2024-03-01"))),
    warning = function(w) {
      seen <<- seen + 1L
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(seen, 1L)
  expect_identical(cut$sequences, usual$sequences[0, ])
  expect_identical(cut$parameters$n_unreported, 0L)
})

test_that("pop_total is a double that can pass the largest integer", {
  rates <- c(1e-4, 5e-5)
  # Before, pop_total was NA here, with a warning from as.integer().
  sim <- expect_no_warning(
    surv_simulate(n_regions = 2, n_weeks = 4, sequencing_rates = rates,
                  total_positive_per_week = 30000, seed = 3)
  )
  pop <- sim$population
  expect_type(pop$pop_total, "double")
  expect_false(anyNA(pop$pop_total))
  expect_gt(max(pop$pop_total), .Machine$integer.max)
  expect_identical(pop$pop_total, trunc(pop$n_positive / mean(rates) * 10))
  # whole numbers, as before, in the usual range too
  usual <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 1)$population
  expect_type(usual$pop_total, "double")
  expect_identical(usual$pop_total, trunc(usual$pop_total))
})
