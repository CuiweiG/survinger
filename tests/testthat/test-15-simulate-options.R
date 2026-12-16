# surv_simulate(): persistent stratum effects and the reporting cut-off.

sim_args <- list(n_regions = 3, n_weeks = 8,
                 sequencing_rates = c(0.3, 0.1, 0.02),
                 total_positive_per_week = 5000, seed = 11)

test_that("the defaults leave the simulated data unchanged", {
  base <- do.call(surv_simulate, sim_args)
  same <- do.call(surv_simulate,
                  c(sim_args, list(stratum_effects = NULL, as_of = NULL)))
  expect_identical(base$sequences, same$sequences)
  expect_identical(base$truth, same$truth)
  expect_null(base$parameters$stratum_effects)
  expect_null(base$parameters$as_of)
  expect_identical(base$parameters$n_unreported, 0L)
  # an all-zero matrix adds no effect and draws no random number
  zero <- do.call(surv_simulate,
                  c(sim_args, list(stratum_effects = matrix(0, 3, 4))))
  expect_identical(zero$sequences$lineage, base$sequences$lineage)
  expect_equal(zero$truth$true_prevalence, base$truth$true_prevalence,
               tolerance = 1e-12)
})

test_that("the default output is that of the version before the options", {
  # Values computed with the released simulator, which had neither
  # argument, for the arguments in sim_args.
  base <- do.call(surv_simulate, sim_args)
  expect_identical(nrow(base$sequences), 9136L)
  counts <- table(base$sequences$lineage)
  expect_identical(names(counts), c("BA.2.86", "BA.5", "Other", "XBB.1.5"))
  expect_identical(as.integer(counts), c(215L, 4742L, 962L, 3217L))
  ba5 <- base$truth[base$truth$lineage == "BA.5", ]
  expect_equal(round(sum(ba5$true_prevalence * ba5$n_positive), 4),
               21256.0815)
  expect_identical(base$population$n_positive, c(29653L, 554L, 10166L))
  expect_identical(base$population$n_sequenced, c(8891L, 40L, 205L))
  # a double since the fix for low rates, with the same values
  expect_identical(base$population$pop_total, c(2118071, 39571, 726142))
  expect_equal(sum(as.numeric(base$sequences$report_date)), 180532679)
})

test_that("a stratum effect is kept in every week", {
  effects <- matrix(0, 3, 4)
  effects[3, 1] <- 1.5
  sim <- do.call(surv_simulate, c(sim_args, list(stratum_effects = effects)))
  expect_equal(unname(sim$parameters$stratum_effects), effects)
  expect_equal(dimnames(sim$parameters$stratum_effects),
               list(paste0("Region_", c("A", "B", "C")),
                    sim$parameters$lineage_names))
  truth <- sim$truth[sim$truth$lineage == "BA.5", ]
  wide <- tapply(truth$true_prevalence,
                 list(truth$epiweek, truth$region), mean)
  # Region_C is above both other regions in each of the eight weeks; the
  # weekly noise has standard deviation 0.02.
  expect_true(all(wide[, "Region_C"] > wide[, "Region_A"] + 0.05))
  expect_true(all(wide[, "Region_C"] > wide[, "Region_B"] + 0.05))
  # Regions without an effect differ by noise only.
  expect_lt(max(abs(wide[, "Region_A"] - wide[, "Region_B"])), 0.15)
  # The log odds ratio of BA.5 against "Other" between Region_C and
  # Region_A is the effect, up to the weekly noise.
  other <- sim$truth[sim$truth$lineage == "Other", ]
  wide_o <- tapply(other$true_prevalence,
                   list(other$epiweek, other$region), mean)
  log_or <- log(wide[, "Region_C"] / wide_o[, "Region_C"]) -
    log(wide[, "Region_A"] / wide_o[, "Region_A"])
  expect_equal(mean(log_or), 1.5, tolerance = 0.2)
  sums <- tapply(sim$truth$true_prevalence,
                 list(sim$truth$epiweek, sim$truth$region), sum)
  expect_equal(as.numeric(sums), rep(1, 24), tolerance = 1e-12)
})

test_that("an effect tied to the sequencing rate biases the naive estimate", {
  effects <- matrix(0, 3, 4)
  effects[3, 1] <- 1.5
  sim <- do.call(surv_simulate, c(sim_args, list(stratum_effects = effects)))
  design <- surv_design(sim$sequences, ~ region,
                        sim$population[c("region", "seq_rate")],
                        sim$population)
  truth <- sim$truth[sim$truth$lineage == "BA.5", ]
  target <- vapply(split(truth, truth$epiweek), function(d) {
    sum(d$true_prevalence * d$n_positive) / sum(d$n_positive)
  }, numeric(1))
  naive <- surv_naive_prevalence(design, "BA.5")$estimates
  hajek <- surv_lineage_prevalence(design, "BA.5")$estimates
  expect_equal(naive$time, names(target))
  # BA.5 is more common where few cases are sequenced, so the unweighted
  # proportion is too low in every week; the weighted one is not.
  expect_true(all(naive$prevalence < target))
  expect_lt(mean(naive$prevalence - target), -0.03)
  expect_lt(abs(mean(hajek$prevalence - target)), 0.03)
})

test_that("a scalar draws effects once per region and lineage", {
  sim <- do.call(surv_simulate, c(sim_args, list(stratum_effects = 0.8)))
  e <- sim$parameters$stratum_effects
  expect_equal(dim(e), c(3L, 4L))
  expect_gt(stats::sd(e), 0.2)
  again <- do.call(surv_simulate, c(sim_args, list(stratum_effects = 0.8)))
  expect_identical(sim$sequences, again$sequences)
  # passing the drawn matrix back gives the same regional prevalences up
  # to the weekly noise, which comes from a different point of the stream
  fixed <- do.call(surv_simulate, c(sim_args, list(stratum_effects = e)))
  expect_lt(max(abs(fixed$truth$true_prevalence -
                      sim$truth$true_prevalence)), 0.2)
  # the population shares and sizes are drawn before the effects
  base <- do.call(surv_simulate, sim_args)
  expect_gt(stats::cor(sim$population$pop_total, base$population$pop_total),
            0.99)
})

test_that("stratum_effects is validated", {
  expect_error(surv_simulate(n_regions = 3, n_weeks = 2, seed = 1,
                             stratum_effects = matrix(0, 2, 4)),
               "exactly 3 rows")
  expect_error(surv_simulate(n_regions = 3, n_weeks = 2, seed = 1,
                             stratum_effects = -1),
               "not >= 0")
  expect_error(surv_simulate(n_regions = 3, n_weeks = 2, seed = 1,
                             stratum_effects = matrix(Inf, 3, 4)),
               "finite")
  expect_error(surv_simulate(n_regions = 3, n_weeks = 2, seed = 1,
                             stratum_effects = c(0.1, 0.2)),
               "length 1")
})

test_that("large stratum effects do not overflow", {
  args <- list(n_regions = 3, n_weeks = 2, seed = 1)
  effects <- matrix(0, 3, 4)
  effects[3, 1] <- 1000
  sim <- do.call(surv_simulate, c(args, list(stratum_effects = effects)))
  truth <- sim$truth
  expect_true(all(truth$true_prevalence >= 0 & truth$true_prevalence <= 1))
  sums <- tapply(truth$true_prevalence,
                 list(truth$epiweek, truth$region), sum)
  expect_equal(as.numeric(sums), rep(1, 6), tolerance = 1e-12)
  # the lineage with the effect is nearly all of Region_C
  top <- truth[truth$region == "Region_C" & truth$lineage == "BA.5", ]
  expect_true(all(top$true_prevalence > 0.95))
  # a constant row changes nothing, however large
  low <- do.call(surv_simulate,
                 c(args, list(stratum_effects = matrix(-1000, 3, 4))))
  zero <- do.call(surv_simulate,
                  c(args, list(stratum_effects = matrix(0, 3, 4))))
  expect_identical(low$truth, zero$truth)
  expect_identical(low$sequences, zero$sequences)
})

test_that("as_of keeps the records reported by the cut-off", {
  full <- do.call(surv_simulate, sim_args)
  cut <- as.Date("2024-02-12")
  part <- do.call(surv_simulate, c(sim_args, list(as_of = cut)))
  expect_true(all(part$sequences$report_date <= cut))
  kept <- full$sequences[full$sequences$report_date <= cut, ]
  expect_identical(part$sequences, kept)
  expect_identical(part$parameters$as_of, cut)
  expect_identical(part$parameters$n_unreported,
                   nrow(full$sequences) - nrow(kept))
  expect_gt(part$parameters$n_unreported, 0L)
  # truth and population describe all sequences
  expect_identical(part$truth, full$truth)
  expect_identical(part$population, full$population)
  # a character date is accepted
  chr <- do.call(surv_simulate, c(sim_args, list(as_of = "2024-02-12")))
  expect_identical(chr$sequences, part$sequences)
})

test_that("as_of truncates recent weeks more than early ones", {
  full <- do.call(surv_simulate, sim_args)
  part <- do.call(surv_simulate, c(sim_args, list(as_of = "2024-02-12")))
  n_full <- table(full$sequences$epiweek)
  n_part <- table(factor(part$sequences$epiweek, levels = names(n_full)))
  share <- as.numeric(n_part / n_full)
  # 2024-02-12 is the first day of week 7: weeks 1 and 2 are four weeks
  # old or more and nearly complete, week 6 is less than half reported
  # and week 8 has not started.
  expect_gt(min(share[1:2]), 0.9)
  expect_lt(share[6], 0.5)
  expect_equal(share[8], 0)
  expect_true(all(diff(share[3:8]) <= 0))
})

test_that("as_of is validated", {
  expect_error(surv_simulate(n_regions = 2, n_weeks = 2, seed = 1,
                             as_of = "2023-01-01"), "reported")
  expect_error(surv_simulate(n_regions = 2, n_weeks = 2, seed = 1,
                             as_of = as.Date(c("2024-01-10", "2024-01-20"))),
               "length 1")
  expect_error(surv_simulate(n_regions = 2, n_weeks = 2, seed = 1,
                             as_of = NA),
               "missing values")
})
