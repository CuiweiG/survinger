# Sequences whose lineage is missing are counted neither for nor against a
# lineage: the estimators leave them out.

# `untyped` has three sequences without a lineage, all collected in the
# first week; `dropped` is the design without them and `full` the design
# in which every sequence has a lineage. In `both`, the first of the three
# and one other sequence have no collection date either, and
# `both_dropped` is the design without these four. In `none`, no sequence
# has a lineage; in `one_group`, none of Region_A has one.
missing_lineage_case <- function() {
  data <- make_test_data()
  sequences <- data$sequences
  sequences$batch <- rep_len(c("b1", "b2", "b3"), nrow(sequences))
  build <- function(sequences) {
    surv_design(sequences, ~ region,
                data$population[c("region", "seq_rate")], data$population,
                date_reported = "report_date")
  }
  gone <- c(1L, 2L, 60L)
  untyped <- sequences
  untyped$lineage[gone] <- NA
  both <- untyped
  both$collection_date[c(1L, 7L)] <- NA
  none <- sequences
  none$lineage <- NA_character_
  one_group <- sequences
  in_a <- one_group$region == "Region_A"
  one_group$lineage[in_a] <- NA
  list(
    untyped = build(untyped), dropped = build(sequences[-gone, ]),
    full = build(sequences), both = build(both),
    both_dropped = build(sequences[-c(gone, 7L), ]),
    none = build(none), one_group = build(one_group),
    n = nrow(sequences), n_a = sum(in_a)
  )
}

# What `expr` signals: the numbers of records given by the warnings about
# missing time values and about missing lineages, the messages of every
# other warning, and the lines shown.
signals <- function(expr) {
  time <- integer(0)
  lineage <- integer(0)
  other <- character(0)
  lines <- character(0)
  withCallingHandlers(
    expr,
    survinger_missing_time = function(w) {
      time <<- c(time, w$n_missing)
      invokeRestart("muffleWarning")
    },
    survinger_missing_lineage = function(w) {
      lineage <<- c(lineage, w$n_missing)
      invokeRestart("muffleWarning")
    },
    warning = function(w) {
      other <<- c(other, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      lines <<- c(lines, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(time = time, lineage = lineage, other = other, lines = lines)
}

# The warnings when `n` sequences without a lineage are left out, once.
only_lineage <- function(n) {
  list(time = integer(0), lineage = n, other = character(0))
}

test_that("the estimators leave out sequences without a lineage", {
  case <- missing_lineage_case()
  # Before, the estimates of the first week were NA with the flag "ok",
  # and its n_obs counted the three sequences.
  for (time in c("epiweek", "month", "date", "batch")) {
    for (method in c("hajek", "horvitz_thompson", "poststratified")) {
      seen <- signals(
        ours <- surv_lineage_prevalence(case$untyped, "BA.5", time = time,
                                        method = method)
      )
      # by date, the post-stratified method also warns about a day
      # without sequences from one region
      ref <- suppressWarnings(
        surv_lineage_prevalence(case$dropped, "BA.5", time = time,
                                method = method)
      )
      expect_identical(seen$lineage, 3L)
      expect_identical(seen$time, integer(0))
      expect_identical(ours$estimates, ref$estimates)
      expect_false(anyNA(ours$estimates$prevalence))
      expect_equal(sum(ours$estimates$n_obs), case$n - 3L)
    }
    seen <- signals(
      ours <- surv_naive_prevalence(case$untyped, "BA.5", time = time)
    )
    expect_identical(seen[1:3], only_lineage(3L))
    ref <- surv_naive_prevalence(case$dropped, "BA.5", time = time)
    expect_identical(ours$estimates, ref$estimates)
    expect_equal(sum(ours$estimates$n_obs), case$n - 3L)
  }
  expect_warning(
    surv_lineage_prevalence(case$untyped, "BA.5"),
    "3 sequences with a missing lineage were left out",
    class = "survinger_missing_lineage"
  )
  # a factor column is treated in the same way
  as_factor <- case$untyped
  as_factor$data$lineage <- factor(as_factor$data$lineage)
  seen <- signals(ours <- surv_lineage_prevalence(as_factor, "BA.5"))
  expect_identical(seen[1:3], only_lineage(3L))
  expect_identical(ours$estimates,
                   surv_lineage_prevalence(case$dropped, "BA.5")$estimates)
  # a design in which every sequence has a lineage gives no warning
  expect_no_warning(surv_lineage_prevalence(case$full, "BA.5"))
  expect_no_warning(surv_naive_prevalence(case$full, "BA.5"))
})

test_that("the warning counts a single sequence", {
  data <- make_test_data()
  data$sequences$lineage[7] <- NA
  design <- surv_design(data$sequences, ~ region,
                        data$population[c("region", "seq_rate")],
                        data$population)
  expect_warning(
    surv_naive_prevalence(design, "BA.5"),
    "1 sequence with a missing lineage was left out"
  )
})

test_that("a sequence without a time value is not counted a second time", {
  case <- missing_lineage_case()
  # Two sequences have no collection date, and one of them has no lineage
  # either; two more have a date and no lineage.
  for (method in c("hajek", "poststratified")) {
    seen <- signals(
      ours <- surv_lineage_prevalence(case$both, "BA.5", method = method)
    )
    expect_identical(seen[1:3],
                     list(time = 2L, lineage = 2L, other = character(0)))
    ref <- surv_lineage_prevalence(case$both_dropped, "BA.5",
                                   method = method)
    expect_identical(ours$estimates, ref$estimates)
  }
  seen <- signals(ours <- surv_naive_prevalence(case$both, "BA.5"))
  expect_identical(seen[c("time", "lineage")], list(time = 2L, lineage = 2L))
  expect_identical(
    ours$estimates,
    surv_naive_prevalence(case$both_dropped, "BA.5")$estimates
  )
  # one warning of each kind from the functions that call the estimators
  seen <- signals(surv_sensitivity(case$both, "BA.5"))
  expect_identical(seen[c("time", "lineage")], list(time = 2L, lineage = 2L))
  seen <- signals(surv_prevalence_by(case$both, "BA.5", "region"))
  expect_identical(seen[c("time", "lineage")], list(time = 2L, lineage = 2L))
  seen <- signals(surv_quality(case$both))
  expect_identical(seen[c("time", "lineage")], list(time = 2L, lineage = 2L))
})

test_that("functions that call the estimators warn once", {
  case <- missing_lineage_case()
  fit <- make_poisson_delay_fit(8)
  seen <- signals(sens <- surv_sensitivity(case$untyped, "BA.5"))
  expect_identical(seen[1:3], only_lineage(3L))
  expect_identical(sens, surv_sensitivity(case$dropped, "BA.5"))
  seen <- signals(sens <- surv_sensitivity(case$untyped, "BA.5", fit))
  expect_identical(seen[1:3], only_lineage(3L))
  expect_identical(sens, surv_sensitivity(case$dropped, "BA.5", fit))
  expect_true("adjusted" %in% sens$method)
  expect_false(anyNA(sens$prevalence))

  seen <- signals(by <- surv_prevalence_by(case$untyped, "BA.5", "region"))
  expect_identical(seen[1:3], only_lineage(3L))
  expect_identical(by, surv_prevalence_by(case$dropped, "BA.5", "region"))

  seen <- signals(
    adjusted <- surv_adjusted_prevalence(case$untyped, fit, "BA.5")
  )
  expect_identical(seen[1:3], only_lineage(3L))
  expect_identical(
    adjusted$estimates,
    surv_adjusted_prevalence(case$dropped, fit, "BA.5")$estimates
  )
  expect_false(anyNA(adjusted$estimates$prevalence))

  seen <- signals(quality <- surv_quality(case$untyped))
  expect_identical(seen[1:3], only_lineage(3L))
  expect_identical(quality$mean_abs_bias_pp,
                   surv_quality(case$dropped)$mean_abs_bias_pp)
  seen <- signals(report <- surv_report(case$untyped))
  expect_identical(seen[1:3], only_lineage(3L))
  expect_identical(report$mean_bias,
                   suppressMessages(surv_report(case$dropped))$mean_bias)

  data <- make_test_data()
  data$sequences$lineage[c(1L, 2L, 60L)] <- NA
  rates <- data$population[c("region", "seq_rate")]
  seen <- signals(
    ours <- surv_estimate(data$sequences, ~ region, rates, data$population,
                          "BA.5")
  )
  expect_identical(seen[1:3], only_lineage(3L))
  expect_identical(ours$estimates,
                   surv_lineage_prevalence(case$dropped, "BA.5")$estimates)
  seen <- signals(
    surv_estimate(data$sequences, ~ region, rates, data$population, "BA.5",
                  correct_delay = TRUE)
  )
  expect_identical(seen[1:3], only_lineage(3L))

  # no warning when every sequence has a lineage
  seen <- signals(surv_sensitivity(case$full, "BA.5", fit))
  expect_identical(seen$lineage, integer(0))
})

test_that("a nowcast of a lineage leaves out records without a lineage", {
  case <- missing_lineage_case()
  fit <- make_poisson_delay_fit(8)
  # Before, the three records formed a row of their own, with a missing
  # time.
  for (time in c("epiweek", "date", "batch")) {
    seen <- signals(
      ours <- surv_nowcast_lineage(case$untyped, fit, "BA.5", time = time)
    )
    expect_identical(seen[1:3], only_lineage(3L))
    ref <- surv_nowcast_lineage(case$dropped, fit, "BA.5", time = time)
    expect_identical(ours$estimates, ref$estimates)
    expect_false(anyNA(ours$estimates$time))
  }
  # without a lineage, every record is counted
  seen <- signals(every <- surv_nowcast_lineage(case$untyped, fit))
  expect_identical(seen[1:3], only_lineage(integer(0)))
  expect_identical(sum(every$estimates$n_observed), case$n)
  expect_identical(every$estimates,
                   surv_nowcast_lineage(case$full, fit)$estimates)
})

test_that("without any lineage the estimates keep their columns", {
  case <- missing_lineage_case()
  # Before, the estimators warned that the lineage was not found, with no
  # lineage to suggest, and returned rows of NA with the flag "ok".
  for (time in c("epiweek", "month", "date", "batch")) {
    for (method in c("hajek", "horvitz_thompson", "poststratified")) {
      seen <- signals(
        ours <- surv_lineage_prevalence(case$none, "BA.5", time = time,
                                        method = method)
      )
      expect_identical(seen[1:3], only_lineage(case$n))
      full <- suppressWarnings(
        surv_lineage_prevalence(case$full, "BA.5", time = time,
                                method = method)
      )
      expect_s3_class(ours, "surv_prevalence")
      expect_identical(ours$estimates, full$estimates[0, ])
    }
    seen <- signals(
      naive <- surv_naive_prevalence(case$none, "BA.5", time = time)
    )
    expect_identical(seen[1:3], only_lineage(case$n))
    full <- surv_naive_prevalence(case$full, "BA.5", time = time)
    expect_identical(naive$estimates, full$estimates[0, ])
  }
  seen <- signals(sens <- surv_sensitivity(case$none, "BA.5"))
  expect_identical(seen[1:3], only_lineage(case$n))
  expect_identical(sens, surv_sensitivity(case$full, "BA.5")[0, ])
})

test_that("without any lineage the nowcast of a lineage is empty", {
  case <- missing_lineage_case()
  fit <- make_poisson_delay_fit(8)
  # Before, every record was counted in one row with a missing time.
  every <- surv_nowcast_lineage(case$full, fit)
  seen <- signals(ours <- surv_nowcast_lineage(case$none, fit, "BA.5"))
  expect_identical(seen$lineage, case$n)
  expect_identical(seen$time, integer(0))
  expect_length(seen$other, 1L)
  expect_match(seen$other, "No record to count has a lineage")
  expect_s3_class(ours, "surv_nowcast")
  expect_identical(nrow(ours$estimates), 0L)
  expect_named(ours$estimates, names(every$estimates))
  # without a lineage, the records are counted as before
  seen <- signals(ours <- surv_nowcast_lineage(case$none, fit))
  expect_identical(seen[1:3], only_lineage(integer(0)))
  expect_identical(ours$estimates, every$estimates)

  # the adjusted prevalence has no rows, and the same two warnings
  seen <- signals(
    adjusted <- surv_adjusted_prevalence(case$none, fit, "BA.5")
  )
  expect_identical(seen$lineage, case$n)
  expect_length(seen$other, 1L)
  expect_match(seen$other, "No record to count has a lineage")
  full <- surv_adjusted_prevalence(case$full, fit, "BA.5")
  expect_s3_class(adjusted, "surv_adjusted")
  expect_identical(adjusted$estimates, full$estimates[0, ])
})

test_that("surv_prevalence_by keeps a group without any lineage", {
  case <- missing_lineage_case()
  full <- surv_prevalence_by(case$full, "BA.5", "region")
  # Before, Region_A had a row of NA for every week.
  seen <- signals(
    by <- surv_prevalence_by(case$one_group, "BA.5", "region")
  )
  expect_identical(seen[1:3], only_lineage(case$n_a))
  in_a <- by$group == "Region_A"
  expect_identical(sum(in_a), 1L)
  expect_true(is.na(by$time[in_a]))
  expect_identical(by$n_obs[in_a], 0L)
  expect_true(is.na(by$prevalence[in_a]))
  expect_identical(by[!in_a, ], full[full$group != "Region_A", ])

  # no group has a lineage: one row for each
  seen <- signals(by <- surv_prevalence_by(case$none, "BA.5", "region"))
  expect_identical(seen[1:3], only_lineage(case$n))
  expect_identical(by$group, paste0("Region_", c("A", "B", "C")))
  expect_true(all(is.na(by$time)))
  expect_identical(by$n_obs, c(0L, 0L, 0L))
  expect_named(by, names(full))
})

test_that("a stratum without any lineage is one without sequences", {
  case <- missing_lineage_case()
  kept <- surv_filter(case$full, region != "Region_A")
  for (method in c("hajek", "horvitz_thompson", "poststratified")) {
    seen <- signals(
      ours <- surv_lineage_prevalence(case$one_group, "BA.5",
                                      method = method)
    )
    expect_identical(seen[1:3], only_lineage(case$n_a))
    ref <- surv_lineage_prevalence(kept, "BA.5", method = method)
    expect_identical(ours$estimates, ref$estimates)
    expect_identical(unique(ours$estimates$flag), "ok")
  }
})

test_that("surv_quality and surv_report work without any lineage", {
  case <- missing_lineage_case()
  # Before, both stopped with an error about the type of 'lineage', as no
  # lineage could be selected.
  seen <- signals(quality <- surv_quality(case$none))
  expect_identical(seen[1:3], only_lineage(case$n))
  expect_identical(nrow(quality), 1L)
  expect_identical(quality$n_obs, case$n)
  expect_identical(quality$n_lineages, 0L)
  expect_true(is.nan(quality$mean_abs_bias_pp))
  expect_identical(quality$target_lineage, NA_character_)

  seen <- signals(report <- surv_report(case$none))
  expect_identical(seen[1:3], only_lineage(case$n))
  expect_true(any(grepl("bias: not available", seen$lines, fixed = TRUE)))
  expect_true(any(grepl("Target: detect a lineage at 1% prevalence",
                        seen$lines, fixed = TRUE)))
  expect_false(any(grepl("NULL|NaN", seen$lines)))
  expect_identical(report$n_obs, case$n)
  expect_true(is.nan(report$mean_bias))

  # a lineage that is given is kept
  seen <- signals(quality <- surv_quality(case$none, "BA.5"))
  expect_identical(seen[1:3], only_lineage(case$n))
  expect_identical(quality$target_lineage, "BA.5")
  expect_true(is.nan(quality$mean_abs_bias_pp))
  # with lineages, the target is selected and shown as before
  seen <- signals(surv_report(case$full))
  expect_true(any(grepl("Target: detect BA.5 at 1% prevalence",
                        seen$lines, fixed = TRUE)))
})

test_that("a missing lineage is not counted as a lineage", {
  case <- missing_lineage_case()
  # Before, print() and surv_quality() counted five lineages.
  seen <- signals(print(case$untyped))
  expect_identical(seen$other, character(0))
  expect_true(any(grepl("Lineages: 4", seen$lines, fixed = TRUE)))
  expect_true(any(grepl("Sequences without a lineage: 3", seen$lines,
                        fixed = TRUE)))
  expect_identical(
    suppressWarnings(surv_quality(case$untyped))$n_lineages, 4L
  )
  counts <- summary(case$untyped)$lineage_counts
  expect_length(counts, 4L)
  expect_identical(sum(counts), case$n - 3L)

  seen <- signals(print(case$none))
  expect_identical(seen$other, character(0))
  expect_true(any(grepl("Lineages: 0", seen$lines, fixed = TRUE)))
  expect_true(any(grepl(paste("Sequences without a lineage:", case$n),
                        seen$lines, fixed = TRUE)))
  expect_length(summary(case$none)$lineage_counts, 0L)

  # when every sequence has a lineage, the line is not shown
  seen <- signals(print(case$full))
  expect_true(any(grepl("Lineages: 4", seen$lines, fixed = TRUE)))
  expect_false(any(grepl("without a lineage", seen$lines, fixed = TRUE)))
})

test_that("a stratified delay fit takes a design without any lineage", {
  case <- missing_lineage_case()
  fit <- make_poisson_delay_fit(c(Region_A = 6, Region_B = 8, Region_C = 10))
  # Before, the call stopped with an assertion on `stratum` from
  # surv_reporting_probability(), which had no cell to look up.
  seen <- signals(
    adjusted <- surv_adjusted_prevalence(case$none, fit, "BA.5")
  )
  expect_identical(seen$lineage, case$n)
  expect_length(seen$other, 1L)
  expect_match(seen$other, "No record to count has a lineage")
  full <- surv_adjusted_prevalence(case$full, fit, "BA.5")
  expect_identical(adjusted$estimates, full$estimates[0, ])
  seen <- signals(sens <- surv_sensitivity(case$none, "BA.5", fit))
  expect_identical(seen$lineage, case$n)
  expect_identical(sens, surv_sensitivity(case$full, "BA.5", fit)[0, ])
})
