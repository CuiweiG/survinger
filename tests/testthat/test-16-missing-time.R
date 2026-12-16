# Records whose time value is missing are left out of every period.

# `undated` has three records without a collection date and, in the column
# `batch`, without a time value; `dropped` is the design without them.
missing_time_case <- function() {
  data <- make_test_data()
  sequences <- data$sequences
  sequences$batch <- rep_len(c("b1", "b2", "b3"), nrow(sequences))
  gone <- c(1L, 2L, 60L)
  build <- function(sequences) {
    surv_design(sequences, ~ region,
                data$population[c("region", "seq_rate")], data$population,
                date_reported = "report_date")
  }
  unbatched <- sequences
  unbatched$batch[gone] <- NA
  undated <- unbatched
  undated$collection_date[gone] <- NA
  list(gone = gone, undated = build(undated), unbatched = build(unbatched),
       dropped = build(sequences[-gone, ]))
}

# Numbers of records given by the warnings about missing time values.
time_warnings <- function(expr) {
  n <- integer(0)
  withCallingHandlers(
    expr,
    survinger_missing_time = function(w) {
      n <<- c(n, w$n_missing)
      invokeRestart("muffleWarning")
    }
  )
  n
}

test_that("undated records get no epiweek in the design", {
  case <- missing_time_case()
  weeks <- case$undated$data$epiweek
  expect_true(all(is.na(weeks[case$gone])))
  expect_false(anyNA(weeks[-case$gone]))
  expect_identical(weeks[-case$gone], case$dropped$data$epiweek)
})

test_that("the weighted estimators leave out records without a time value", {
  case <- missing_time_case()
  # Before, one such record made every month, date or batch NA with
  # flag "ok", and undated records formed the epiweek "NA-WNA".
  for (time in c("epiweek", "month", "date", "batch")) {
    for (method in c("hajek", "horvitz_thompson", "poststratified")) {
      # by date, the post-stratified method also warns about a day
      # without sequences from one region
      suppressWarnings({
        n_left_out <- time_warnings(
          ours <- surv_lineage_prevalence(case$undated, "BA.5", time = time,
                                          method = method)
        )
        ref <- surv_lineage_prevalence(case$dropped, "BA.5", time = time,
                                       method = method)
      })
      expect_identical(n_left_out, 3L)
      expect_identical(ours$estimates, ref$estimates)
      expect_false(anyNA(ours$estimates$time))
      expect_false(anyNA(ours$estimates$prevalence))
      expect_equal(sum(ours$estimates$n_obs), case$undated$n_obs - 3L)
    }
  }
  expect_warning(
    surv_lineage_prevalence(case$undated, "BA.5", time = "month"),
    "3 records with a missing time value were left out"
  )
  expect_no_warning(surv_lineage_prevalence(case$dropped, "BA.5"))
})

test_that("the naive estimator leaves out records without a time value", {
  case <- missing_time_case()
  for (time in c("epiweek", "month", "date", "batch")) {
    expect_warning(
      ours <- surv_naive_prevalence(case$undated, "BA.5", time = time),
      "3 records with a missing time value were left out"
    )
    ref <- surv_naive_prevalence(case$dropped, "BA.5", time = time)
    expect_identical(ours$estimates, ref$estimates)
    expect_false(anyNA(ours$estimates$time))
    expect_equal(sum(ours$estimates$n_obs), case$undated$n_obs - 3L)
  }
})

test_that("the warning counts a single record", {
  data <- make_test_data()
  data$sequences$collection_date[7] <- NA
  design <- surv_design(data$sequences, ~ region,
                        data$population[c("region", "seq_rate")],
                        data$population)
  expect_warning(
    surv_naive_prevalence(design, "BA.5", time = "month"),
    "1 record with a missing time value was left out"
  )
})

test_that("functions that call the estimators warn once", {
  case <- missing_time_case()
  expect_identical(
    time_warnings(sens <- surv_sensitivity(case$undated, "BA.5")), 3L
  )
  expect_identical(sens, surv_sensitivity(case$dropped, "BA.5"))
  expect_identical(
    time_warnings(by <- surv_prevalence_by(case$undated, "BA.5", "region")),
    3L
  )
  expect_identical(by, surv_prevalence_by(case$dropped, "BA.5", "region"))
  expect_identical(time_warnings(quality <- surv_quality(case$undated)), 3L)
  expect_identical(quality$mean_abs_bias_pp,
                   surv_quality(case$dropped)$mean_abs_bias_pp)
  expect_identical(
    time_warnings(suppressMessages(report <- surv_report(case$undated))),
    3L
  )
  expect_identical(report$mean_bias,
                   suppressMessages(surv_report(case$dropped))$mean_bias)
  expect_identical(time_warnings(surv_sensitivity(case$dropped, "BA.5")),
                   integer(0))
})

test_that("nowcast and adjusted prevalence leave out the same records", {
  case <- missing_time_case()
  fit <- make_poisson_delay_fit(8)
  ref <- surv_nowcast_lineage(case$dropped, fit, "BA.5")
  expect_warning(
    ours <- surv_nowcast_lineage(case$undated, fit, "BA.5"),
    "3 records with a missing time value were left out"
  )
  expect_identical(ours$estimates, ref$estimates)
  # a column as time: the dates are there, the time values are not
  for (lineage in list("BA.5", NULL)) {
    ref <- surv_nowcast_lineage(case$dropped, fit, lineage, time = "batch")
    expect_identical(
      time_warnings(ours <- surv_nowcast_lineage(case$unbatched, fit, lineage,
                                                 time = "batch")),
      3L
    )
    expect_identical(ours$estimates, ref$estimates)
    expect_false(anyNA(ours$estimates$time))
  }
  ref <- surv_adjusted_prevalence(case$dropped, fit, "BA.5", time = "batch")
  expect_identical(
    time_warnings(ours <- surv_adjusted_prevalence(case$unbatched, fit,
                                                   "BA.5", time = "batch")),
    3L
  )
  expect_identical(ours$estimates, ref$estimates)
  expect_false(anyNA(ours$estimates$time))
  expect_identical(
    time_warnings(sens <- surv_sensitivity(case$unbatched, "BA.5", fit,
                                           time = "batch")),
    3L
  )
  expect_true("adjusted" %in% sens$method)
  expect_false(anyNA(sens$time))
})

test_that("an undated sequence adds no week to the detection probability", {
  case <- missing_time_case()
  n_seq <- case$undated$strata_info$n_sequenced_obs
  expect_equal(sum(n_seq), case$undated$n_obs)
  # four weeks of collection dates, not five
  det <- surv_detection_probability(case$undated, 0.01)
  expect_equal(det$overall, 1 - 0.99^(sum(n_seq) / 4), tolerance = 1e-12)
})

# A design in which no record has a time value: no collection date and, in
# the column `batch`, no time value. In `one_group`, only the records of
# Region_A are without them; `full` has every date.
no_time_case <- function() {
  data <- make_test_data()
  build <- function(sequences) {
    surv_design(sequences, ~ region,
                data$population[c("region", "seq_rate")], data$population,
                date_reported = "report_date")
  }
  sequences <- data$sequences
  sequences$batch <- rep_len(c("b1", "b2", "b3"), nrow(sequences))
  none <- sequences
  none$batch <- NA_character_
  none$collection_date <- as.Date(NA)
  one_group <- sequences
  in_a <- one_group$region == "Region_A"
  one_group$batch[in_a] <- NA
  one_group$collection_date[in_a] <- NA
  list(none = build(none), one_group = build(one_group),
       full = build(sequences), n = nrow(sequences), n_a = sum(in_a))
}

# The estimates of no period; `time` is of the type of the time values.
no_periods <- function(time) {
  tibble::tibble(
    time = if (time == "date") as.Date(character(0)) else character(0),
    lineage = character(0), n_obs = integer(0), n_target = integer(0),
    prevalence = numeric(0), se = numeric(0), ci_lower = numeric(0),
    ci_upper = numeric(0), effective_n = numeric(0), flag = character(0)
  )
}

test_that("without any time value the estimates keep their columns", {
  case <- no_time_case()
  # Before, the estimates were a table without rows or columns, except for
  # epiweeks, where every record was in the period "NA-WNA".
  for (time in c("epiweek", "month", "date", "batch")) {
    for (method in c("hajek", "horvitz_thompson", "poststratified")) {
      n_left_out <- time_warnings(
        ours <- surv_lineage_prevalence(case$none, "BA.5", time = time,
                                        method = method)
      )
      expect_identical(n_left_out, case$n)
      expect_s3_class(ours, "surv_prevalence")
      expect_identical(ours$estimates, no_periods(time))
    }
    n_left_out <- time_warnings(
      naive <- surv_naive_prevalence(case$none, "BA.5", time = time)
    )
    expect_identical(n_left_out, case$n)
    expect_identical(naive$estimates, no_periods(time))
    # what reads the estimates gives no warning about missing columns
    expect_no_warning(shown <- surv_table(ours))
    expect_identical(nrow(shown), 0L)
    expect_no_warning(summary_row <- glance(ours))
    expect_identical(summary_row$n_periods, 0L)
    expect_identical(tidy(ours), no_periods(time))
    expect_identical(nrow(surv_design_effect(ours, naive)), 0L)
    expect_named(surv_bind(ours, naive),
                 c(names(no_periods(time)), "source"))
  }
})

test_that("plots of estimates without periods can be drawn", {
  case <- no_time_case()
  for (time in c("epiweek", "date")) {
    suppressWarnings({
      ours <- surv_lineage_prevalence(case$none, "BA.5", time = time)
      naive <- surv_naive_prevalence(case$none, "BA.5", time = time)
    })
    expect_no_warning(built <- ggplot2::ggplot_build(plot(ours)))
    expect_s3_class(plot(ours), "ggplot")
    expect_identical(nrow(built$data[[1]]), 0L)
    expect_no_warning(
      ggplot2::ggplot_build(surv_compare_estimates(ours, naive))
    )
  }
})

test_that("surv_prevalence_by keeps a group without any time value", {
  case <- no_time_case()
  # Before, the call stopped because the estimates of Region_A had no
  # columns; by epiweek, earlier versions gave it the period "NA-WNA".
  for (time in c("epiweek", "month", "date", "batch")) {
    n_left_out <- time_warnings(
      by <- surv_prevalence_by(case$one_group, "BA.5", "region", time = time)
    )
    expect_identical(n_left_out, case$n_a)
    in_a <- by$group == "Region_A"
    expect_identical(sum(in_a), 1L)
    expect_true(is.na(by$time[in_a]))
    expect_identical(by$n_obs[in_a], 0L)
    expect_true(is.na(by$prevalence[in_a]))
    full <- surv_prevalence_by(case$full, "BA.5", "region", time = time)
    expect_identical(by[!in_a, ], full[full$group != "Region_A", ])
    expect_identical(class(by$time), class(full$time))

    # no group has a time value: one row for each
    n_left_out <- time_warnings(
      by <- surv_prevalence_by(case$none, "BA.5", "region", time = time)
    )
    expect_identical(n_left_out, case$n)
    expect_identical(by$group, paste0("Region_", c("A", "B", "C")))
    expect_true(all(is.na(by$time)))
    expect_identical(by$n_obs, c(0L, 0L, 0L))
    expect_named(by, names(full))
  }
})

test_that("surv_sensitivity has no rows without any time value", {
  case <- no_time_case()
  # Before, the call stopped because the estimates had no columns.
  for (time in c("epiweek", "month", "date", "batch")) {
    n_left_out <- time_warnings(
      sens <- surv_sensitivity(case$none, "BA.5", time = time)
    )
    expect_identical(n_left_out, case$n)
    full <- suppressWarnings(surv_sensitivity(case$full, "BA.5", time = time))
    expect_identical(sens, full[0, ])
  }
  # with a delay fit, the adjusted estimate has no record to use
  expect_error(
    suppressMessages(
      surv_sensitivity(case$none, "BA.5", make_poisson_delay_fit(8))
    ),
    "No record was collected and reported"
  )
})

test_that("surv_quality and surv_report work without any time value", {
  case <- no_time_case()
  # Before, both warned about columns that the estimates did not have, and
  # the report about the minimum and maximum of no dates.
  seen <- character(0)
  quality <- withCallingHandlers(
    surv_quality(case$none),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(seen, 1L)
  expect_match(seen, paste(case$n, "records with a missing time value"))
  expect_identical(nrow(quality), 1L)
  expect_identical(quality$n_obs, case$n)
  expect_true(is.nan(quality$mean_abs_bias_pp))

  seen <- character(0)
  shown <- character(0)
  report <- withCallingHandlers(
    surv_report(case$none),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      shown <<- c(shown, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_length(seen, 1L)
  expect_match(seen, paste(case$n, "records with a missing time value"))
  expect_true(any(grepl("Period: no sequence has a collection date", shown,
                        fixed = TRUE)))
  expect_true(any(grepl("difference: not available", shown, fixed = TRUE)))
  expect_false(any(grepl("Inf|NaN", shown)))
  expect_identical(report$n_obs, case$n)
  expect_true(is.nan(report$mean_bias))

  # with dates, the period and the difference are shown as before
  shown <- character(0)
  withCallingHandlers(
    surv_report(case$full),
    message = function(m) {
      shown <<- c(shown, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("Period: 2024-01-01 to 2024-01-28", shown,
                        fixed = TRUE)))
  expect_true(any(grepl("percentage points", shown, fixed = TRUE)))
})

# A design in which Region_C has four sequences, with the collection date
# also as a number, an integer, a factor and a date-time. With `undated`,
# no sequence of Region_A has a collection date.
small_group_case <- function(undated = FALSE) {
  data <- make_test_data()
  sequences <- data$sequences
  in_c <- which(sequences$region == "Region_C")
  sequences <- sequences[-in_c[-(1:4)], ]
  dates <- sequences$collection_date
  sequences$day_number <- as.numeric(dates - as.Date("2024-01-01")) + 0.5
  sequences$day_count <- as.integer(dates - as.Date("2024-01-01"))
  sequences$week_factor <- factor(format(dates, "%V"))
  sequences$collected_at <- as.POSIXct(format(dates), tz = "UTC")
  if (undated) {
    sequences$collection_date[sequences$region == "Region_A"] <- NA
  }
  surv_design(sequences, ~ region,
              data$population[c("region", "seq_rate")], data$population)
}

test_that("surv_prevalence_by gives a small group a time of its type", {
  design <- small_group_case()
  # Before, the time of the row of Region_C was a character value: the
  # call stopped for dates, numbers and date-times, and a factor column
  # gave a character time.
  types <- list(
    epiweek = "character", month = "character", date = "Date",
    day_number = "numeric", day_count = "integer", week_factor = "factor",
    collected_at = c("POSIXct", "POSIXt")
  )
  for (time in names(types)) {
    by <- surv_prevalence_by(design, "BA.5", "region", time = time)
    expect_identical(class(by$time), types[[time]])
    in_c <- by$group == "Region_C"
    expect_identical(sum(in_c), 1L)
    expect_true(is.na(by$time[in_c]))
    expect_identical(by$n_obs[in_c], 0L)
    expect_true(is.na(by$prevalence[in_c]))
    expect_false(anyNA(by$time[!in_c]))
    expect_false(anyNA(by$prevalence[!in_c]))
    expect_setequal(by$group, paste0("Region_", c("A", "B", "C")))
  }
  expect_identical(levels(by$time), NULL)
  by <- surv_prevalence_by(design, "BA.5", "region", time = "week_factor")
  expect_identical(levels(by$time), levels(design$data$week_factor))
})

test_that("surv_prevalence_by takes a small and an undated group", {
  design <- small_group_case(undated = TRUE)
  n_a <- sum(design$data$region == "Region_A")
  # Before, the row of Region_A had a missing date and that of Region_C a
  # missing character value, and the call stopped.
  n_left_out <- time_warnings(
    by <- surv_prevalence_by(design, "BA.5", "region", time = "date")
  )
  expect_identical(n_left_out, n_a)
  expect_s3_class(by$time, "Date")
  no_estimate <- by$group %in% c("Region_A", "Region_C")
  expect_identical(by$group[no_estimate], c("Region_A", "Region_C"))
  expect_true(all(is.na(by$time[no_estimate])))
  expect_identical(by$n_obs[no_estimate], c(0L, 0L))
  expect_false(anyNA(by$time[!no_estimate]))
  expect_identical(
    sum(by$n_obs[!no_estimate]),
    sum(design$data$region == "Region_B")
  )
})

test_that("surv_prevalence_by stops for an unrecognized time", {
  # four sequences from each region: every group is a small one
  data <- make_test_data()
  sequences <- data$sequences
  nth <- stats::ave(seq_len(nrow(sequences)), sequences$region,
                    FUN = seq_along)
  design <- surv_design(sequences[nth <= 4L, ], ~ region,
                        data$population[c("region", "seq_rate")],
                        data$population)
  by <- surv_prevalence_by(design, "BA.5", "region")
  expect_identical(by$n_obs, c(0L, 0L, 0L))
  # Version 0.1.1 looked at `time` only for a group with five sequences or
  # more, so it returned these rows for a `time` that it did not recognize.
  expect_error(
    surv_prevalence_by(design, "BA.5", "region", time = "no_such_column"),
    "not recognized"
  )
  expect_error(
    surv_prevalence_by(small_group_case(), "BA.5", "region",
                       time = "no_such_column"),
    "not recognized"
  )
})

# The warnings and the lines shown while `expr` is evaluated.
warnings_and_lines <- function(expr) {
  warnings <- character(0)
  lines <- character(0)
  withCallingHandlers(
    expr,
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      lines <<- c(lines, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(warnings = warnings, lines = lines)
}

test_that("a design without collection dates can be printed", {
  case <- no_time_case()
  # Before, print() and summary() warned about the minimum and the maximum
  # of no dates.
  seen <- warnings_and_lines(print(case$none))
  expect_identical(seen$warnings, character(0))
  expect_true(any(grepl("Date range: no sequence has a collection date",
                        seen$lines, fixed = TRUE)))
  expect_false(any(grepl("Inf|NA", seen$lines)))

  seen <- warnings_and_lines(
    utils::capture.output(print(summarized <- summary(case$none)))
  )
  expect_identical(seen$warnings, character(0))
  expect_true(any(grepl("Period: no sequence has a collection date",
                        seen$lines, fixed = TRUE)))
  expect_false(any(grepl("Inf|NA", seen$lines)))
  expect_identical(summarized$date_range, as.Date(c(NA, NA)))
  expect_identical(summarized$n_obs, case$n)

  # with dates, the range is shown as before
  dates <- range(case$full$data$collection_date)
  seen <- warnings_and_lines(print(case$full))
  expect_true(any(grepl(paste("Date range:", dates[1], "to", dates[2]),
                        seen$lines, fixed = TRUE)))
  seen <- warnings_and_lines(
    utils::capture.output(print(summarized <- summary(case$full)))
  )
  expect_true(any(grepl(paste("Period:", dates[1], "to", dates[2]),
                        seen$lines, fixed = TRUE)))
  expect_identical(summarized$date_range, dates)
  # a single undated sequence does not change the range
  one <- missing_time_case()
  expect_identical(summary(one$undated)$date_range,
                   summary(one$dropped)$date_range)
})

test_that("an empty nowcast names the missing time values as the cause", {
  case <- no_time_case()
  fit <- make_poisson_delay_fit(8)
  ref <- surv_nowcast_lineage(case$full, fit, "BA.5")
  # The second warning names the cause: the design has many records of the
  # lineage, but no record has a time value.
  for (lineage in list("BA.5", NULL)) {
    for (time in c("epiweek", "date", "batch")) {
      seen <- warnings_and_lines(
        ours <- surv_nowcast_lineage(case$none, fit, lineage, time = time)
      )
      expect_length(seen$warnings, 2L)
      expect_match(seen$warnings[1],
                   paste(case$n, "records with a missing time value"))
      expect_match(seen$warnings[2], "No record to count has a time value")
      expect_false(any(grepl("lineage", seen$warnings)))
      expect_s3_class(ours, "surv_nowcast")
      expect_identical(nrow(ours$estimates), 0L)
      expect_named(ours$estimates, names(ref$estimates))
      expect_identical(ours$lineage, lineage)
    }
  }
  # a lineage that the design does not have is still named
  seen <- warnings_and_lines(
    ours <- surv_nowcast_lineage(case$full, fit, "no such lineage")
  )
  expect_length(seen$warnings, 1L)
  expect_match(seen$warnings, "No sequences found for lineage")
  expect_identical(nrow(ours$estimates), 0L)
})

test_that("an empty nowcast tells an undated lineage from an absent one", {
  data <- make_test_data()
  sequences <- data$sequences
  sequences$batch <- rep_len(c("b1", "b2", "b3"), nrow(sequences))
  of_lineage <- sequences$lineage == "BA.5"
  build <- function(sequences) {
    surv_design(sequences, ~ region,
                data$population[c("region", "seq_rate")], data$population,
                date_reported = "report_date")
  }
  undated <- sequences
  undated$collection_date[of_lineage] <- NA
  unbatched <- sequences
  unbatched$batch[of_lineage] <- NA
  fit <- make_poisson_delay_fit(8)
  left_out <- paste(sum(of_lineage), "records with a missing time value")
  # The second warning names the cause: the design has records of the
  # lineage, but none of them has a time value.
  cases <- list(epiweek = build(undated), batch = build(unbatched))
  for (time in names(cases)) {
    seen <- warnings_and_lines(
      ours <- surv_nowcast_lineage(cases[[time]], fit, "BA.5", time = time)
    )
    expect_length(seen$warnings, 2L)
    expect_match(seen$warnings[1], left_out)
    expect_match(seen$warnings[2],
                 "No record of lineage .BA\\.5. to count has a time value")
    expect_false(any(grepl("No sequences found", seen$warnings)))
    expect_s3_class(ours, "surv_nowcast")
    expect_identical(nrow(ours$estimates), 0L)
  }
  # the records of another lineage are counted
  seen <- warnings_and_lines(
    ours <- surv_nowcast_lineage(cases$epiweek, fit, "XBB.1.5")
  )
  expect_length(seen$warnings, 1L)
  expect_match(seen$warnings, left_out)
  expect_identical(sum(ours$estimates$n_observed),
                   sum(sequences$lineage == "XBB.1.5"))
  # a lineage that the design does not have keeps its message
  seen <- warnings_and_lines(
    ours <- surv_nowcast_lineage(cases$epiweek, fit, "no such lineage")
  )
  expect_length(seen$warnings, 2L)
  expect_match(seen$warnings[2], "No sequences found for lineage")
  expect_identical(nrow(ours$estimates), 0L)
})

test_that("a stratified delay fit takes a time column without any value", {
  case <- missing_time_case()
  design <- case$dropped
  full <- design
  design$data$batch <- NA_character_
  fit <- make_poisson_delay_fit(c(Region_A = 6, Region_B = 8, Region_C = 10))
  # Before, the call stopped with an assertion on `stratum` from
  # surv_reporting_probability(), which had no cell to look up.
  suppressWarnings(
    n_left_out <- time_warnings(
      adjusted <- surv_adjusted_prevalence(design, fit, "BA.5",
                                           time = "batch")
    )
  )
  expect_identical(n_left_out, design$n_obs)
  ref <- surv_adjusted_prevalence(full, fit, "BA.5", time = "batch")
  expect_identical(adjusted$estimates, ref$estimates[0, ])
})

test_that("a nowcast by a column counts a record without a collection date", {
  data <- make_test_data()
  sequences <- data$sequences
  sequences$batch <- rep_len(c("b1", "b2", "b3"), nrow(sequences))
  build <- function(sequences) {
    surv_design(sequences, ~ region,
                data$population[c("region", "seq_rate")], data$population,
                date_reported = "report_date")
  }
  in_b1 <- sequences$batch == "b1"
  for (fit in list(make_poisson_delay_fit(8),
                   make_poisson_delay_fit(c(Region_A = 6, Region_B = 8,
                                            Region_C = 10)))) {
    full <- surv_nowcast_lineage(build(sequences), fit, time = "batch")
    expect_identical(full$estimates$time, c("b1", "b2", "b3"))

    # Before, one such record made the nowcast of its batch missing, with
    # no warning.
    undated <- sequences
    undated$collection_date[which(in_b1)[1L]] <- NA
    expect_no_warning(
      ours <- surv_nowcast_lineage(build(undated), fit, time = "batch")
    )
    expect_identical(ours$estimates$n_observed, full$estimates$n_observed)
    expect_false(anyNA(ours$estimates))
    expect_identical(
      ours$estimates$median_collection[1L],
      stats::median(undated$collection_date[in_b1], na.rm = TRUE)
    )
    expect_identical(ours$estimates[-1L, ], full$estimates[-1L, ])

    # A batch without any collection date has no days since collection.
    undated$collection_date[in_b1] <- NA
    expect_warning(
      ours <- surv_nowcast_lineage(build(undated), fit, time = "batch"),
      "1 period has no record with a collection date"
    )
    expect_identical(ours$estimates$n_observed, full$estimates$n_observed)
    expect_true(is.na(ours$estimates$n_estimated[1L]))
    expect_identical(ours$estimates[-1L, ], full$estimates[-1L, ])
  }
})
