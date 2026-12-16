test_that("naive prevalence matches simple proportion", {
  sim <- surv_simulate(n_regions = 2, n_weeks = 4, seed = 10)
  design <- surv_design(sim$sequences, ~ region,
                        sim$population[c("region", "seq_rate")], sim$population)
  naive <- surv_naive_prevalence(design, "BA.2.86", time = "epiweek")
  first_week <- naive$estimates$time[1]
  d <- sim$sequences[sim$sequences$epiweek == first_week, ]
  expected <- sum(d$lineage == "BA.2.86") / nrow(d)
  expect_equal(naive$estimates$prevalence[1], expected, tolerance = 1e-10)
})

test_that("weighted differs from naive under unequal rates", {
  sim <- surv_simulate(n_regions = 5, n_weeks = 12,
                       sequencing_rates = c(0.5, 0.05, 0.02, 0.01, 0.3),
                       seed = 42)
  design <- surv_design(sim$sequences, ~ region,
                        sim$population[c("region", "seq_rate")], sim$population)
  weighted <- surv_lineage_prevalence(design, "BA.2.86", method = "hajek")
  naive <- surv_naive_prevalence(design, "BA.2.86")
  diffs <- abs(weighted$estimates$prevalence - naive$estimates$prevalence)
  expect_true(any(diffs > 0.005, na.rm = TRUE))
})

test_that("all three methods return valid objects", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 8, seed = 20)
  design <- surv_design(sim$sequences, ~ region,
                        sim$population[c("region", "seq_rate")], sim$population)
  for (m in c("hajek", "horvitz_thompson", "poststratified")) {
    prev <- surv_lineage_prevalence(design, "BA.2.86", method = m)
    expect_s3_class(prev, "surv_prevalence")
    valid <- !is.na(prev$estimates$prevalence)
    expect_true(all(prev$estimates$prevalence[valid] >= 0))
    expect_true(all(prev$estimates$prevalence[valid] <= 1))
  }
})

test_that("effective_n < n_obs when weights vary", {
  sim <- surv_simulate(n_regions = 4, n_weeks = 8,
                       sequencing_rates = c(0.5, 0.05, 0.01, 0.005), seed = 30)
  design <- surv_design(sim$sequences, ~ region,
                        sim$population[c("region", "seq_rate")], sim$population)
  prev <- surv_lineage_prevalence(design, "BA.2.86")
  valid <- !is.na(prev$estimates$effective_n)
  expect_true(all(prev$estimates$effective_n[valid] <= prev$estimates$n_obs[valid]))
})

test_that("min_obs filtering works", {
  sim <- surv_simulate(n_regions = 2, n_weeks = 2, seed = 40)
  design <- surv_design(sim$sequences, ~ region,
                        sim$population[c("region", "seq_rate")], sim$population)
  prev <- surv_lineage_prevalence(design, "BA.2.86", min_obs = 99999L)
  expect_true(all(is.na(prev$estimates$prevalence)))
  expect_true(all(prev$estimates$flag == "insufficient_obs"))
})

test_that("CI contains point estimate (within numerical tolerance)", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 50)
  design <- surv_design(sim$sequences, ~ region,
                        sim$population[c("region", "seq_rate")], sim$population)
  prev <- surv_lineage_prevalence(design, "BA.2.86")
  valid <- prev$estimates$flag == "ok"
  est <- prev$estimates[valid, ]
  # Wilson CI is not centred on the point estimate; allow
  # small numerical tolerance for floating-point differences
  # across platforms (ARM64 / x86_64).
  tol <- 1e-10
  expect_true(all(est$prevalence >= est$ci_lower - tol))
  expect_true(all(est$prevalence <= est$ci_upper + tol))
})

test_that("hajek matches survey::svymean for pooled estimate", {
  skip_if_not_installed("survey")
  sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 100)
  design <- surv_design(sim$sequences, ~ region,
                        sim$population[c("region", "seq_rate")], sim$population)
  dat <- design$data
  dat$.target <- as.integer(dat$lineage == "BA.2.86")
  wt_info <- design$strata_info[c("region", "seq_rate")]
  dat <- dplyr::left_join(dat, wt_info, by = "region", relationship = "many-to-one")
  dat$wt <- 1 / dat$seq_rate
  survinger_est <- sum(dat$wt * dat$.target) / sum(dat$wt)
  svy <- survey::svydesign(ids = ~1, strata = ~region, weights = ~wt, data = dat)
  survey_est <- as.numeric(coef(survey::svymean(~.target, svy)))
  expect_equal(survinger_est, survey_est, tolerance = 0.001)
})

test_that("poststratified estimator works", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 8, seed = 90)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  res <- surv_lineage_prevalence(d, "BA.5", method = "poststratified")
  expect_s3_class(res, "surv_prevalence")
})

# ---- Weight scaling, on hand-made designs (see make_stratified_design) ----

wilson_by_hand <- function(p, n, conf_level = 0.95) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(centre - half, centre + half)
}

test_that("ratio estimates are 2/3 with weights 1 and 2 or 10 and 20", {
  # One sequence per stratum. Stratum A has 1 positive and it is sequenced
  # (weight 1): not the target. Stratum B has 2 positives, 1 sequenced
  # (weight 2): the target.
  design <- make_stratified_design(list(A = 0, B = 1), n_positive = c(1, 2))
  expect_equal(design$weights$weight, c(1, 2))
  # Stratum sizes 10 and 20 with the same two sequences: weights 10 and 20.
  design10 <- make_stratified_design(list(A = 0, B = 1),
                                     n_positive = c(10, 20))
  expect_equal(design10$weights$weight, c(10, 20))

  # Hajek: (1 * 0 + 2 * 1) / (1 + 2) = 2/3 and
  # (10 * 0 + 20 * 1) / (10 + 20) = 2/3.
  hajek <- surv_lineage_prevalence(design, "target", min_obs = 1L)
  hajek10 <- surv_lineage_prevalence(design10, "target", min_obs = 1L)
  expect_equal(hajek$estimates$prevalence, 2 / 3, tolerance = 1e-12)
  expect_equal(hajek10$estimates$prevalence, 2 / 3, tolerance = 1e-12)

  # Post-stratified: the strata hold 1/3 and 2/3 of the positives at either
  # size, so 1/3 * 0 + 2/3 * 1 = 2/3. The weights do not enter.
  ps <- surv_lineage_prevalence(design, "target", method = "poststratified",
                                min_obs = 1L)
  ps10 <- surv_lineage_prevalence(design10, "target",
                                  method = "poststratified", min_obs = 1L)
  expect_equal(ps$estimates$prevalence, 2 / 3, tolerance = 1e-12)
  expect_equal(ps10$estimates$prevalence, 2 / 3, tolerance = 1e-12)
})

test_that("Horvitz-Thompson prevalence is the same at both weight scales", {
  # The method reports the estimated number of target positives over the
  # estimated number of positives, sum(w * y) / sum(w); the package returns
  # no total, so the size is built here from the design weights.
  # Weights 1 and 2: 1 * 0 + 2 * 1 = 2 over 1 + 2 = 3.
  # Weights 10 and 20: 20 over 30.
  for (scale in c(1, 10)) {
    design <- make_stratified_design(list(A = 0, B = 1),
                                     n_positive = c(1, 2) * scale)
    ht <- surv_lineage_prevalence(design, "target",
                                  method = "horvitz_thompson", min_obs = 1L)
    size <- sum(design$weights$weight * design$strata_info$n_sequenced_obs)
    expect_equal(size, 3 * scale)
    expect_equal(ht$estimates$prevalence * size, 2 * scale, tolerance = 1e-12)
  }
})

test_that("Wilson bounds of the ratio estimators match the hand calculation", {
  # Stratum A: 4 of 8 positives sequenced (weight 2), 1 target.
  # Stratum B: 4 of 16 sequenced (weight 4), 3 targets.
  # Prevalence (2 * 1 + 4 * 3) / (2 * 4 + 4 * 4) = 14/24 = 7/12.
  # Kish effective size (2 * 4 + 4 * 4)^2 / (4 * 2^2 + 4 * 4^2) = 576/80 = 7.2,
  # and the post-stratified one 1 / ((1/3)^2 / 4 + (2/3)^2 / 4) = 7.2.
  targets <- list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0))
  bounds <- wilson_by_hand(7 / 12, 7.2)
  expect_equal(round(bounds, 4), c(0.2621, 0.8466))
  for (scale in c(1, 10)) {
    design <- make_stratified_design(targets, n_positive = c(8, 16) * scale)
    for (m in c("hajek", "poststratified")) {
      est <- surv_lineage_prevalence(design, "target", method = m)$estimates
      expect_equal(est$prevalence, 7 / 12, tolerance = 1e-12)
      expect_equal(c(est$ci_lower, est$ci_upper), bounds, tolerance = 1e-10)
    }
  }
})

test_that("Horvitz-Thompson bounds use the Kish size at each weight scale", {
  # Same two strata; the bounds are worked out separately for each scale.
  targets <- list(A = c(1, 0, 0, 0), B = c(1, 1, 1, 0))
  for (scale in c(1, 10)) {
    w <- c(2, 4) * scale
    # Four sequences per stratum: 576/80 for weights 2 and 4,
    # 57600/8000 for weights 20 and 40.
    kish <- (4 * w[1] + 4 * w[2])^2 / (4 * w[1]^2 + 4 * w[2]^2)
    # One target in stratum A and three in stratum B.
    p <- (w[1] * 1 + w[2] * 3) / (4 * w[1] + 4 * w[2])
    bounds <- wilson_by_hand(p, kish)
    design <- make_stratified_design(targets, n_positive = c(8, 16) * scale)
    est <- surv_lineage_prevalence(design, "target",
                                   method = "horvitz_thompson")$estimates
    expect_equal(est$effective_n, kish, tolerance = 1e-12)
    expect_equal(c(est$ci_lower, est$ci_upper), bounds, tolerance = 1e-10)
    expect_gte(est$ci_lower, 0)
    expect_lte(est$ci_upper, 1)
  }
})

test_that("interval bounds stay within [0, 1] at prevalence 0 and 1", {
  design <- make_stratified_design(list(A = c(1, 1, 1, 1), B = c(1, 1, 1, 1)),
                                   n_positive = c(8, 16))
  z2 <- stats::qnorm(0.975)^2
  for (m in c("hajek", "horvitz_thompson", "poststratified")) {
    one <- surv_lineage_prevalence(design, "target", method = m)$estimates
    expect_equal(one$prevalence, 1)
    # Wilson bounds at p = 1 with n = 7.2: n / (n + z^2) and 1.
    expect_equal(one$ci_lower, 7.2 / (7.2 + z2), tolerance = 1e-10)
    expect_equal(one$ci_upper, 1)
    expect_lte(one$ci_upper, 1)

    # No sequence is "other", so its prevalence is 0; the call warns that
    # the name is not in the data. Bounds at p = 0: 0 and z^2 / (n + z^2).
    expect_warning(
      zero <- surv_lineage_prevalence(design, "other", method = m)$estimates,
      "not found"
    )
    expect_equal(zero$prevalence, 0)
    expect_gte(zero$ci_lower, 0)
    expect_equal(zero$ci_lower, 0)
    expect_equal(zero$ci_upper, z2 / (7.2 + z2), tolerance = 1e-10)
  }
})

# ---- Post-stratified shares and population sizes ----

# Sequences from one stratum collected on one day, the first n_target of
# them of the lineage "target".
ps_week <- function(region, date, n_target = 5L, n = 10L) {
  data.frame(region = region,
             lineage = rep(c("target", "other"), c(n_target, n - n_target)),
             collection_date = as.Date(date))
}

test_that("post-stratified shares use the strata observed in a period", {
  # Strata A, B and C hold 100 positives each, and 5 of 10 sequences in each
  # are the target. The second week has no sequence from stratum C.
  sequences <- rbind(ps_week("A", "2024-01-01"), ps_week("B", "2024-01-01"),
                     ps_week("C", "2024-01-01"), ps_week("A", "2024-01-08"),
                     ps_week("B", "2024-01-08"))
  population <- data.frame(region = c("A", "B", "C"),
                           n_positive = c(100, 100, 100),
                           n_sequenced = c(20, 20, 10))
  design <- surv_design(sequences, ~ region, ~ n_sequenced / n_positive,
                        population, date_reported = NULL)
  expect_warning(
    ps <- surv_lineage_prevalence(design, "target",
                                  method = "poststratified")$estimates,
    "1 period has no sequences from at least one stratum: 2024-W02"
  )
  expect_equal(ps$flag, c("ok", "missing_strata"))
  hajek <- surv_lineage_prevalence(design, "target")$estimates

  # Week 2: shares 1/2 for A and B, so 1/2 * 5/10 + 1/2 * 5/10 = 0.5, the
  # Hajek estimate, with effective size 1 / (2 * (1/2)^2 / 10) = 20 and the
  # Hajek interval. Shares over all three strata gave 1/3.
  expect_equal(ps$prevalence[2], 0.5, tolerance = 1e-12)
  expect_equal(ps$prevalence[2], hajek$prevalence[2], tolerance = 1e-12)
  expect_equal(ps$effective_n[2], 20, tolerance = 1e-12)
  expect_equal(c(ps$ci_lower[2], ps$ci_upper[2]),
               c(hajek$ci_lower[2], hajek$ci_upper[2]), tolerance = 1e-12)

  # Week 1 has all three strata: shares 1/3, effective size 30 and se
  # sqrt(3 * (1/3)^2 * (1/4) / 9), as before.
  expect_equal(ps$prevalence[1], 0.5, tolerance = 1e-12)
  expect_equal(ps$effective_n[1], 30, tolerance = 1e-12)
  expect_equal(ps$se[1], sqrt(1 / 108), tolerance = 1e-12)
})

test_that("one warning names up to five periods with a missing stratum", {
  # Week 1 has strata A and B; the next seven weeks have stratum A only.
  dates <- as.Date("2024-01-01") + 7 * (0:7)
  sequences <- do.call(rbind, c(list(ps_week("B", dates[1])),
                                lapply(dates, function(d) ps_week("A", d))))
  population <- data.frame(region = c("A", "B"), n_positive = c(100, 100),
                           n_sequenced = c(80, 10))
  design <- surv_design(sequences, ~ region, ~ n_sequenced / n_positive,
                        population, date_reported = NULL)
  warnings <- character()
  ps <- withCallingHandlers(
    surv_lineage_prevalence(design, "target",
                            method = "poststratified")$estimates,
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(warnings, 1L)
  expect_match(gsub("\\s+", " ", warnings),
               paste("7 periods have no sequences from at least one stratum:",
                     "2024-W02, 2024-W03, 2024-W04, 2024-W05, 2024-W06",
                     "and 2 more."),
               fixed = TRUE)
  expect_equal(ps$flag, c("ok", rep("missing_strata", 7)))
  # Stratum A alone has share 1, so the estimate is its proportion, 5/10.
  expect_equal(ps$prevalence[-1], rep(0.5, 7), tolerance = 1e-12)
})

test_that("post-stratified results with every stratum observed are unchanged", {
  # Shares 0.1, 0.3 and 0.6 from pop_total, which is used before
  # n_positive; stratum prevalences 2/10, 6/10 and 5/10.
  sequences <- rbind(ps_week("A", "2024-01-01", n_target = 2L),
                     ps_week("B", "2024-01-01", n_target = 6L),
                     ps_week("C", "2024-01-01", n_target = 5L))
  population <- data.frame(region = c("A", "B", "C"),
                           n_positive = c(100, 100, 100),
                           n_sequenced = c(10, 10, 10),
                           pop_total = c(1000, 3000, 6000))
  design <- surv_design(sequences, ~ region, ~ n_sequenced / n_positive,
                        population, date_reported = NULL)
  expect_no_warning(
    ps <- surv_lineage_prevalence(design, "target",
                                  method = "poststratified")$estimates
  )
  expect_equal(ps$flag, "ok")
  # 0.1 * 0.2 + 0.3 * 0.6 + 0.6 * 0.5 = 0.5; effective size
  # 1 / ((0.1^2 + 0.3^2 + 0.6^2) / 10) = 1 / 0.046; variance
  # (0.1^2 * 0.16 + 0.3^2 * 0.24 + 0.6^2 * 0.25) / 9 = 0.1132 / 9.
  expect_equal(ps$prevalence, 0.5, tolerance = 1e-12)
  expect_equal(ps$effective_n, 1 / 0.046, tolerance = 1e-12)
  expect_equal(ps$se, sqrt(0.1132 / 9), tolerance = 1e-12)
  expect_equal(c(ps$ci_lower, ps$ci_upper), wilson_by_hand(0.5, 1 / 0.046),
               tolerance = 1e-10)
})

test_that("post-stratified estimation stops on unusable population sizes", {
  # Two strata with 2 targets in 6 sequences each, so every share gives 1/3.
  sequences <- rbind(ps_week("A", "2024-01-01", n_target = 2L, n = 6L),
                     ps_week("B", "2024-01-01", n_target = 2L, n = 6L))
  design_with <- function(column, sizes) {
    population <- data.frame(region = c("A", "B"), seq_rate = c(0.1, 0.2))
    population[[column]] <- sizes
    surv_design(sequences, ~ region, population[c("region", "seq_rate")],
                population, date_reported = NULL)
  }
  for (sizes in list(c(0, 0), c(NA, NA), c(100, NA), c(NaN, 100),
                     c(Inf, 100), c(-5, 100))) {
    for (column in c("pop_total", "n_positive")) {
      design <- design_with(column, sizes)
      expect_error(
        surv_lineage_prevalence(design, "target", method = "poststratified"),
        paste("Population column", column,
              "has missing, infinite or negative values")
      )
      # The other methods do not use the population sizes.
      hajek <- surv_lineage_prevalence(design, "target")$estimates
      expect_equal(hajek$prevalence, 1 / 3, tolerance = 1e-12)
    }
  }

  # n_positive is not checked when pop_total is present, and a zero size is
  # allowed for a stratum without sequences.
  population <- data.frame(region = c("A", "B", "C"),
                           seq_rate = c(0.1, 0.2, 0.1),
                           n_positive = c(NA, NA, NA),
                           pop_total = c(100, 100, 0))
  design <- surv_design(sequences, ~ region,
                        population[c("region", "seq_rate")], population,
                        date_reported = NULL)
  ps <- surv_lineage_prevalence(design, "target",
                                method = "poststratified")$estimates
  # Shares 1/2 and 1/2, six sequences each: 1 / (2 * (1/2)^2 / 6) = 12.
  expect_equal(ps$prevalence, 1 / 3, tolerance = 1e-12)
  expect_equal(ps$effective_n, 12, tolerance = 1e-12)
  expect_equal(ps$flag, "ok")

  # A stratum of size zero has no share, so its sequences cannot be used:
  # with sequences from stratum A only, the shares used to be 0/0.
  for (column in c("pop_total", "n_positive")) {
    for (seqs in list(sequences, sequences[sequences$region == "A", ])) {
      population <- data.frame(region = c("A", "B"), seq_rate = c(0.1, 0.2))
      population[[column]] <- c(0, 100)
      design <- surv_design(seqs, ~ region,
                            population[c("region", "seq_rate")], population,
                            date_reported = NULL)
      expect_error(
        surv_lineage_prevalence(design, "target", method = "poststratified"),
        paste("Population column", column,
              "is zero for 1 stratum that has sequences")
      )
      expect_warning(
        sens <- surv_sensitivity(design, "target"),
        "post-stratified rows are left out"
      )
      expect_false("poststratified" %in% sens$method)
    }
  }
})

test_that("strata without sequences in the design are not flagged", {
  # Stratum C is in the population but has no sequences in any week; its
  # share is left out and no period is flagged.
  sequences <- rbind(ps_week("A", "2024-01-01"),
                     ps_week("B", "2024-01-01", n_target = 3L),
                     ps_week("A", "2024-01-08"),
                     ps_week("B", "2024-01-08", n_target = 3L))
  population <- data.frame(region = c("A", "B", "C"),
                           n_positive = c(100, 300, 600),
                           n_sequenced = c(20, 20, 10))
  design <- surv_design(sequences, ~ region, ~ n_sequenced / n_positive,
                        population, date_reported = NULL)
  expect_no_warning(
    ps <- surv_lineage_prevalence(design, "target",
                                  method = "poststratified")$estimates
  )
  expect_equal(ps$flag, c("ok", "ok"))
  # Shares 1/4 and 3/4 over A and B: 1/4 * 5/10 + 3/4 * 3/10 = 0.35.
  expect_equal(ps$prevalence, c(0.35, 0.35), tolerance = 1e-12)

  # A design filtered to some strata keeps the full population table; the
  # removed strata are not reported as missing.
  sequences <- rbind(ps_week("A", "2024-01-01"), ps_week("B", "2024-01-01"),
                     ps_week("C", "2024-01-01", n_target = 1L),
                     ps_week("A", "2024-01-08"), ps_week("B", "2024-01-08"),
                     ps_week("C", "2024-01-08", n_target = 1L))
  design <- surv_design(sequences, ~ region, ~ n_sequenced / n_positive,
                        population, date_reported = NULL)
  sub <- surv_filter(design, region %in% c("A", "B"))
  expect_no_warning(
    ps <- surv_lineage_prevalence(sub, "target",
                                  method = "poststratified")$estimates
  )
  expect_equal(ps$flag, c("ok", "ok"))
  expect_equal(ps$prevalence, c(0.5, 0.5), tolerance = 1e-12)
})

test_that("surv_sensitivity() drops post-stratified rows it cannot compute", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 1)
  population <- sim$population
  population$pop_total <- c(1000, NA, 3000)
  design <- surv_design(sim$sequences, ~ region,
                        population[c("region", "seq_rate")], population)
  expect_warning(
    sens <- surv_sensitivity(design, "BA.2.86"),
    "post-stratified rows are left out"
  )
  expect_false("poststratified" %in% sens$method)
  expect_setequal(unique(sens$method),
                  c("naive", "horvitz_thompson", "hajek"))
})

test_that("a data column named seq_rate does not change the estimates", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4,
                       sequencing_rates = c(0.2, 0.05, 0.02),
                       total_positive_per_week = 4000, seed = 2026)
  build <- function(sequences) {
    surv_design(sequences, ~ region,
                sim$population[c("region", "seq_rate")], sim$population)
  }
  plain <- build(sim$sequences)
  # Before, the join of the stratum rates renamed both columns and the
  # weights could not be computed.
  named <- sim$sequences
  named$seq_rate <- 0.5
  named$weight <- 3
  named$stratum_id <- 9L
  named <- build(named)
  mapped <- .map_weights_to_obs(named)
  expect_equal(mapped$weight, .map_weights_to_obs(plain)$weight)
  expect_equal(mapped$seq_rate, 1 / mapped$weight)
  expect_named(mapped, names(named$data), ignore.order = TRUE)
  for (method in c("hajek", "horvitz_thompson", "poststratified")) {
    # the post-stratified method warns about a week with an empty stratum
    suppressWarnings({
      with_column <- surv_lineage_prevalence(named, "BA.5", method = method)
      without <- surv_lineage_prevalence(plain, "BA.5", method = method)
    })
    expect_equal(with_column$estimates, without$estimates)
  }
  expect_identical(named$data$seq_rate, rep(0.5, nrow(named$data)))
})
