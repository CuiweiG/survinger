test_that("equal allocation divides evenly", {
  sim <- surv_simulate(n_regions = 4, n_weeks = 4, seed = 1)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  n <- .equal_allocation(4, 100)
  expect_equal(sum(n), 100)
  expect_equal(length(n), 4)
})

test_that("total allocation equals capacity for all objectives", {
  sim <- surv_simulate(n_regions = 4, n_weeks = 8, seed = 2)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  for (obj in c("min_mse", "max_detection", "min_imbalance")) {
    a <- surv_optimize_allocation(d, obj, total_capacity = 200,
                                  target_prevalence = 0.05)
    expect_equal(sum(a$allocation$n_allocated), 200)
  }
})

test_that("min_per_stratum is respected", {
  sim <- surv_simulate(n_regions = 5, n_weeks = 8, seed = 3)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  a <- surv_optimize_allocation(d, "min_mse", total_capacity = 100,
                                min_per_stratum = 10)
  expect_true(all(a$allocation$n_allocated >= 10))
})

test_that("allocation is integer-valued", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 6, seed = 4)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  a <- surv_optimize_allocation(d, "min_mse", total_capacity = 500)
  expect_true(all(a$allocation$n_allocated == as.integer(a$allocation$n_allocated)))
})

test_that("compare_allocations returns correct structure", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 6, seed = 5)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  comp <- surv_compare_allocations(d, total_capacity = 200)
  expect_s3_class(comp, "tbl_df")
  expect_true("strategy" %in% names(comp))
  expect_true(nrow(comp) == 5)
})

test_that("print.surv_allocation works", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 6)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  a <- surv_optimize_allocation(d, "min_mse", total_capacity = 100)
  expect_no_error(print(a))
})

test_that("print.surv_allocation does not call the allocation optimal", {
  sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 6)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  a <- surv_optimize_allocation(d, "min_imbalance", total_capacity = 100)
  header <- character()
  utils::capture.output(withCallingHandlers(
    print(a),
    message = function(m) {
      header <<- c(header, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  ))
  expect_true(any(grepl("Sequencing Allocation", header)))
  expect_false(any(grepl("Optimal", header)))
})

test_that("make_test_data() leaves the random seed as it found it", {
  # The fixture seeds the generator to make its data, and puts the state
  # back, so that a test after it draws the same numbers as one before it.
  withr::local_seed(11)
  before <- stats::runif(3)
  withr::local_seed(11)
  invisible(make_test_data())
  expect_equal(stats::runif(3), before)
  # and the data it makes are the same each time
  expect_equal(make_test_data()$sequences, make_test_data()$sequences)
})


# ---- Designs and enumeration for the exact objectives ----

# Three regions of 20 sequences each, 14, 7 and 2 of them of the lineage
# "Variant"; n_positive 40, 35 and 25, so the shares are 0.4, 0.35 and
# 0.25; costs of 9, 5 and 1 per sequence.
make_allocation_optimization_design <- function() {
  regions <- c("A", "B", "C")
  target_counts <- c(14L, 7L, 2L)
  sequences <- purrr::map2_dfr(regions, target_counts, function(region, y) {
    n <- 20L
    tibble::tibble(
      sequence_id = paste0(region, seq_len(n)),
      region = region,
      lineage = c(rep("Variant", y), rep("Background", n - y)),
      collection_date = as.Date("2024-01-01") + seq_len(n) - 1L,
      report_date = as.Date("2024-01-03") + seq_len(n) - 1L
    )
  })
  population <- tibble::tibble(
    region = regions,
    n_positive = c(40, 35, 25),
    pop_total = c(4000, 3500, 2500),
    seq_rate = c(0.5, 0.5, 0.5),
    sequence_cost = c(9, 5, 1)
  )
  surv_design(
    sequences, ~region,
    population[c("region", "seq_rate")], population
  )
}

# Design with one region per element of `n_positive`, 10 sequences in each,
# `n_variant` of them of the lineage "Variant" and the others of
# `other_lineage`. `costs` adds a per-sequence cost column named "cost".
allocation_design <- function(n_positive,
                              n_variant = rep(3L, length(n_positive)),
                              other_lineage = "Background", costs = NULL) {
  regions <- LETTERS[seq_along(n_positive)]
  sequences <- purrr::map2_dfr(regions, n_variant, function(region, y) {
    tibble::tibble(
      region = region,
      lineage = c(rep("Variant", y), rep(other_lineage, 10L - y)),
      collection_date = as.Date("2024-01-01")
    )
  })
  population <- tibble::tibble(region = regions, n_positive = n_positive,
                               seq_rate = 0.5)
  if (!is.null(costs)) population$cost <- costs
  surv_design(sequences, ~ region, population[c("region", "seq_rate")],
              population, date_reported = NULL)
}

# Every allocation of `total` sequences to `H` strata with at least `min_n`
# in each, one allocation per row.
every_allocation <- function(total, H, min_n) {
  if (H == 1L) return(matrix(as.integer(total), 1L, 1L))
  out <- lapply(min_n:(total - (H - 1L) * min_n), function(first) {
    rest <- every_allocation(total - first, H - 1L, min_n)
    cbind(as.integer(first), rest, deparse.level = 0)
  })
  do.call(rbind, out)
}

# Criteria of the three objectives, computed without the package code.
mse_by_hand <- function(pi_h, p_h, n) {
  a <- pi_h^2 * p_h * (1 - p_h)
  if (any(n == 0 & a > 0)) return(Inf)
  sum(ifelse(n == 0, 0, a / n))
}
imbalance_by_hand <- function(pi_h, n) sum((n / sum(n) - pi_h)^2)
detection_by_hand <- function(pi_h, p, n) sum(pi_h * (1 - (1 - p)^n))


# ---- Rounding the targets to integers ----

# Real-valued targets under a minimum per stratum, computed without the
# package code: n_h = max(min_n, scale * target_h), with the scale found by
# bisection so that the n_h sum to the total.
bounded_targets <- function(target, total, min_n) {
  excess <- function(scale) sum(pmax(min_n, scale * target)) - total
  if (excess(0) >= 0) return(rep(min_n, length(target)))
  hi <- 1
  while (excess(hi) < 0) hi <- hi * 2
  lo <- 0
  for (i in seq_len(200)) {
    mid <- (lo + hi) / 2
    if (excess(mid) < 0) lo <- mid else hi <- mid
  }
  pmax(min_n, hi * target)
}

test_that("rounding keeps total and minimum in examples worked by hand", {
  # strata 2 and 3 are below the minimum of 2 and are held there; the
  # other 6 units go to stratum 1
  expect_identical(.integerize_allocation(c(8, 1, 1), 10L, 2L),
                   c(6L, 2L, 2L))
  # stratum 1 is below the minimum of 5; sharing the other 95 units gives
  # 95 * 5.2 / 99 = 4.99 to stratum 2, which is then held at 5 as well
  expect_identical(.integerize_allocation(c(1, 5.2, 93.8), 100L, 5L),
                   c(5L, 5L, 90L))
  # no minimum: 3, 3, 3 after rounding down, and the unit left goes to the
  # largest fractional part
  expect_identical(.integerize_allocation(c(3.3, 3.3, 3.4), 10L),
                   c(3L, 3L, 4L))
  # two units left after rounding down to 10, 0, 0, 0, 0: one to the
  # fractional part 0.6, one to the first of the four tied at 0.35
  expect_identical(
    .integerize_allocation(c(10.6, 0.35, 0.35, 0.35, 0.35), 12L),
    c(11L, 1L, 0L, 0L, 0L)
  )
  # 1, 2, 1 after rounding down, and the unit left goes to one of the two
  # fractional parts of 0.5: to stratum 2, which has the larger target
  expect_identical(.integerize_allocation(c(1.5, 2.5, 1), 5L, 0L),
                   c(1L, 3L, 1L))
  expect_identical(.proportional_allocation(c(0.3, 0.5, 0.2), 5L),
                   c(1L, 3L, 1L))
  # only the proportions of the targets matter
  expect_identical(.integerize_allocation(c(1, 1, 2), 8L), c(2L, 2L, 4L))
  expect_identical(.integerize_allocation(c(0, 1, 3), 8L), c(0L, 2L, 6L))
  # the total is exactly the minimum in every stratum
  expect_identical(.integerize_allocation(c(5, 1, 1), 6L, 2L),
                   c(2L, 2L, 2L))
  # targets that are all zero are shared equally
  expect_identical(.integerize_allocation(c(0, 0, 0), 7L, 1L),
                   c(3L, 2L, 2L))
})

test_that("rounding rejects targets and totals it cannot allocate", {
  expect_error(.integerize_allocation(c(1, NA, 2), 10L), "finite")
  expect_error(.integerize_allocation(c(1, Inf, 2), 10L), "finite")
  expect_error(.integerize_allocation(c(1, -1, 2), 10L), "negative")
  expect_error(.integerize_allocation(c(1, 1, 2), 5L, 2L), "minimum")
})

test_that("rounding keeps total, minimum and targets over a random grid", {
  withr::local_seed(2024)
  n_cases <- 600L
  ok_type <- ok_sum <- ok_min <- ok_same <- ok_near <- logical(n_cases)
  ok_free <- rep(NA, n_cases)
  for (i in seq_len(n_cases)) {
    H <- sample(2:8, 1L)
    min_n <- sample(0:4, 1L)
    total <- H * min_n + sample(1:60, 1L)
    target <- switch(sample(3L, 1L),
                     stats::runif(H),
                     stats::rexp(H)^3,
                     round(stats::runif(H, 0, 5)))
    if (sum(target) == 0) target[1] <- 1
    n <- .integerize_allocation(target, total, min_n)
    ok_type[i] <- is.integer(n) && length(n) == H
    ok_sum[i] <- sum(n) == total
    ok_min[i] <- all(n >= min_n)
    ok_same[i] <- identical(.integerize_allocation(target, total, min_n), n)
    # within one unit of the target under the minimum
    ok_near[i] <- all(abs(n - bounded_targets(target, total, min_n)) <
                        1 + 1e-8)
    # and of the plain target when no stratum is below the minimum
    scaled <- target / sum(target) * total
    if (all(scaled >= min_n)) {
      ok_free[i] <- all(abs(n - scaled) < 1 + 1e-8)
    }
  }
  expect_true(all(ok_type))
  expect_true(all(ok_sum))
  expect_true(all(ok_min))
  expect_true(all(ok_same))
  expect_true(all(ok_near))
  # the grid has cases with and without a stratum below the minimum
  expect_gt(sum(!is.na(ok_free)), 50)
  expect_gt(sum(is.na(ok_free)), 50)
  expect_true(all(ok_free, na.rm = TRUE))
})

test_that("every objective allocates exactly the capacity when it is small", {
  n_calls <- 0L
  bad <- character()
  for (seed in 1:20) {
    sim <- surv_simulate(n_regions = 5, n_weeks = 10, seed = seed)
    d <- surv_design(sim$sequences, ~ region,
                     sim$population[c("region", "seq_rate")], sim$population)
    for (cap in c(10, 11, 12, 15, 20)) {
      for (obj in c("min_mse", "max_detection", "min_imbalance")) {
        a <- surv_optimize_allocation(d, obj, total_capacity = cap,
                                      min_per_stratum = 2L)
        n <- a$allocation$n_allocated
        again <- surv_optimize_allocation(d, obj, total_capacity = cap,
                                          min_per_stratum = 2L)
        n_calls <- n_calls + 1L
        if (!(is.integer(n) && sum(n) == cap && all(n >= 2L) &&
              isTRUE(all.equal(a$allocation$proportion, n / cap)) &&
              identical(again$allocation, a$allocation))) {
          bad <- c(bad, sprintf("seed %d, %s, capacity %d: %s", seed, obj,
                                cap, paste(n, collapse = " ")))
        }
      }
    }
  }
  expect_equal(n_calls, 300L)
  expect_identical(bad, character())
})


# ---- Exact objectives ----

test_that("every objective is the best allocation found by enumeration", {
  # Random shares, stratum proportions, prevalences and costs; 2 to 4
  # strata; a minimum of 0 to 2; no budget or a budget between the cost of
  # the cheapest and of the dearest allocation. The solver must reach the
  # best value of its criterion among all integer allocations that meet the
  # minimum and the budget.
  withr::local_seed(4242)
  objectives <- c("min_mse", "min_imbalance", "max_detection")
  n_cases <- 600L
  bad <- character()
  kind <- data.frame(objective = rep(objectives, length.out = n_cases),
                     budget = NA_character_, minimum = NA_character_,
                     method = NA_character_)
  for (i in seq_len(n_cases)) {
    objective <- kind$objective[i]
    H <- sample(2:4, 1L)
    min_n <- sample(0:2, 1L)
    total <- H * min_n + sample(1:8, 1L)
    # with no minimum, min_mse needs a sequence in every stratum for a
    # finite variance
    if (objective == "min_mse" && min_n == 0L) total <- max(total, H)
    pi_h <- stats::rexp(H)
    pi_h <- pi_h / sum(pi_h)
    p_h <- stats::runif(H, 0.05, 0.95)
    p <- sample(c(0.01, 0.1, 0.5, 0.9), 1L)
    costs <- round(stats::runif(H, 0.5, 5), 1)
    floor_n <- if (objective == "min_mse") max(min_n, 1L) else min_n
    cheapest <- floor_n * sum(costs) + (total - H * floor_n) * min(costs)
    dearest <- min_n * sum(costs) + (total - H * min_n) * max(costs)
    budget <- if (stats::runif(1L) < 0.3) {
      NULL
    } else {
      round(cheapest + stats::runif(1L) * (dearest - cheapest), 1)
    }

    value_of <- function(n) {
      switch(objective,
             min_mse = mse_by_hand(pi_h, p_h, n),
             min_imbalance = imbalance_by_hand(pi_h, n),
             max_detection = detection_by_hand(pi_h, p, n))
    }
    best_of <- function(every, limit) {
      if (!is.null(limit)) {
        every <- every[drop(every %*% costs) <= limit + 1e-9, , drop = FALSE]
      }
      values <- apply(every, 1, value_of)
      if (objective == "max_detection") max(values) else min(values)
    }
    solve <- function(limit) {
      switch(objective,
             min_mse = .solve_min_mse(pi_h, p_h, costs, total, min_n, limit),
             min_imbalance = .solve_min_imbalance(pi_h, costs, total, min_n,
                                                  limit),
             max_detection = .solve_max_detection(pi_h, p, total, min_n,
                                                  costs, limit))
    }
    same <- function(a, b) a == b || abs(a - b) <= 1e-12 * max(1, abs(b))

    every <- every_allocation(total, H, min_n)
    best <- best_of(every, budget)
    best_free <- best_of(every, NULL)
    best_no_minimum <- best_of(every_allocation(total, H, 0L), NULL)
    out <- solve(budget)
    n <- out$n
    ok <- is.integer(n) && sum(n) == total && all(n >= min_n) &&
      (is.null(budget) || sum(costs * n) <= budget + 1e-9) &&
      same(value_of(n), best) &&
      same(out$diagnostics$objective_value, value_of(n))

    # Which constraints change the best value, and which method was used
    kind$minimum[i] <- if (min_n == 0L) {
      "none"
    } else if (same(best_free, best_no_minimum)) {
      "not binding"
    } else {
      "binding"
    }
    if (is.null(budget)) {
      kind$budget[i] <- "none"
      ok <- ok && identical(out$diagnostics$method, "exact_marginal")
    } else {
      kind$budget[i] <- if (same(best, best_free)) "not binding" else "binding"
      free <- solve(NULL)$n
      expected_method <- if (sum(costs * free) <= budget + 1e-9) {
        "exact_marginal_budget_nonbinding"
      } else {
        "exact_pareto_dynamic_programme"
      }
      ok <- ok && identical(out$diagnostics$method, expected_method)
    }
    kind$method[i] <- out$diagnostics$method
    if (!ok) {
      bad <- c(bad, sprintf(
        "%s, pi %s, p_h %s, p %g, costs %s, min %d, total %d, budget %s: %s",
        objective, paste(signif(pi_h, 3), collapse = " "),
        paste(signif(p_h, 3), collapse = " "), p,
        paste(costs, collapse = " "), min_n, total, format(budget),
        paste(n, collapse = " ")
      ))
    }
  }
  expect_identical(bad, character())

  # Every objective met each kind of case several times.
  for (obj in objectives) {
    k <- kind[kind$objective == obj, ]
    expect_gt(sum(k$budget == "none" & k$minimum == "binding"), 3)
    expect_gt(sum(k$budget == "none" & k$minimum == "not binding"), 5)
    expect_gt(sum(k$budget == "binding"), 20)
    expect_gt(sum(k$budget == "not binding"), 5)
    expect_gt(sum(k$budget == "binding" & k$minimum == "binding"), 2)
    expect_gt(sum(k$method == "exact_pareto_dynamic_programme"), 20)
    expect_gt(sum(k$method == "exact_marginal_budget_nonbinding"), 5)
  }
})

test_that("min_imbalance with a binding minimum is the integer minimum", {
  # Shares 0.6, 0.3, 0.05, 0.05, 20 sequences, at least 3 each. Strata 3
  # and 4 get the minimum. Rescaling the other two in proportion to their
  # shares would give 9, 5 (imbalance 0.045); the minimum, 0.04, is at
  # 10, 4.
  d <- allocation_design(c(60000, 30000, 5000, 5000))
  a <- surv_optimize_allocation(d, "min_imbalance", total_capacity = 20,
                                min_per_stratum = 3L)
  expect_identical(a$allocation$n_allocated, c(10L, 4L, 3L, 3L))
  expect_equal(a$diagnostics$objective_value, 0.04)
  every <- every_allocation(20L, 4L, 3L)
  values <- apply(every, 1, imbalance_by_hand,
                  pi_h = c(0.6, 0.3, 0.05, 0.05))
  expect_equal(min(values), 0.04)
  expect_equal(a$diagnostics$method, "exact_marginal")
})

test_that("marginal ties that differ by rounding error follow the tie rule", {
  # Shares 4/6, 1/6, 1/6 and 4 sequences with no minimum. The first two
  # sequences go to stratum 1. From 2, 0, 0 the third lowers the imbalance
  # by the same amount in each of the three strata, so all three are tied
  # and it goes to stratum 1; these increments are equal in exact
  # arithmetic and differ by about 2e-16 in floating point. From 3, 0, 0
  # the fourth ties strata 2 and 3 and goes to stratum 2. 2, 1, 1 has the
  # same imbalance as 3, 1, 0.
  pi_h <- c(4, 1, 1) / 6
  expect_identical(.solve_min_imbalance(pi_h, rep(1, 3), 4L, 0L)$n,
                   c(3L, 1L, 0L))
  expect_equal(imbalance_by_hand(pi_h, c(3, 1, 0)),
               imbalance_by_hand(pi_h, c(2, 1, 1)))
  d <- allocation_design(c(4, 1, 1))
  a <- surv_optimize_allocation(d, "min_imbalance", total_capacity = 4,
                                min_per_stratum = 0L)
  expect_identical(a$allocation$n_allocated, c(3L, 1L, 0L))
  # Shares proportional to 2, 6, 3, 9, 7, 3, 6 and 66 sequences: the last
  # sequence ties strata 3, 4 and 6 and goes to stratum 3, the first of
  # them; giving it to stratum 4 instead has the same imbalance. The
  # increments of this tie are equal in floating point; computed as a
  # difference of squares of the criterion, they differ by about 2e-19.
  pi7 <- c(2, 6, 3, 9, 7, 3, 6) / 36
  expect_identical(.solve_min_imbalance(pi7, rep(1, 7), 66L, 0L)$n,
                   c(4L, 11L, 6L, 16L, 13L, 5L, 11L))
  expect_equal(imbalance_by_hand(pi7, c(4, 11, 6, 16, 13, 5, 11)),
               imbalance_by_hand(pi7, c(4, 11, 5, 17, 13, 5, 11)))

  # min_mse: equal shares and shares of the lineage of 0.8, 0.2 and 0.2
  # give terms a_h = pi_h^2 * p_h * (1 - p_h) that are equal in exact
  # arithmetic and differ by about 3e-18 in floating point, so the first
  # stratum takes the tie.
  p_h <- c(0.8, 0.2, 0.2)
  a_h <- rep(1 / 3, 3)^2 * p_h * (1 - p_h)
  expect_equal(a_h[1], a_h[2])
  expect_gt(diff(range(a_h)), 0)
  expect_identical(
    .solve_min_mse(rep(1 / 3, 3), p_h, rep(1, 3), 4L, 1L)$n,
    c(2L, 1L, 1L)
  )
})

test_that("min_mse is the integer minimum of the target lineage's variance", {
  d <- make_allocation_optimization_design()
  pi_h <- c(0.4, 0.35, 0.25)
  # smoothed shares (y + 0.5) / (n + 1) of "Variant": 14, 7 and 2 of 20
  p_h <- c(14.5, 7.5, 2.5) / 21
  expect_equal(.estimate_stratum_prevalence(d, "Variant"), p_h)
  every <- every_allocation(12L, 3L, 1L)
  values <- apply(every, 1, mse_by_hand, pi_h = pi_h, p_h = p_h)
  a <- surv_optimize_allocation(d, "min_mse", total_capacity = 12,
                                min_per_stratum = 1L,
                                target_lineage = "Variant")
  expect_equal(mse_by_hand(pi_h, p_h, a$allocation$n_allocated), min(values))
  expect_equal(a$diagnostics$objective_value, min(values))

  # The default lineage is the most frequent one, here "Background".
  b <- surv_optimize_allocation(d, "min_mse", total_capacity = 12,
                                min_per_stratum = 1L)
  expect_identical(
    b$allocation,
    surv_optimize_allocation(d, "min_mse", total_capacity = 12,
                             min_per_stratum = 1L,
                             target_lineage = "Background")$allocation
  )
  # a lineage that is not in the data is an error for every objective
  for (objective in c("min_mse", "max_detection", "min_imbalance")) {
    expect_error(
      surv_optimize_allocation(d, objective, total_capacity = 12,
                               target_lineage = "XBB.1.5"),
      "not observed"
    )
  }
})

test_that("the default lineage of min_mse is not \"Other\"", {
  # "Other" is the most frequent lineage in every region
  d <- allocation_design(c(50, 30, 20), n_variant = c(4L, 2L, 1L),
                         other_lineage = "Other")
  expect_identical(.resolve_allocation_lineage(d, NULL), "Variant")
  expect_identical(
    surv_optimize_allocation(d, "min_mse", total_capacity = 30)$allocation,
    surv_optimize_allocation(d, "min_mse", total_capacity = 30,
                             target_lineage = "Variant")$allocation
  )
})

test_that("a stratum without sequences gets the smoothed overall share", {
  three <- allocation_design(c(50, 30, 20), n_variant = c(4L, 2L, 1L))
  population <- tibble::tibble(region = c("A", "B", "C", "D"),
                               n_positive = c(50, 30, 20, 10), seq_rate = 0.5)
  d <- surv_design(three$data[c("region", "lineage", "collection_date")],
                   ~ region, population[c("region", "seq_rate")], population,
                   date_reported = NULL)
  # 4, 2 and 1 of 10 sequences in regions A to C; 7 of all 30 sequences
  expect_equal(.estimate_stratum_prevalence(d, "Variant"),
               c(4.5 / 11, 2.5 / 11, 1.5 / 11, 7.5 / 31))
})

test_that("sequences with a missing lineage are left out of the shares", {
  # Region A has 3 sequences, 2 of "Variant" and 1 with a missing lineage;
  # region B has 2, 1 of "Variant"; region C has 1, with a missing lineage.
  # The shares are (2 + 0.5) / (2 + 1) and (1 + 0.5) / (2 + 1), and region C
  # has no sequence with a lineage, so it gets the share over all four
  # sequences that have one, (3 + 0.5) / (4 + 1).
  sequences <- tibble::tibble(
    region = c("A", "A", "A", "B", "B", "C"),
    lineage = c("Variant", "Variant", NA, "Variant", "Background", NA),
    collection_date = as.Date("2024-01-01")
  )
  population <- tibble::tibble(region = c("A", "B", "C"),
                               n_positive = c(50, 30, 20), seq_rate = 0.5)
  d <- surv_design(sequences, ~ region, population[c("region", "seq_rate")],
                   population, date_reported = NULL)
  expect_equal(.estimate_stratum_prevalence(d, "Variant"),
               c(2.5 / 3, 1.5 / 3, 3.5 / 5))

  # Two strata with the same counts of known lineages get the same share
  # and, with equal population sizes, the same number of sequences.
  two <- tibble::tibble(
    region = c("A", "A", "A", "B", "B"),
    lineage = c("Variant", NA, "Background", "Variant", "Background"),
    collection_date = as.Date("2024-01-01")
  )
  pop_two <- tibble::tibble(region = c("A", "B"), n_positive = c(1, 1),
                            seq_rate = 0.5)
  d2 <- surv_design(two, ~ region, pop_two[c("region", "seq_rate")], pop_two,
                    date_reported = NULL)
  expect_equal(.estimate_stratum_prevalence(d2, "Variant"), c(0.5, 0.5))
  a <- surv_optimize_allocation(d2, "min_mse", total_capacity = 6,
                                target_lineage = "Variant")
  expect_identical(a$allocation$n_allocated, c(3L, 3L))
  expect_equal(a$diagnostics$objective_value, 2 * (0.5^2 * 0.5 * 0.5) / 3)
  comp <- surv_compare_allocations(d2, total_capacity = 6,
                                   target_lineage = "Variant")
  expect_true(all(is.finite(comp$total_mse)))
})

test_that("min_mse gives nothing to a stratum with a share of zero", {
  # Shares 0.5, 0 and 0.5 with no minimum: the middle stratum adds nothing
  # to the variance, so it gets no sequences and the variance stays finite.
  expect_identical(
    .solve_min_mse(c(0.5, 0, 0.5), rep(0.5, 3), rep(1, 3), 10L, 0L)$n,
    c(5L, 0L, 5L)
  )
  d <- allocation_design(c(50, 0, 50))
  a <- surv_optimize_allocation(d, "min_mse", total_capacity = 10,
                                min_per_stratum = 0L,
                                target_lineage = "Variant")
  expect_identical(a$allocation$n_allocated, c(5L, 0L, 5L))
  expect_true(is.finite(a$diagnostics$objective_value))
})


# ---- Proportional allocation and min_imbalance near their targets ----

test_that("min_imbalance with no minimum is within one unit of its targets", {
  td <- make_test_data()
  d <- surv_design(td$sequences, ~ region,
                   td$population[c("region", "seq_rate")], td$population)
  pi_h <- c(0.5, 0.3, 0.2)
  for (cap in c(7, 23, 101, 257, 1001)) {
    n_imb <- surv_optimize_allocation(
      d, "min_imbalance", total_capacity = cap, min_per_stratum = 0L
    )$allocation$n_allocated
    expect_true(all(abs(n_imb - pi_h * cap) < 1))
  }
  # targets 5.5, 3.3, 2.2: 5, 3, 2 after rounding down, and the unit left
  # goes to the fractional part 0.5
  n_11 <- surv_optimize_allocation(
    d, "min_imbalance", total_capacity = 11, min_per_stratum = 0L
  )$allocation$n_allocated
  expect_identical(n_11, c(6L, 3L, 2L))
  # targets 8.5, 5.1, 3.4: 8, 5, 3 after rounding down, and the unit left
  # goes to the fractional part 0.5, not to 0.4
  n_17 <- surv_optimize_allocation(
    d, "min_imbalance", total_capacity = 17, min_per_stratum = 0L
  )$allocation$n_allocated
  expect_identical(n_17, c(9L, 5L, 3L))
  # five strata with targets 10.6, 0.35, 0.35, 0.35, 0.35: the second unit
  # left after rounding down goes to a small stratum, since a twelfth
  # sequence in stratum 1 would put it 1.4 above its target
  sim <- surv_simulate(n_regions = 5, n_weeks = 6, seed = 8)
  pop <- sim$population
  pop$n_positive <- c(10600, 350, 350, 350, 350)
  d5 <- surv_design(sim$sequences, ~ region, pop[c("region", "seq_rate")],
                    pop)
  n_12 <- surv_optimize_allocation(
    d5, "min_imbalance", total_capacity = 12, min_per_stratum = 0L
  )$allocation$n_allocated
  expect_identical(n_12, c(11L, 1L, 0L, 0L, 0L))
  expect_identical(.proportional_allocation(.allocation_population_shares(
    d5$strata_info), 12L), c(11L, 1L, 0L, 0L, 0L))
})


# ---- Detection objective ----

# Every allocation of `total` sequences to three strata with at least
# `min_n` in each, one allocation per row.
all_allocations <- function(total, min_n) {
  grid <- expand.grid(n1 = min_n:total, n2 = min_n:total)
  grid$n3 <- total - grid$n1 - grid$n2
  as.matrix(grid[grid$n3 >= min_n, ])
}

test_that("max_detection is the best allocation found by enumeration", {
  shares <- list(c(0.5, 0.3, 0.2), rep(1 / 3, 3), c(0.9, 0.09, 0.01),
                 c(0.6, 0.4, 0), c(0.2, 0.2, 0.6))
  n_cases <- 0L
  bad <- character()
  for (pi_h in shares) {
    for (p in c(0, 0.01, 0.1, 0.5, 0.9, 1)) {
      for (min_n in 0:2) {
        for (total in max(1L, 3L * min_n):12L) {
          n <- .solve_max_detection(pi_h, p, total, min_n)$n
          every <- all_allocations(total, min_n)
          best <- max(apply(every, 1, detection_by_hand, pi_h = pi_h, p = p))
          n_cases <- n_cases + 1L
          if (!(is.integer(n) && sum(n) == total && all(n >= min_n) &&
                abs(detection_by_hand(pi_h, p, n) - best) < 1e-12)) {
            bad <- c(bad, sprintf("pi %s, p %g, min %d, total %d: %s",
                                  paste(pi_h, collapse = " "), p, min_n,
                                  total, paste(n, collapse = " ")))
          }
        }
      }
    }
  }
  expect_gt(n_cases, 800L)
  expect_identical(bad, character())
})

test_that("max_detection follows the marginal gains in a hand example", {
  # shares 0.5, 0.3, 0.2 and prevalence 0.5, 10 sequences, at least 2 each.
  # From 2, 2, 2 the gains pi_h * p * (1 - p)^n_h are proportional to
  # 0.125, 0.075, 0.05 -> stratum 1; then 0.0625, 0.075, 0.05 -> stratum 2;
  # then 0.0625, 0.0375, 0.05 -> stratum 1; then 0.03125, 0.0375, 0.05 ->
  # stratum 3.
  expect_identical(.solve_max_detection(c(0.5, 0.3, 0.2), 0.5, 10L, 2L)$n,
                   c(4L, 3L, 3L))
  # equal shares: equal allocation, the units left to the first strata
  expect_identical(.solve_max_detection(rep(0.25, 4), 0.05, 10L, 0L)$n,
                   c(3L, 3L, 2L, 2L))
  # a stratum with share zero gets the minimum only
  expect_identical(.solve_max_detection(c(0.6, 0.4, 0), 0.5, 9L, 1L)$n[3],
                   1L)
  # prevalence 1 and a sequence in every stratum: no further sequence adds
  # anything, and the tied strata are filled in turn, the stratum with
  # fewer sequences first
  expect_identical(.solve_max_detection(c(0.5, 0.3, 0.2), 1, 10L, 1L)$n,
                   c(4L, 3L, 3L))
})

test_that("max_detection ties within rounding error follow the tie rule", {
  # Shares 0.6, 0.3, 0.1, prevalence 0.5, 2 sequences, no minimum. The
  # first sequence goes to stratum 1. A second one would then add
  # 0.6 * 0.5 * 0.5 = 0.15 in stratum 1 and 0.3 * 0.5 = 0.15 in stratum 2;
  # in floating point the first gain is larger by about 2e-16 on the log
  # scale. The tie goes to the stratum with fewer sequences.
  expect_gt(log(0.6) + log1p(-0.5), log(0.3))
  expect_identical(.solve_max_detection(c(0.6, 0.3, 0.1), 0.5, 2L, 0L)$n,
                   c(1L, 1L, 0L))
  d <- allocation_design(c(600, 300, 100))
  a <- surv_optimize_allocation(d, "max_detection", total_capacity = 2,
                                min_per_stratum = 0L, target_prevalence = 0.5)
  expect_identical(a$allocation$n_allocated, c(1L, 1L, 0L))
  expect_equal(a$diagnostics$objective_value, 0.45)
})

test_that("max_detection with a prevalence of zero follows the tie rule", {
  # Every gain pi_h * p * (1 - p)^n_h is 0, so every stratum is tied at
  # every step and each further sequence goes to the stratum with fewest,
  # the first of them in a tie. D is 0 for every allocation.
  pi_h <- c(0.5, 0.3, 0.2)
  out <- .solve_max_detection(pi_h, 0, 10L, 2L)
  expect_identical(out$n, c(4L, 3L, 3L))
  expect_equal(out$diagnostics$objective_value, 0)
  expect_identical(.solve_max_detection(pi_h, 0, 6L, 0L)$n, c(2L, 2L, 2L))
  d <- allocation_design(c(50, 30, 20))
  a <- surv_optimize_allocation(d, "max_detection", total_capacity = 10,
                                target_prevalence = 0)
  expect_identical(a$allocation$n_allocated, c(4L, 3L, 3L))
  expect_equal(a$diagnostics$objective_value, 0)
  # a prevalence of 1, where no sequence after the first adds anything,
  # follows the same rule
  expect_identical(.solve_max_detection(pi_h, 1, 10L, 2L)$n, c(4L, 3L, 3L))
})

test_that("surv_optimize_allocation(max_detection) maximizes detection", {
  td <- make_test_data()
  d <- surv_design(td$sequences, ~ region,
                   td$population[c("region", "seq_rate")], td$population)
  pi_h <- c(0.5, 0.3, 0.2)
  a <- surv_optimize_allocation(d, "max_detection", total_capacity = 10,
                                target_prevalence = 0.5)
  expect_identical(a$allocation$n_allocated, c(4L, 3L, 3L))
  expect_equal(a$diagnostics$method, "exact_marginal")
  expect_equal(a$diagnostics$objective_value,
               detection_by_hand(pi_h, 0.5, c(4, 3, 3)))
  for (p in c(0.02, 0.2)) {
    for (min_n in c(0L, 2L)) {
      a <- surv_optimize_allocation(d, "max_detection", total_capacity = 12,
                                    min_per_stratum = min_n,
                                    target_prevalence = p)
      n <- a$allocation$n_allocated
      best <- max(apply(all_allocations(12L, min_n), 1, detection_by_hand,
                        pi_h = pi_h, p = p))
      expect_equal(sum(n), 12)
      expect_true(all(n >= min_n))
      expect_equal(detection_by_hand(pi_h, p, n), best, tolerance = 1e-12)
    }
  }
  # the lineage observed in the data plays no part in this objective
  b <- surv_optimize_allocation(d, "max_detection", total_capacity = 60,
                                target_lineage = "XBB.1.5")
  expect_identical(
    b$allocation,
    surv_optimize_allocation(d, "max_detection", total_capacity = 60,
                             target_lineage = "BA.5")$allocation
  )
  expect_error(
    surv_optimize_allocation(d, "max_detection", total_capacity = 60,
                             target_prevalence = 1.5),
    "target_prevalence"
  )
})

test_that("detection_prob in surv_compare_allocations() follows its formula", {
  td <- make_test_data()
  d <- surv_design(td$sequences, ~ region,
                   td$population[c("region", "seq_rate")], td$population)
  comp <- surv_compare_allocations(d, total_capacity = 10,
                                   target_prevalence = 0.5)
  det <- stats::setNames(comp$detection_prob, comp$strategy)
  # equal: 4, 3, 3 -> 0.5 * 15/16 + 0.3 * 7/8 + 0.2 * 7/8
  expect_equal(det[["equal"]], 0.90625)
  # proportional: 5, 3, 2 -> 0.5 * 31/32 + 0.3 * 7/8 + 0.2 * 3/4
  expect_equal(det[["proportional"]], 0.896875)
  # max_detection: 4, 3, 3
  expect_equal(det[["max_detection"]], 0.90625)

  # at a prevalence of 1% the strategies do not have the same probability,
  # and none of them has 1 - 0.99^200, the value for a variant spread
  # evenly over all strata
  comp <- surv_compare_allocations(d, total_capacity = 200)
  det <- stats::setNames(comp$detection_prob, comp$strategy)
  expect_equal(det[["equal"]],
               detection_by_hand(c(0.5, 0.3, 0.2), 0.01, c(67, 67, 66)))
  expect_equal(det[["proportional"]],
               detection_by_hand(c(0.5, 0.3, 0.2), 0.01, c(100, 60, 40)))
  expect_gt(diff(range(comp$detection_prob)), 1e-4)
  expect_true(all(comp$detection_prob < 1 - 0.99^200))
  expect_error(
    surv_compare_allocations(d, total_capacity = 200,
                             target_prevalence = -0.1),
    "target_prevalence"
  )
  expect_error(surv_compare_allocations(d, total_capacity = 200.5),
               "total_capacity")
})

test_that("max_detection has the largest detection_prob of all strategies", {
  for (seed in 1:6) {
    sim <- surv_simulate(n_regions = 4, n_weeks = 6, seed = seed)
    d <- surv_design(sim$sequences, ~ region,
                     sim$population[c("region", "seq_rate")], sim$population)
    for (cap in c(9, 40, 200, 1000)) {
      for (p in c(0.001, 0.01, 0.1)) {
        # no minimum, so that all five strategies have the same constraints
        comp <- surv_compare_allocations(d, total_capacity = cap,
                                         target_prevalence = p,
                                         min_per_stratum = 0L)
        det <- stats::setNames(comp$detection_prob, comp$strategy)
        expect_true(all(det[["max_detection"]] >= det - 1e-12))
      }
    }
  }
  # default minimum of 2, which the other strategies meet at these capacities
  td <- make_test_data()
  d <- surv_design(td$sequences, ~ region,
                   td$population[c("region", "seq_rate")], td$population)
  for (cap in c(50, 200, 1000)) {
    comp <- surv_compare_allocations(d, total_capacity = cap)
    det <- stats::setNames(comp$detection_prob, comp$strategy)
    expect_true(all(det[["max_detection"]] >= det - 1e-12))
    expect_gt(det[["max_detection"]], det[["proportional"]])
  }
  # A strategy without a minimum can do better than max_detection with one.
  # Shares 0.98, 0.01, 0.01, 6 sequences, prevalence 0.5: max_detection
  # with at least 2 per stratum is 2, 2, 2, proportional is 6, 0, 0.
  pop <- td$population
  pop$n_positive <- c(98000, 1000, 1000)
  d_skew <- surv_design(td$sequences, ~ region, pop[c("region", "seq_rate")],
                        pop)
  comp <- surv_compare_allocations(d_skew, total_capacity = 6,
                                   target_prevalence = 0.5)
  det <- stats::setNames(comp$detection_prob, comp$strategy)
  expect_equal(det[["max_detection"]], 0.75)
  expect_equal(det[["proportional"]], 0.98 * 63 / 64)
  comp <- surv_compare_allocations(d_skew, total_capacity = 6,
                                   target_prevalence = 0.5,
                                   min_per_stratum = 0L)
  det <- stats::setNames(comp$detection_prob, comp$strategy)
  expect_equal(det[["max_detection"]], 0.98 * 63 / 64)
  expect_true(all(det[["max_detection"]] >= det - 1e-12))
})


# ---- total_mse in surv_compare_allocations() ----

test_that("total_mse is the variance for the target lineage", {
  d <- make_allocation_optimization_design()
  pi_h <- c(0.4, 0.35, 0.25)
  # 30 sequences, equal allocation 10, 10, 10
  comp <- surv_compare_allocations(d, strategies = "equal",
                                   total_capacity = 30,
                                   target_lineage = "Variant")
  p_h <- c(14.5, 7.5, 2.5) / 21
  expect_equal(comp$total_mse, sum(pi_h^2 * p_h * (1 - p_h) / 10))
  # without target_lineage: the most frequent lineage, "Background"
  comp <- surv_compare_allocations(d, strategies = "equal",
                                   total_capacity = 30)
  p_h <- c(6.5, 13.5, 18.5) / 21
  expect_equal(comp$total_mse, sum(pi_h^2 * p_h * (1 - p_h) / 10))
  # proportional with 2 sequences is 1, 1, 0: infinite variance
  comp <- surv_compare_allocations(d, strategies = "proportional",
                                   total_capacity = 2)
  expect_equal(comp$total_mse, Inf)
})

test_that("min_mse has the smallest total_mse for the lineage it is given", {
  # five regions, 300 sequences, no minimum, so that every strategy is an
  # allocation that min_mse considers
  sim <- surv_simulate(n_regions = 5, n_weeks = 12, seed = 3)
  d <- surv_design(sim$sequences, ~ region,
                   sim$population[c("region", "seq_rate")], sim$population)
  for (lineage in c("BA.2.86", "BA.5")) {
    comp <- surv_compare_allocations(d, total_capacity = 300,
                                     min_per_stratum = 0L,
                                     target_lineage = lineage)
    mse <- stats::setNames(comp$total_mse, comp$strategy)
    expect_true(all(mse[["min_mse"]] <= mse * (1 + 1e-12)))
    a <- surv_optimize_allocation(d, "min_mse", total_capacity = 300,
                                  min_per_stratum = 0L,
                                  target_lineage = lineage)
    expect_equal(mse[["min_mse"]], a$diagnostics$objective_value)
  }
})


# ---- Stratum shares ----

test_that("stratum shares come from n_positive, then pop_total, then equal", {
  info <- tibble::tibble(region = c("a", "b", "c"),
                         n_positive = c(10, 10, 20),
                         pop_total = c(50, 30, 20))
  expect_equal(.allocation_population_shares(info), c(0.25, 0.25, 0.5))
  expect_equal(.allocation_population_shares(info[c("region", "pop_total")]),
               c(0.5, 0.3, 0.2))
  expect_equal(.allocation_population_shares(info["region"]), rep(1 / 3, 3))
  info$n_positive[2] <- NA
  expect_error(.allocation_population_shares(info), "n_positive")
  info$n_positive <- 0
  expect_error(.allocation_population_shares(info), "n_positive")

  # The shares of the design are those of n_positive, not of pop_total.
  td <- make_test_data()
  pop <- td$population
  pop$pop_total <- c(20000, 30000, 50000)
  d <- surv_design(td$sequences, ~ region, pop[c("region", "seq_rate")], pop)
  a <- surv_optimize_allocation(d, "min_imbalance", total_capacity = 100,
                                min_per_stratum = 0L)
  expect_identical(a$allocation$n_allocated, c(50L, 30L, 20L))
})

test_that("compared strategies share the n_positive shares without pop_total", {
  td <- make_test_data()
  # n_positive is 2000, 1200, 800: shares 0.5, 0.3, 0.2
  pop <- td$population[c("region", "n_positive", "n_sequenced", "seq_rate")]
  d <- surv_design(td$sequences, ~ region, pop[c("region", "seq_rate")], pop)
  pi_h <- c(0.5, 0.3, 0.2)
  comp <- surv_compare_allocations(d, total_capacity = 100,
                                   min_per_stratum = 0L)
  imb <- stats::setNames(comp$imbalance, comp$strategy)
  det <- stats::setNames(comp$detection_prob, comp$strategy)
  # proportional and min_imbalance are both 50, 30, 20
  expect_equal(imb[["proportional"]], 0)
  expect_equal(imb[["min_imbalance"]], 0)
  expect_equal(det[["proportional"]], det[["min_imbalance"]])
  expect_equal(det[["proportional"]],
               detection_by_hand(pi_h, 0.01, c(50, 30, 20)))
  # equal is 34, 33, 33
  expect_equal(imb[["equal"]], sum((c(34, 33, 33) / 100 - pi_h)^2))
  expect_identical(
    surv_optimize_allocation(d, "min_imbalance", total_capacity = 100,
                             min_per_stratum = 0L)$allocation$n_allocated,
    c(50L, 30L, 20L)
  )
})

test_that("shares are equal when the population has no size column", {
  td <- make_test_data()
  pop <- td$population[c("region", "seq_rate")]
  d <- surv_design(td$sequences, ~ region, pop, pop)
  for (obj in c("min_imbalance", "max_detection")) {
    a <- surv_optimize_allocation(d, obj, total_capacity = 100)
    expect_identical(a$allocation$n_allocated, c(34L, 33L, 33L))
  }
  comp <- surv_compare_allocations(d, total_capacity = 100)
  imb <- stats::setNames(comp$imbalance, comp$strategy)
  expect_equal(imb[["proportional"]], imb[["equal"]])
  expect_equal(imb[["min_imbalance"]], imb[["equal"]])
})


# ---- Costs and budget ----

test_that("budget is enforced for every optimization objective", {
  d <- make_allocation_optimization_design()
  for (objective in c("min_mse", "max_detection", "min_imbalance")) {
    expect_no_warning(
      allocation <- surv_optimize_allocation(
        d,
        objective,
        total_capacity = 10,
        budget = 38,
        min_per_stratum = 1,
        target_lineage = "Variant",
        target_prevalence = 0.05,
        cost_col = "sequence_cost"
      )
    )
    expect_equal(sum(allocation$allocation$n_allocated), 10)
    expect_true(all(allocation$allocation$n_allocated >= 1))
    expect_equal(allocation$allocation$per_sequence_cost, c(9, 5, 1))
    expect_equal(allocation$allocation$allocated_cost,
                 c(9, 5, 1) * allocation$allocation$n_allocated)
    expect_lte(sum(allocation$allocation$allocated_cost), 38 + 1e-10)
    expect_equal(
      allocation$constraints$realised_cost,
      sum(allocation$allocation$allocated_cost)
    )
    expect_equal(allocation$constraints$budget, 38)
    expect_equal(allocation$constraints$cost_col, "sequence_cost")
  }
})

test_that("budgeted solvers equal exhaustive integer optima", {
  d <- make_allocation_optimization_design()
  grid <- expand.grid(n_A = 1:8, n_B = 1:8, n_C = 1:8)
  grid <- grid[
    rowSums(grid) == 10 &
      drop(as.matrix(grid) %*% c(9, 5, 1)) <= 38,
    ,
    drop = FALSE
  ]
  candidate_n <- as.matrix(grid)
  pi_h <- .allocation_population_shares(d$strata_info)
  p_h <- .estimate_stratum_prevalence(d, "Variant")

  mse <- surv_optimize_allocation(
    d, "min_mse", 10, budget = 38, min_per_stratum = 1,
    target_lineage = "Variant", cost_col = "sequence_cost"
  )
  returned_mse <- .compute_allocation_mse(
    pi_h, p_h, mse$allocation$n_allocated
  )
  exhaustive_mse <- apply(candidate_n, 1, function(n) {
    .compute_allocation_mse(pi_h, p_h, n)
  })
  expect_equal(returned_mse, min(exhaustive_mse), tolerance = 1e-14)
  expect_equal(mse$diagnostics$method, "exact_pareto_dynamic_programme")

  imbalance <- surv_optimize_allocation(
    d, "min_imbalance", 10, budget = 38, min_per_stratum = 1,
    target_lineage = "Variant", cost_col = "sequence_cost"
  )
  returned_imbalance <- sum((imbalance$allocation$n_allocated / 10 - pi_h)^2)
  exhaustive_imbalance <- apply(candidate_n, 1, function(n) {
    sum((n / 10 - pi_h)^2)
  })
  expect_equal(
    returned_imbalance, min(exhaustive_imbalance), tolerance = 1e-14
  )

  detection <- surv_optimize_allocation(
    d, "max_detection", 10, budget = 38, min_per_stratum = 1,
    target_prevalence = 0.05, cost_col = "sequence_cost"
  )
  returned_detection <- detection_by_hand(
    pi_h, 0.05, detection$allocation$n_allocated
  )
  exhaustive_detection <- apply(candidate_n, 1, detection_by_hand,
                                pi_h = pi_h, p = 0.05)
  expect_equal(
    returned_detection, max(exhaustive_detection), tolerance = 1e-14
  )
  expect_equal(
    detection$diagnostics$objective_value,
    returned_detection,
    tolerance = 1e-14
  )
})

test_that("a binding budget keeps an allocation with an infinite variance", {
  # Shares 0.5, 0.3, 0.2 and costs of 100, 1 and 1. Of the allocations of
  # 10 sequences with no minimum, those within a budget of 50 all leave
  # stratum A, which has a positive share, without a sequence, so each of
  # them has an infinite variance. The search returns one of them, as the
  # search without a budget does for such an allocation.
  d <- allocation_design(c(50, 30, 20), costs = c(100, 1, 1))
  a <- surv_optimize_allocation(d, "min_mse", total_capacity = 10,
                                min_per_stratum = 0L, budget = 50,
                                cost_col = "cost")
  n <- a$allocation$n_allocated
  expect_identical(n[1], 0L)
  expect_equal(sum(n), 10)
  expect_lte(sum(a$allocation$allocated_cost), 50)
  expect_equal(a$diagnostics$objective_value, Inf)
  expect_equal(a$diagnostics$method, "exact_pareto_dynamic_programme")
  # the search without a budget also returns an infinite variance
  free <- surv_optimize_allocation(d, "min_mse", total_capacity = 2,
                                   min_per_stratum = 0L)
  expect_equal(free$diagnostics$objective_value, Inf)
  expect_equal(free$diagnostics$method, "exact_marginal")
  # the other two objectives, whose criteria are finite here
  expect_identical(
    surv_optimize_allocation(d, "min_imbalance", total_capacity = 10,
                             min_per_stratum = 0L, budget = 50,
                             cost_col = "cost")$allocation$n_allocated,
    c(0L, 5L, 5L)
  )
  expect_identical(
    surv_optimize_allocation(d, "max_detection", total_capacity = 10,
                             min_per_stratum = 0L, budget = 50,
                             cost_col = "cost")$allocation$n_allocated,
    c(0L, 10L, 0L)
  )
  # a budget with room for one sequence in stratum A gives a finite variance
  wider <- surv_optimize_allocation(d, "min_mse", total_capacity = 10,
                                    min_per_stratum = 0L, budget = 120,
                                    cost_col = "cost")
  expect_identical(wider$allocation$n_allocated, c(1L, 5L, 4L))
  expect_true(is.finite(wider$diagnostics$objective_value))
  # surv_compare_allocations() runs on the same inputs
  comp <- surv_compare_allocations(d, total_capacity = 10,
                                   min_per_stratum = 0L, budget = 50,
                                   cost_col = "cost")
  expect_equal(comp$total_mse[comp$strategy == "min_mse"], Inf)
  # a budget below the cheapest allocation is still an error
  expect_error(
    surv_optimize_allocation(d, "min_mse", total_capacity = 10,
                             min_per_stratum = 0L, budget = 9,
                             cost_col = "cost"),
    "infeasible"
  )
})

test_that("equal and proportional apply neither the minimum nor the budget", {
  # Shares 0.5, 0.3, 0.2, costs of 3, 1 and 2, 10 sequences and a budget of
  # 18. Equal allocation is 4, 3, 3 at a cost of 21 and proportional is
  # 5, 3, 2 at 22; both give every stratum at least the minimum of 2, so
  # the budget is the only constraint they break, and both have a smaller
  # total_mse than "min_mse", which keeps to the budget.
  d <- allocation_design(c(50, 30, 20), costs = c(3, 1, 2))
  n_equal <- .equal_allocation(3L, 10L)
  n_prop <- .proportional_allocation(c(0.5, 0.3, 0.2), 10L)
  expect_identical(n_equal, c(4L, 3L, 3L))
  expect_identical(n_prop, c(5L, 3L, 2L))
  expect_true(all(n_equal >= 2L) && all(n_prop >= 2L))
  expect_equal(sum(n_equal * c(3, 1, 2)), 21)
  expect_equal(sum(n_prop * c(3, 1, 2)), 22)
  comp <- surv_compare_allocations(d, total_capacity = 10, budget = 18,
                                   cost_col = "cost")
  mse <- stats::setNames(comp$total_mse, comp$strategy)
  expect_lt(mse[["equal"]], mse[["min_mse"]])
  expect_lt(mse[["proportional"]], mse[["min_mse"]])
  a <- surv_optimize_allocation(d, "min_mse", total_capacity = 10,
                                budget = 18, cost_col = "cost")
  expect_lte(a$constraints$realised_cost, 18)
  expect_true(all(a$allocation$n_allocated >= 2L))
})

test_that("infeasible or invalid cost constraints fail explicitly", {
  d <- make_allocation_optimization_design()
  expect_error(
    surv_optimize_allocation(
      d, "min_mse", total_capacity = 10, budget = 21,
      min_per_stratum = 1, cost_col = "sequence_cost"
    ),
    "infeasible"
  )
  expect_error(
    surv_optimize_allocation(
      d, "min_mse", total_capacity = 10, budget = 100,
      cost_col = "missing_cost"
    ),
    "not found"
  )
  expect_error(
    surv_optimize_allocation(
      d, "min_mse", total_capacity = 10, cost_col = "missing_cost"
    ),
    "not found"
  )
  expect_error(
    surv_optimize_allocation(d, "min_mse", total_capacity = 10, budget = 9),
    "infeasible"
  )

  bad <- d
  bad$strata_info$sequence_cost[2] <- -1
  expect_error(
    surv_optimize_allocation(
      bad, "min_mse", total_capacity = 10, budget = 100,
      cost_col = "sequence_cost"
    ),
    "strictly positive"
  )
  bad$strata_info$sequence_cost[2] <- 0
  expect_error(
    surv_optimize_allocation(bad, "min_mse", total_capacity = 10,
                             cost_col = "sequence_cost"),
    "strictly positive"
  )
  bad$strata_info$sequence_cost[2] <- NA
  expect_error(
    surv_optimize_allocation(bad, "max_detection", total_capacity = 10,
                             cost_col = "sequence_cost"),
    "strictly positive"
  )
})

test_that("a non-binding budget preserves the unbudgeted optimum", {
  d <- make_allocation_optimization_design()
  unbudgeted <- surv_optimize_allocation(
    d, "min_mse", total_capacity = 20,
    min_per_stratum = 1, target_lineage = "Variant",
    cost_col = "sequence_cost"
  )
  budgeted <- surv_optimize_allocation(
    d, "min_mse", total_capacity = 20, budget = 1000,
    min_per_stratum = 1, target_lineage = "Variant",
    cost_col = "sequence_cost"
  )
  expect_equal(
    budgeted$allocation$n_allocated,
    unbudgeted$allocation$n_allocated
  )
  expect_equal(
    budgeted$diagnostics$method,
    "exact_marginal_budget_nonbinding"
  )
  expect_equal(unbudgeted$diagnostics$method, "exact_marginal")
})

test_that("costs change the allocation only through the budget", {
  d <- make_allocation_optimization_design()
  for (objective in c("min_mse", "max_detection", "min_imbalance")) {
    plain <- surv_optimize_allocation(d, objective, total_capacity = 30)
    costed <- surv_optimize_allocation(d, objective, total_capacity = 30,
                                       cost_col = "sequence_cost")
    expect_identical(costed$allocation$n_allocated,
                     plain$allocation$n_allocated)
    expect_identical(names(plain$allocation),
                     c("region", "n_allocated", "proportion"))
    expect_identical(names(costed$allocation),
                     c("region", "n_allocated", "proportion",
                       "per_sequence_cost", "allocated_cost"))
    expect_null(plain$constraints$budget)
    expect_equal(plain$constraints$realised_cost, 30)
  }
  # a budget without cost_col counts one unit per sequence
  a <- surv_optimize_allocation(d, "min_mse", total_capacity = 30,
                                budget = 30)
  expect_equal(a$allocation$per_sequence_cost, c(1, 1, 1))
  expect_equal(a$diagnostics$method, "exact_marginal_budget_nonbinding")
  expect_error(
    surv_optimize_allocation(d, "min_mse", total_capacity = 30,
                             budget = -1),
    "budget"
  )
})

test_that("the allocation plot labels the strata without the costs", {
  d <- make_allocation_optimization_design()
  a <- surv_optimize_allocation(d, "min_mse", total_capacity = 10,
                                budget = 38, min_per_stratum = 1,
                                cost_col = "sequence_cost")
  p <- surv_plot_allocation(a)
  expect_setequal(as.character(p$data$label), c("A", "B", "C"))
})
