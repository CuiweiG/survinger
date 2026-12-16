# ============================================================
# Sequencing resource allocation optimization
# ============================================================

#' Optimize sequencing allocation across strata
#'
#' Divides a fixed total sequencing capacity among the strata of a design
#' according to one of three objectives, optionally within a cost budget.
#'
#' @param design A `surv_design` object.
#' @param objective Character. One of `"min_mse"`, `"max_detection"`,
#'   or `"min_imbalance"`. See Details.
#' @param total_capacity Integer. Total sequences available. Every
#'   allocation uses exactly this number.
#' @param budget Numeric or `NULL`. Largest total cost of the allocation,
#'   `sum(c_h * n_h)`, where `c_h` is the cost of one sequence in stratum
#'   `h`, taken from `cost_col`, or 1 without `cost_col`. Default `NULL`:
#'   no budget.
#' @param min_per_stratum Integer. Minimum per stratum. Default 2.
#' @param target_lineage Character or `NULL`. Lineage whose share in each
#'   stratum gives the stratum variances for `"min_mse"`. `NULL` (default)
#'   takes the most frequent lineage of the design data other than
#'   `"Other"`. A lineage that is not in the design data is an error. Not
#'   used by the other objectives.
#' @param target_prevalence Numeric between 0 and 1. For
#'   `"max_detection"`: prevalence of the variant among the sequences of
#'   the stratum in which it is present. Default 0.01.
#' @param cost_col Character or `NULL`. Column of the population data with
#'   the cost of one sequence in each stratum. The costs must be finite and
#'   positive. They change the allocation only through `budget`.
#'
#' @details
#' In the following, `n_h` is the number of sequences allocated to stratum
#' `h`, `N` is `total_capacity`, and `pi_h` is the share of stratum `h`,
#' taken from the `n_positive` column of the population data or, if there
#' is none, from `pop_total`; without either column the shares are equal.
#' These shares are the stratum weights of the share of a lineage among
#' positive cases, which is the quantity that the default `"hajek"`
#' estimator of [surv_lineage_prevalence()] estimates. The
#' `"poststratified"` estimator of [surv_lineage_prevalence()] takes its
#' shares in the other order, from `pop_total` first and from `n_positive`
#' only if there is no `pop_total`. When the population data have both
#' columns and they are not proportional, the allocation and the
#' post-stratified estimate therefore use different shares. For every
#' objective the `n_h` are integers of at least `min_per_stratum` that sum
#' to `N`.
#'
#' `"min_mse"` minimizes
#'
#' `V(n) = sum(pi_h^2 * p_h * (1 - p_h) / n_h)`,
#'
#' the variance of the stratified estimate of the share of
#' `target_lineage` when stratum `h` has `n_h` sequences. `p_h` is
#' `(y_h + 0.5) / (m_h + 1)`, where `m_h` is the number of sequences of
#' stratum `h` in the design data whose lineage is not missing and `y_h`
#' the number of them of `target_lineage`; sequences with a missing lineage
#' are left out. A stratum without such a sequence gets the same smoothed
#' share computed over all sequences with a lineage. A stratum with a
#' positive share and no sequences makes `V` infinite. `"min_imbalance"`
#' minimizes `sum((n_h / N - pi_h)^2)`.
#'
#' Both are found by marginal allocation: every stratum first gets
#' `min_per_stratum` sequences, and the remaining sequences are assigned
#' one at a time to the stratum in which one more sequence lowers the
#' criterion most, the first such stratum in a tie. Decreases that are
#' equal except for rounding error count as tied. The decrease from one
#' more sequence in a stratum does not grow as its `n_h` grows, so the
#' result has the smallest value of the criterion of all integer
#' allocations with this total and this minimum.
#'
#' `"max_detection"` maximizes the probability of sequencing at least one
#' copy of a variant under this model: the variant is present in one
#' stratum only; that stratum is `h` with probability `pi_h`; and each
#' sequence from that stratum is of the variant with probability
#' `p = target_prevalence`, independently of the others. The probability of
#' at least one copy among the allocated sequences is then
#'
#' `D(n) = sum(pi_h * (1 - (1 - p)^n_h))`.
#'
#' Every stratum first gets `min_per_stratum` sequences. The remaining
#' sequences are assigned one at a time to the stratum with the largest
#' gain in `D`, which is `pi_h * p * (1 - p)^n_h`; ties go to the stratum
#' with fewer sequences and then to the one that comes first in the design.
#' The gains are compared on the log scale, and two of them count as tied
#' when their logarithms differ by less than `1e-12` times the larger of 1
#' and the absolute value of the largest logarithm, so that gains that are
#' equal except for rounding error are tied. Because the gain of a stratum
#' does not increase as its `n_h` grows, the result has the largest `D` of
#' all integer allocations with this total and this minimum. The lineages
#' observed in the data are not used. The model is one of a variant
#' confined to a single stratum: for a variant with the same prevalence `p`
#' in every stratum the probability is `1 - (1 - p)^sum(n_h)`, which does
#' not depend on the allocation.
#'
#' Costs change the allocation only through `budget`. With a budget, the
#' result is the allocation with the best value of the criterion among
#' those that cost at most `budget`. If the allocation found without a
#' budget costs no more than `budget`, it is returned. Otherwise a dynamic
#' programming search over the strata finds the best allocation within the
#' budget: for each number of sequences given to the strata so far, it
#' keeps the partial allocations that no partial allocation of the same or
#' lower cost beats on the criterion. Its run time grows with
#' `total_capacity` and, for the same number of sequences above the
#' per-stratum minimum, with the number of strata; it also depends on the costs
#' and on how tightly the budget binds: as a rough guide, a search takes
#' seconds for about a hundred sequences and can take minutes for several
#' hundred. The tie rules above do not apply to this search. It is an error
#' if every allocation of `N` sequences with at least `min_per_stratum` in
#' each stratum costs more than `budget`.
#'
#' @return A `surv_allocation` object. Its `allocation` tibble has the
#'   stratification variables, `n_allocated` and `proportion`, and, when
#'   `cost_col` or `budget` is given, `per_sequence_cost` and
#'   `allocated_cost`. `diagnostics$method` is `"exact_marginal"` without a
#'   budget, `"exact_marginal_budget_nonbinding"` when the allocation found
#'   without a budget is within it, and `"exact_pareto_dynamic_program"`
#'   when the search within the budget was used; `diagnostics$objective_value`
#'   is the value of `V`, of the imbalance or of `D`. `constraints` holds
#'   `budget`, `min_per_stratum`, `cost_col` and `realized_cost`, the total
#'   cost `sum(c_h * n_h)`.
#'
#' @examples
#' sim <- surv_simulate(n_regions = 4, n_weeks = 10, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' a <- surv_optimize_allocation(d, "min_mse", total_capacity = 500)
#' print(a)
#'
#' @export
surv_optimize_allocation <- function(design,
                                     objective = c("min_mse",
                                                   "max_detection",
                                                   "min_imbalance"),
                                     total_capacity,
                                     budget = NULL,
                                     min_per_stratum = 2L,
                                     target_lineage = NULL,
                                     target_prevalence = 0.01,
                                     cost_col = NULL) {
  .assert_surv_design(design)
  objective <- match.arg(objective)
  checkmate::assert_count(total_capacity, positive = TRUE)
  checkmate::assert_count(min_per_stratum)
  if (!is.null(budget)) {
    checkmate::assert_number(budget, lower = 0, finite = TRUE)
  }
  checkmate::assert_string(cost_col, null.ok = TRUE)
  checkmate::assert_string(target_lineage, null.ok = TRUE)

  H <- design$n_strata
  info <- design$strata_info
  strata_vars <- design$strata_vars

  if (total_capacity < H * min_per_stratum) {
    cli::cli_abort(
      "Total capacity ({total_capacity}) < strata ({H}) x min_per_stratum ({min_per_stratum})."
    )
  }
  if (objective == "max_detection") {
    checkmate::assert_number(target_prevalence, lower = 0, upper = 1)
  }

  pi_h <- .allocation_population_shares(info)
  resolved_lineage <- .resolve_allocation_lineage(design, target_lineage)
  c_h <- .allocation_costs(info, cost_col)
  .assert_budget_feasible(c_h, total_capacity, min_per_stratum, budget)

  alloc <- switch(objective,
    "min_mse" = .solve_min_mse(
      pi_h, .estimate_stratum_prevalence(design, resolved_lineage), c_h,
      total_capacity, min_per_stratum, budget
    ),
    "max_detection" = .solve_max_detection(
      pi_h, target_prevalence, total_capacity, min_per_stratum, c_h, budget
    ),
    "min_imbalance" = .solve_min_imbalance(
      pi_h, c_h, total_capacity, min_per_stratum, budget
    )
  )

  realized_cost <- sum(c_h * alloc$n)
  tolerance <- sqrt(.Machine$double.eps) * max(1, realized_cost)
  if (sum(alloc$n) != total_capacity || any(alloc$n < min_per_stratum) ||
      (!is.null(budget) && realized_cost > budget + tolerance)) {
    cli::cli_abort("The allocation solver returned an infeasible solution.")
  }

  alloc_tbl <- info[strata_vars]
  alloc_tbl$n_allocated <- alloc$n
  alloc_tbl$proportion <- alloc$n / total_capacity
  if (!is.null(cost_col) || !is.null(budget)) {
    alloc_tbl$per_sequence_cost <- c_h
    alloc_tbl$allocated_cost <- c_h * alloc$n
  }

  new_surv_allocation(
    allocation = alloc_tbl,
    objective = objective,
    total_capacity = total_capacity,
    constraints = list(
      budget = budget,
      min_per_stratum = min_per_stratum,
      cost_col = cost_col,
      realized_cost = realized_cost
    ),
    diagnostics = alloc$diagnostics
  )
}


#' Compare multiple allocation strategies
#'
#' Allocates the same total capacity under each strategy and gives three
#' criteria for each allocation.
#'
#' @param design A `surv_design` object.
#' @param strategies Character vector. Default includes all built-in:
#'   `"equal"`, `"proportional"` and the three objectives of
#'   [surv_optimize_allocation()]. `"equal"` and `"proportional"` ignore
#'   `min_per_stratum` and `budget`.
#' @param total_capacity Integer. Total sequences.
#' @param target_prevalence Numeric between 0 and 1. Prevalence of the
#'   variant among the sequences of the stratum in which it is present,
#'   used for `detection_prob` and for the `"max_detection"` strategy.
#'   Default 0.01.
#' @param ... Passed to [surv_optimize_allocation()]. A `target_lineage`
#'   given here is also the lineage of `total_mse`. A `min_per_stratum` or
#'   `budget` given here applies to the three objectives only, not to
#'   `"equal"` and `"proportional"`.
#'
#' @details
#' `"equal"` gives every stratum the same number of sequences.
#' `"proportional"` rounds the targets `pi_h * total_capacity` by largest
#' remainders: each target is rounded down, and the sequences left over go,
#' one each, to the strata with the largest fractional parts; ties go to
#' the larger target and then to the stratum that comes first in the
#' design. Each stratum is therefore within one sequence of its target.
#' Neither strategy applies a minimum per stratum or a budget. The other
#' strategies are the objectives of [surv_optimize_allocation()], called
#' with the arguments in `...`. All strategies and all columns use the same
#' shares `pi_h` as [surv_optimize_allocation()]: from the `n_positive`
#' column of the population data, else from `pop_total`, else equal shares.
#' The `"poststratified"` estimator of [surv_lineage_prevalence()] takes
#' `pop_total` first and `n_positive` only if there is no `pop_total`, so
#' when the population data have both columns and they are not
#' proportional, its shares differ from those used here.
#'
#' With `n_h` the number of sequences allocated to stratum `h`:
#'
#' * `total_mse` is `V(n) = sum(pi_h^2 * p_h * (1 - p_h) / n_h)`, the
#'   criterion of `"min_mse"`, with the smoothed shares `p_h` of
#'   `target_lineage` described in [surv_optimize_allocation()]; the
#'   lineage is the `target_lineage` given in `...`, else the most frequent
#'   lineage other than `"Other"`. It is `Inf` when a stratum with a
#'   positive share gets no sequences.
#' * `detection_prob` is `D(n) = sum(pi_h * (1 - (1 - p)^n_h))` with
#'   `p = target_prevalence`: the probability of sequencing at least one
#'   copy of a variant that is present in one stratum only, which is `h`
#'   with probability `pi_h`, at prevalence `p` among the sequences of that
#'   stratum.
#' * `imbalance` is `sum((n_h / sum(n_h) - pi_h)^2)`, the criterion of
#'   `"min_imbalance"`.
#'
#' `"min_mse"` has the smallest `total_mse`, `"max_detection"` the largest
#' `detection_prob` and `"min_imbalance"` the smallest `imbalance` of all
#' allocations that give every stratum at least `min_per_stratum`
#' sequences (2 unless set in `...`) and keep within a `budget` given in
#' `...`. `"equal"` and `"proportional"` apply no minimum and no budget, so
#' they can do better on a criterion when they give a stratum fewer
#' sequences than the minimum or cost more than the budget.
#'
#' @return A tibble with one row per strategy and the columns `strategy`,
#'   `total_mse`, `detection_prob` and `imbalance`.
#'
#' @examples
#' sim <- surv_simulate(n_regions = 4, n_weeks = 10, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' surv_compare_allocations(d, total_capacity = 200)
#'
#' @export
surv_compare_allocations <- function(design,
                                     strategies = c("equal", "proportional",
                                                    "min_mse", "max_detection",
                                                    "min_imbalance"),
                                     total_capacity,
                                     target_prevalence = 0.01,
                                     ...) {
  .assert_surv_design(design)
  checkmate::assert_count(total_capacity, positive = TRUE)
  checkmate::assert_number(target_prevalence, lower = 0, upper = 1)
  H <- design$n_strata
  info <- design$strata_info

  pi_h <- .allocation_population_shares(info)
  target_lineage <- rlang::list2(...)[["target_lineage"]]
  checkmate::assert_string(target_lineage, null.ok = TRUE)
  resolved_lineage <- .resolve_allocation_lineage(design, target_lineage)
  p_h <- .estimate_stratum_prevalence(design, resolved_lineage)

  results <- purrr::map_dfr(strategies, function(s) {
    n_alloc <- if (s == "equal") {
      .equal_allocation(H, total_capacity)
    } else if (s == "proportional") {
      .proportional_allocation(pi_h, total_capacity)
    } else {
      a <- surv_optimize_allocation(design, s, total_capacity,
                                    target_prevalence = target_prevalence, ...)
      a$allocation$n_allocated
    }
    tibble::tibble(
      strategy = s,
      total_mse = .compute_allocation_mse(pi_h, p_h, n_alloc),
      detection_prob = .allocation_detection(pi_h, target_prevalence, n_alloc),
      imbalance = sum((n_alloc / sum(n_alloc) - pi_h)^2)
    )
  })
  results
}


# ---- Exact objective solvers ----

# Marginal allocation for V(n) = sum(a_h / n_h), a_h = pi_h^2 p_h (1 - p_h):
# the reduction a_h / (n_h (n_h + 1)) from one more sequence does not grow
# with n_h, so the one-at-a-time choice is the integer minimum.
#' @keywords internal
.solve_min_mse <- function(pi_h, p_h, c_h, N, min_n, budget = NULL) {
  a_h <- pi_h^2 * p_h * (1 - p_h)
  n_unconstrained <- rep(as.integer(min_n), length(pi_h))
  remaining <- N - sum(n_unconstrained)
  for (i in seq_len(remaining)) {
    reduction <- ifelse(
      n_unconstrained > 0,
      a_h / (n_unconstrained * (n_unconstrained + 1)),
      Inf
    )
    reduction[a_h == 0 & n_unconstrained == 0] <- 0
    # ties, up to rounding error: the first stratum
    h <- which(reduction >= max(reduction) * (1 - 1e-12))[1L]
    n_unconstrained[h] <- n_unconstrained[h] + 1L
  }
  value_fun <- function(h, n) {
    if (n == 0L) {
      if (a_h[h] == 0) 0 else Inf
    } else {
      a_h[h] / n
    }
  }
  solved <- .apply_budget_if_needed(
    n_unconstrained, c_h, N, min_n, budget, value_fun,
    minimize = TRUE
  )
  list(
    n = solved$n,
    diagnostics = list(
      method = solved$method,
      objective_value = sum(vapply(
        seq_along(pi_h), function(h) value_fun(h, solved$n[h]), numeric(1)
      ))
    )
  )
}

#' @keywords internal
.solve_max_detection <- function(pi_h, target_prev, N, min_n,
                                 c_h = rep(1, length(pi_h)), budget = NULL) {
  # Maximizes D(n) = sum(pi_h * (1 - (1 - p)^n_h)) over integer n_h >= min_n
  # with sum(n_h) = N. One more sequence in stratum h adds
  # pi_h * p * (1 - p)^n_h to D, which does not increase with n_h, so
  # assigning the sequences one at a time to the largest gain is optimal.
  # The gains are compared on the log scale without the common factor p.
  H <- length(pi_h)
  n <- rep(as.integer(min_n), H)
  log_pi <- log(pi_h)
  log_q <- log1p(-target_prev)
  # with no sequences the gain is pi_h * p, also when p = 1 (log_q = -Inf);
  # with p = 0 every gain is 0, so every stratum is tied at every step
  all_tied <- target_prev == 0
  gain <- if (all_tied) {
    rep(0, H)
  } else if (min_n == 0L) {
    log_pi
  } else {
    log_pi + n * log_q
  }
  for (i in seq_len(N - sum(n))) {
    # ties, up to rounding error: the stratum with fewer sequences, then
    # the first one
    top <- max(gain)
    best <- which(gain >= top - 1e-12 * max(1, abs(top)))
    h <- best[which.min(n[best])]
    n[h] <- n[h] + 1L
    if (!all_tied) gain[h] <- log_pi[h] + n[h] * log_q
  }
  # pi_h * (1 - (1 - p)^n), written so that a small p loses no precision
  value_fun <- function(h, n_h) {
    if (n_h == 0L) 0 else -pi_h[h] * expm1(n_h * log_q)
  }
  solved <- .apply_budget_if_needed(
    n, c_h, N, min_n, budget, value_fun,
    minimize = FALSE
  )
  list(
    n = solved$n,
    diagnostics = list(
      method = solved$method,
      objective_value = .allocation_detection(pi_h, target_prev, solved$n)
    )
  )
}

# Marginal allocation for sum((n_h / N - pi_h)^2): the increase from one
# more sequence grows with n_h, so the one-at-a-time choice is the integer
# minimum.
#' @keywords internal
.solve_min_imbalance <- function(pi_h, c_h, N, min_n, budget = NULL) {
  n_unconstrained <- rep(as.integer(min_n), length(pi_h))
  remaining <- N - sum(n_unconstrained)
  for (i in seq_len(remaining)) {
    # the increase in the criterion times N^2, which is free of the
    # cancellation of a difference of squares; ties, up to rounding error,
    # go to the first stratum
    increment <- 2 * (n_unconstrained - N * pi_h) + 1
    h <- which(increment <= min(increment) + 1e-9)[1L]
    n_unconstrained[h] <- n_unconstrained[h] + 1L
  }
  value_fun <- function(h, n) (n / N - pi_h[h])^2
  solved <- .apply_budget_if_needed(
    n_unconstrained, c_h, N, min_n, budget, value_fun,
    minimize = TRUE
  )
  list(
    n = solved$n,
    diagnostics = list(
      method = solved$method,
      objective_value = sum((solved$n / N - pi_h)^2)
    )
  )
}


#' Use the allocation found without a budget when it is within the budget,
#' otherwise the dynamic programming search
#' @keywords internal
#' @noRd
.apply_budget_if_needed <- function(n_unconstrained, costs, total, min_n,
                                    budget, value_fun, minimize) {
  if (is.null(budget)) {
    return(list(n = as.integer(n_unconstrained), method = "exact_marginal"))
  }
  tolerance <- sqrt(.Machine$double.eps) * max(1, budget)
  if (sum(costs * n_unconstrained) <= budget + tolerance) {
    return(list(
      n = as.integer(n_unconstrained),
      method = "exact_marginal_budget_nonbinding"
    ))
  }
  list(
    n = .solve_budgeted_separable(
      costs, total, min_n, budget, value_fun, minimize
    ),
    method = "exact_pareto_dynamic_program"
  )
}


#' Exact integer separable optimization with a real-valued cost constraint
#'
#' At each stratum and partial sample size, only non-dominated cost--objective
#' states are retained. Dominance is valid because all future contributions
#' are additive and independent of the path used to reach a state.
#'
#' @keywords internal
#' @noRd
.solve_budgeted_separable <- function(costs, total, min_n, budget,
                                      value_fun, minimize) {
  H <- length(costs)
  states <- vector("list", total + 1L)
  states[[1L]] <- list(list(cost = 0, value = 0, n = integer()))
  budget_tolerance <- sqrt(.Machine$double.eps) * max(1, budget)

  for (h in seq_len(H)) {
    new_states <- vector("list", total + 1L)
    remaining_strata <- H - h
    previous_totals <- which(lengths(states) > 0L) - 1L
    for (previous_total in previous_totals) {
      max_n <- total - previous_total - remaining_strata * min_n
      if (max_n < min_n) next
      for (state in states[[previous_total + 1L]]) {
        for (n_h in seq.int(min_n, max_n)) {
          current_total <- previous_total + n_h
          future_n <- total - current_total
          if (remaining_strata > 0L) {
            future_cost <- min_n * sum(costs[(h + 1L):H]) +
              (future_n - remaining_strata * min_n) *
                min(costs[(h + 1L):H])
          } else {
            if (future_n != 0L) next
            future_cost <- 0
          }
          candidate_cost <- state$cost + n_h * costs[h]
          if (candidate_cost + future_cost > budget + budget_tolerance) next
          candidate <- list(
            cost = candidate_cost,
            value = state$value + value_fun(h, n_h),
            n = c(state$n, as.integer(n_h))
          )
          idx <- current_total + 1L
          new_states[[idx]][[length(new_states[[idx]]) + 1L]] <- candidate
        }
      }
    }
    new_states <- lapply(
      new_states, .prune_allocation_states, minimize = minimize
    )
    states <- new_states
  }

  final <- states[[total + 1L]]
  # surv_optimize_allocation() reaches this only through rounding:
  # .assert_budget_feasible() runs first and stops when even the cheapest
  # allocation is over the budget, the bound above adds the least cost of
  # the strata still to come, and .prune_allocation_states() always keeps
  # the cheapest state. The last set is empty only if the two ways of
  # summing the least cost round apart at a budget on the edge of the
  # tolerance. Kept as a guard.
  if (length(final) == 0L) {
    cli::cli_abort(
      "No allocation satisfies the capacity, floor, and budget constraints."
    )
  }
  values <- vapply(final, `[[`, numeric(1), "value")
  best <- if (minimize) which.min(values) else which.max(values)
  as.integer(final[[best]]$n)
}


#' Remove cost--objective states dominated by a cheaper state
#' @keywords internal
#' @noRd
.prune_allocation_states <- function(states, minimize) {
  if (length(states) <= 1L) return(states)
  costs <- vapply(states, `[[`, numeric(1), "cost")
  values <- vapply(states, `[[`, numeric(1), "value")
  order_idx <- if (minimize) {
    order(costs, values)
  } else {
    order(costs, -values)
  }
  states <- states[order_idx]
  values <- values[order_idx]
  keep <- logical(length(states))
  # The cheapest state is always kept, so that a set of states in which
  # every criterion is infinite is not emptied: such a state is as
  # extensible as any other and gives an allocation with an infinite
  # criterion, as the search without a budget does.
  keep[1L] <- TRUE
  best <- values[1L]
  for (i in seq.int(2L, length(states))) {
    improved <- if (minimize) values[i] < best else values[i] > best
    if (improved) {
      keep[i] <- TRUE
      best <- values[i]
    }
  }
  states[keep]
}


# ---- Allocation inputs and objective helpers ----

# Stratum shares pi_h for the allocation functions: from `n_positive`, else
# from `pop_total`, else equal. They are the stratum weights of the share of
# a lineage among positive cases.
#' @keywords internal
.allocation_population_shares <- function(info) {
  H <- nrow(info)
  total_col <- if ("n_positive" %in% names(info)) {
    "n_positive"
  } else if ("pop_total" %in% names(info)) {
    "pop_total"
  } else {
    NULL
  }
  if (is.null(total_col)) return(rep(1 / H, H))
  totals <- info[[total_col]]
  if (!is.numeric(totals) ||
      !(all(is.finite(totals)) && all(totals >= 0) && sum(totals) > 0)) {
    cli::cli_abort(paste(
      "Population column {.field {total_col}} has missing, infinite or",
      "negative values or sums to zero."
    ))
  }
  totals / sum(totals)
}

#' @keywords internal
.allocation_costs <- function(info, cost_col) {
  if (is.null(cost_col)) return(rep(1, nrow(info)))
  if (!cost_col %in% names(info)) {
    cli::cli_abort(
      "Cost column {.field {cost_col}} was not found in the design strata."
    )
  }
  costs <- info[[cost_col]]
  if (!is.numeric(costs) || any(!is.finite(costs)) || any(costs <= 0)) {
    cli::cli_abort(
      "Per-sequence costs must be finite, strictly positive numbers."
    )
  }
  as.numeric(costs)
}

#' @keywords internal
.assert_budget_feasible <- function(costs, total, min_n, budget) {
  if (is.null(budget)) return(invisible(TRUE))
  base_cost <- min_n * sum(costs)
  residual <- total - min_n * length(costs)
  minimum_cost <- base_cost + residual * min(costs)
  tolerance <- sqrt(.Machine$double.eps) * max(1, budget)
  if (minimum_cost > budget + tolerance) {
    cli::cli_abort(c(
      "The requested exact capacity is infeasible under {.arg budget}.",
      "i" = paste("The least-cost allocation satisfying the stratum floors",
                  "costs {format(minimum_cost, digits = 8)}.")
    ))
  }
  invisible(TRUE)
}

#' @keywords internal
.resolve_allocation_lineage <- function(design, target_lineage) {
  observed <- design$data[[design$col_lineage]]
  if (!is.null(target_lineage)) {
    if (!target_lineage %in% observed) {
      cli::cli_abort(paste(
        "Target lineage {.val {target_lineage}} was not observed in the",
        "design data."
      ))
    }
    return(target_lineage)
  }
  counts <- sort(table(observed), decreasing = TRUE)
  candidates <- names(counts)[
    !grepl("^other$", names(counts), ignore.case = TRUE)
  ]
  if (length(candidates) == 0L) names(counts)[1L] else candidates[1L]
}

#' Smoothed share of a lineage by stratum, (y + 0.5) / (n + 1)
#' @keywords internal
#' @noRd
.estimate_stratum_prevalence <- function(design, target_lineage) {
  lin_col <- design$col_lineage
  strata_vars <- design$strata_vars
  dat <- design$data
  if (is.null(target_lineage)) {
    target_lineage <- .resolve_allocation_lineage(design, NULL)
  }

  # Sequences with a missing lineage are left out of the counts.
  prev_by_stratum <- dat |>
    dplyr::group_by(dplyr::across(dplyr::all_of(strata_vars))) |>
    dplyr::summarise(
      n_h = sum(!is.na(.data[[lin_col]])),
      y_h = sum(.data[[lin_col]] == target_lineage, na.rm = TRUE),
      p_h = (.data$y_h + 0.5) / (.data$n_h + 1),
      .groups = "drop"
    )
  global_p <- (sum(dat[[lin_col]] == target_lineage, na.rm = TRUE) + 0.5) /
    (sum(!is.na(dat[[lin_col]])) + 1)
  merged <- dplyr::left_join(
    design$strata_info[strata_vars], prev_by_stratum, by = strata_vars
  )
  # a stratum without sequences, or without one whose lineage is known,
  # gets the smoothed share computed over all sequences with a lineage
  merged$p_h[is.na(merged$n_h) | merged$n_h == 0L] <- global_p
  merged$p_h
}

# Probability of sequencing at least one copy of a variant that is present
# in one stratum only (stratum h with probability pi_h), at prevalence p
# among the sequences of that stratum.
#' @keywords internal
.allocation_detection <- function(pi_h, p, n_h) {
  sum(pi_h * (1 - (1 - p)^n_h))
}

#' @keywords internal
.compute_allocation_mse <- function(pi_h, p_h, n_h) {
  terms <- pi_h^2 * p_h * (1 - p_h)
  if (any(n_h == 0 & terms > 0)) return(Inf)
  sum(ifelse(n_h == 0, 0, terms / n_h))
}


# ---- Generic allocation helpers ----

#' @keywords internal
.equal_allocation <- function(H, N) {
  base <- rep(N %/% H, H)
  remainder <- N - sum(base)
  if (remainder > 0) base[seq_len(remainder)] <- base[seq_len(remainder)] + 1L
  as.integer(base)
}

#' @keywords internal
.proportional_allocation <- function(pi_h, N) {
  .integerize_allocation(pi_h, N, min_n = 0L)
}

# Integer allocation from real-valued targets. Only the proportions of
# `target` matter. The result sums to `total`, every element is at least
# `min_n`, and each element is within one unit of its target under the
# minimum.
#' @keywords internal
.integerize_allocation <- function(target, total, min_n = 0L) {
  H <- length(target)
  if (!all(is.finite(target))) {
    cli::cli_abort("Allocation targets must be finite.")
  }
  if (any(target < 0)) {
    cli::cli_abort("Allocation targets must not be negative.")
  }
  if (total < H * min_n) {
    cli::cli_abort(
      "Total ({total}) < strata ({H}) x minimum per stratum ({min_n})."
    )
  }

  # Targets under the minimum: a stratum below the minimum is held there
  # and the rest of the total is shared among the other strata in
  # proportion to their targets (equally if these are all zero). Holding a
  # stratum lowers the other targets, so repeat until none is below.
  held <- rep(FALSE, H)
  repeat {
    u <- rep(as.numeric(min_n), H)
    n_free <- sum(!held)
    if (n_free == 0L) break
    rest <- total - min_n * (H - n_free)
    s <- sum(target[!held])
    u[!held] <- if (s > 0) target[!held] / s * rest else rest / n_free
    below <- !held & u < min_n
    if (!any(below)) break
    held <- held | below
  }

  # Largest remainders: round down, then one unit each to the largest
  # fractional parts. A target within 1e-9 below an integer counts as that
  # integer and fractional parts are compared to 8 decimals, so that the
  # result does not depend on rounding error; ties go to the larger target,
  # then to the first stratum.
  n <- floor(u + 1e-9)
  left <- total - sum(n)
  if (left > 0) {
    frac <- round(pmax(u - n, 0), 8)
    top <- order(-frac, -target, seq_len(H))[seq_len(left)]
    n[top] <- n[top] + 1
  }
  as.integer(n)
}
