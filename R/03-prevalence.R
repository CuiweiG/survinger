# ============================================================
# Design-weighted lineage prevalence estimation
# ============================================================

#' Estimate lineage prevalence with design weights
#'
#' Estimates the prevalence of a specified pathogen lineage over time,
#' correcting for unequal sequencing rates across strata.
#'
#' @param design A `surv_design` object.
#' @param lineage Character. Target lineage name.
#' @param time Character. Time aggregation: `"epiweek"`, `"month"`,
#'   `"date"`, or a column name. Default `"epiweek"`.
#' @param method Character. Estimation method: `"hajek"` (default),
#'   `"horvitz_thompson"`, or `"poststratified"`.
#' @param conf_level Numeric. Confidence level. Default 0.95.
#' @param min_obs Integer. Minimum observations per time period.
#'   Default 5.
#'
#' @details
#' Each sequence is weighted by the inverse of the sequencing rate of its
#' stratum, `w`. `"horvitz_thompson"` and `"hajek"` return the same point
#' estimate, `sum(w * y) / sum(w)`, where `y` is 1 for a sequence of the
#' target lineage and 0 otherwise.
#'
#' `"poststratified"` combines the proportions of the target lineage in the
#' strata with the shares of the strata in the population, `pi_h`, taken
#' from the `pop_total` column of the population data or, if there is none,
#' from `n_positive`; without either column the shares are equal. The
#' shares are taken over the strata that have sequences in the period. If a
#' stratum with sequences in other periods has none in this one, the
#' estimate covers the observed strata only, the row is flagged
#' `"missing_strata"` and a warning is given. Strata with no sequences in
#' the design at all, such as those removed by [surv_filter()], are left out
#' of the shares without a flag. The population column must not have
#' missing, infinite or negative values, must not sum to zero and must not
#' be zero for a stratum with sequences.
#'
#' For `se`, `"horvitz_thompson"` applies the finite population correction,
#' `1 - sequencing rate`, in each stratum; `"hajek"` and `"poststratified"`
#' do not. Under all three methods, a stratum with a single sequence in a
#' period contributes no variance.
#'
#' `ci_lower` and `ci_upper` are Wilson score intervals computed from the
#' prevalence and the Kish effective sample size, `effective_n`:
#' `sum(w)^2 / sum(w^2)` for `"horvitz_thompson"` and `"hajek"`, and
#' `1 / sum(pi_h^2 / n_h)` for `"poststratified"`, where `n_h` is the number
#' of sequences from stratum `h` in the period. The intervals do not use
#' `se`, and they can be too narrow when the lineage is concentrated in
#' strata with low sequencing rates.
#'
#' A sequence whose time value is missing, for example one without a
#' collection date, cannot be assigned to a period. It is left out of every
#' period, and a warning gives the number of such sequences. When no
#' sequence has a time value, `estimates` has no rows.
#'
#' A sequence whose lineage is missing cannot be counted for or against a
#' lineage: it is left out as well, so that `n_obs` does not count it, and a
#' second warning gives the number of such sequences among those with a
#' time value. When no sequence has a lineage, `estimates` has no rows.
#'
#' @return A `surv_prevalence` object. Its `estimates` tibble has one row
#'   per period, with columns `time`, `lineage`, `n_obs`, `n_target`,
#'   `prevalence`, `se`, `ci_lower`, `ci_upper`, `effective_n` and `flag`.
#'   `flag` is `"ok"`, `"insufficient_obs"` when the period has fewer than
#'   `min_obs` sequences (the estimates are then `NA`), or, for
#'   `"poststratified"`, `"missing_strata"` when a stratum with sequences in
#'   other periods has none in this one.
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' prev <- surv_lineage_prevalence(d, "BA.2.86")
#' print(prev)
#'
#' @export
surv_lineage_prevalence <- function(design,
                                    lineage,
                                    time = "epiweek",
                                    method = c("hajek", "horvitz_thompson",
                                               "poststratified"),
                                    conf_level = 0.95,
                                    min_obs = 5L) {
  .assert_surv_design(design)
  checkmate::assert_string(lineage)
  method <- match.arg(method)
  checkmate::assert_number(conf_level, lower = 0.5, upper = 0.999)
  checkmate::assert_count(min_obs, positive = TRUE)

  pop_col <- if (method == "poststratified") .ps_pop_column(design$strata_info)
  pop_problem <- .ps_pop_problem(design$strata_info, pop_col)
  if (!is.null(pop_problem)) {
    cli::cli_abort(c(
      pop_problem,
      "i" = paste("Method {.val poststratified} takes the population shares",
                  "of the strata from it.")
    ))
  }

  # Validate lineage exists, suggest closest match if not
  available_lineages <- unique(design$data[[design$col_lineage]])
  available_lineages <- available_lineages[!is.na(available_lineages)]
  if (length(available_lineages) > 0L && !lineage %in% available_lineages) {
    distances <- utils::adist(lineage, available_lineages)[1, ]
    closest <- available_lineages[which.min(distances)]
    avail_str <- paste(utils::head(sort(available_lineages), 10), collapse = ", ")
    cli::cli_warn(c(
      "Lineage {.val {lineage}} not found in data.",
      "i" = "Available lineages: {avail_str}",
      "i" = "Did you mean {.val {closest}}?"
    ))
  }

  dat <- .map_weights_to_obs(design)
  resolved <- .resolve_time_column(dat, time, design$col_date_collected)
  time_col <- resolved$col
  dat <- .drop_missing_time(resolved$data, time_col)
  dat <- .drop_missing_lineage(dat, design$col_lineage)

  dat$.is_target <- as.integer(dat[[design$col_lineage]] == lineage)
  z_alpha <- stats::qnorm(1 - (1 - conf_level) / 2)

  # Strata a post-stratified period can miss: those with sequences somewhere
  # in the design, which have a positive size when sizes are used (checked
  # above).
  expected <- NULL
  if (method == "poststratified") {
    expected <- dplyr::semi_join(design$strata_info[design$strata_vars],
                                 dat[design$strata_vars],
                                 by = design$strata_vars)
  }

  time_vals <- sort(unique(dat[[time_col]]))

  estimates <- purrr::map_dfr(time_vals, function(t) {
    d <- dat[dat[[time_col]] == t, , drop = FALSE]
    if (nrow(d) < min_obs) {
      return(tibble::tibble(
        time = t, lineage = lineage, n_obs = nrow(d),
        n_target = sum(d$.is_target), prevalence = NA_real_,
        se = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
        effective_n = NA_real_, flag = "insufficient_obs"
      ))
    }

    result <- switch(method,
      "horvitz_thompson" = .ht_estimator(d, design$strata_vars),
      "hajek"            = .hajek_estimator(d, design$strata_vars),
      "poststratified"   = .ps_estimator(d, design$strata_vars,
                                         design$strata_info, expected)
    )

    tibble::tibble(
      time = t, lineage = lineage, n_obs = nrow(d),
      n_target = sum(d$.is_target),
      prevalence = result$estimate, se = result$se,
      ci_lower = .wilson_ci(result$estimate, result$effective_n, z_alpha, "lower"),
      ci_upper = .wilson_ci(result$estimate, result$effective_n, z_alpha, "upper"),
      effective_n = result$effective_n,
      flag = if (isTRUE(result$missing_strata)) "missing_strata" else "ok"
    )
  })
  if (length(time_vals) == 0L) estimates <- .no_estimates(time_vals)

  flagged <- estimates[["flag"]] %in% "missing_strata"
  gaps <- as.character(estimates[["time"]][flagged])
  if (length(gaps) > 0L) {
    shown <- paste(utils::head(gaps, 5L), collapse = ", ")
    if (length(gaps) > 5L) {
      shown <- paste0(shown, " and ", length(gaps) - 5L, " more")
    }
    cli::cli_warn(c(
      paste("{length(gaps)} period{?s} ha{?s/ve} no sequences from at least",
            "one stratum: {shown}."),
      "i" = paste("{cli::qty(length(gaps))}In {?this/these} period{?s}, the",
                  "post-stratified shares are taken over the observed strata",
                  "only.")
    ))
  }

  new_surv_prevalence(estimates, design, method, lineage, conf_level, time)
}


#' Compute naive (unweighted) lineage prevalence
#'
#' Simple proportion without design correction. Useful as baseline.
#' Sequences whose time value or lineage is missing are left out as in
#' [surv_lineage_prevalence()], with the same warnings; when none has a time
#' value, or none has a lineage, `estimates` has no rows.
#'
#' @param design A `surv_design` object.
#' @param lineage Character. Target lineage.
#' @param time Character. Time aggregation. Default `"epiweek"`.
#' @param conf_level Numeric. Default 0.95.
#'
#' @return A `surv_prevalence` object with `method = "naive"`.
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' naive <- surv_naive_prevalence(d, "BA.2.86")
#'
#' @export
surv_naive_prevalence <- function(design, lineage, time = "epiweek",
                                  conf_level = 0.95) {
  .assert_surv_design(design)
  checkmate::assert_string(lineage)

  available_lineages <- unique(design$data[[design$col_lineage]])
  available_lineages <- available_lineages[!is.na(available_lineages)]
  if (length(available_lineages) > 0L && !lineage %in% available_lineages) {
    distances <- utils::adist(lineage, available_lineages)[1, ]
    closest <- available_lineages[which.min(distances)]
    avail_str <- paste(utils::head(sort(available_lineages), 10), collapse = ", ")
    cli::cli_warn(c(
      "Lineage {.val {lineage}} not found in data.",
      "i" = "Available lineages: {avail_str}",
      "i" = "Did you mean {.val {closest}}?"
    ))
  }

  dat <- design$data
  resolved <- .resolve_time_column(dat, time, design$col_date_collected)
  time_col <- resolved$col
  dat <- .drop_missing_time(resolved$data, time_col)
  lin_col <- design$col_lineage
  dat <- .drop_missing_lineage(dat, lin_col)

  z_alpha <- stats::qnorm(1 - (1 - conf_level) / 2)
  time_vals <- sort(unique(dat[[time_col]]))

  estimates <- purrr::map_dfr(time_vals, function(t) {
    d <- dat[dat[[time_col]] == t, , drop = FALSE]
    n <- nrow(d)
    n_t <- sum(d[[lin_col]] == lineage)
    p <- n_t / max(n, 1L)
    se_val <- sqrt(p * (1 - p) / max(n, 1L))
    tibble::tibble(
      time = t, lineage = lineage, n_obs = n, n_target = n_t,
      prevalence = p, se = se_val,
      ci_lower = .wilson_ci(p, n, z_alpha, "lower"),
      ci_upper = .wilson_ci(p, n, z_alpha, "upper"),
      effective_n = as.double(n), flag = "ok"
    )
  })
  if (length(time_vals) == 0L) estimates <- .no_estimates(time_vals)

  new_surv_prevalence(estimates, design, "naive", lineage, conf_level, time)
}


# The estimates when no record has a time value, or none has a lineage, so
# that there is no period: purrr::map_dfr() then returns a table without
# columns. `time` keeps the type of the time values.
#' @keywords internal
.no_estimates <- function(time_vals) {
  tibble::tibble(
    time = time_vals[0], lineage = character(0), n_obs = integer(0),
    n_target = integer(0), prevalence = numeric(0), se = numeric(0),
    ci_lower = numeric(0), ci_upper = numeric(0),
    effective_n = numeric(0), flag = character(0)
  )
}


# ---- Internal estimators ----

#' @keywords internal
.ht_estimator <- function(d, strata_vars) {
  w <- d$weight
  y <- d$.is_target
  estimate <- sum(w * y) / sum(w)
  se <- .stratified_var_ht(d, strata_vars, y, w, estimate)
  eff_n <- .kish_eff_n(w)
  list(estimate = estimate, se = se, effective_n = eff_n)
}

#' @keywords internal
.hajek_estimator <- function(d, strata_vars) {
  w <- d$weight
  y <- d$.is_target
  denom <- sum(w)
  estimate <- sum(w * y) / denom
  residuals <- w * (y - estimate) / denom
  se <- .stratified_var_lin(d, strata_vars, residuals)
  eff_n <- .kish_eff_n(w)
  list(estimate = estimate, se = se, effective_n = eff_n)
}

#' @keywords internal
.ps_estimator <- function(d, strata_vars, strata_info,
                          expected = strata_info[strata_vars]) {
  stratum_prev <- d |>
    dplyr::group_by(dplyr::across(dplyr::all_of(strata_vars))) |>
    dplyr::summarise(
      n_h = dplyr::n(), y_h = sum(.data$.is_target),
      p_h = .data$y_h / .data$n_h, .groups = "drop"
    )

  pop_col <- .ps_pop_column(strata_info)

  if (!is.null(pop_col)) {
    stratum_prev <- dplyr::left_join(
      stratum_prev,
      strata_info[c(strata_vars, pop_col)],
      by = strata_vars
    )
    # Shares over the strata observed in this period, so that they sum to 1
    total_pop <- sum(stratum_prev[[pop_col]], na.rm = TRUE)
    stratum_prev$pi_h <- stratum_prev[[pop_col]] / total_pop
  } else {
    stratum_prev$pi_h <- 1 / nrow(stratum_prev)
  }

  estimate <- sum(stratum_prev$pi_h * stratum_prev$p_h)
  var_est <- sum(
    stratum_prev$pi_h^2 *
    stratum_prev$p_h * (1 - stratum_prev$p_h) /
    pmax(stratum_prev$n_h - 1, 1)
  )
  se <- sqrt(var_est)
  eff_n <- 1 / sum(stratum_prev$pi_h^2 / stratum_prev$n_h)
  missing_strata <- nrow(dplyr::anti_join(expected, stratum_prev[strata_vars],
                                          by = strata_vars)) > 0L
  list(estimate = estimate, se = se, effective_n = eff_n,
       missing_strata = missing_strata)
}

#' @keywords internal
.ps_pop_column <- function(strata_info) {
  if ("pop_total" %in% names(strata_info)) "pop_total"
  else if ("n_positive" %in% names(strata_info)) "n_positive"
  else NULL
}

#' @keywords internal
.ps_pop_problem <- function(strata_info, pop_col) {
  if (is.null(pop_col)) return(NULL)
  pop <- strata_info[[pop_col]]
  if (!(all(is.finite(pop)) && all(pop >= 0) && sum(pop) > 0)) {
    return(paste0("Population column {.field ", pop_col, "} has missing, ",
                  "infinite or negative values or sums to zero."))
  }
  # a stratum of size zero has no share, so its sequences cannot be used
  n_empty <- sum(pop == 0 & strata_info$n_sequenced_obs > 0)
  if (n_empty > 0L) {
    return(paste0("Population column {.field ", pop_col, "} is zero for ",
                  n_empty, if (n_empty == 1L) " stratum that has" else
                    " strata that have", " sequences."))
  }
  NULL
}


# ---- Variance helpers ----

#' @keywords internal
.stratified_var_ht <- function(d, strata_vars, y, w, estimate) {
  d$.y <- y
  d$.w <- w
  vc <- d |>
    dplyr::group_by(dplyr::across(dplyr::all_of(strata_vars))) |>
    dplyr::summarise(
      n_h = dplyr::n(),
      f_h = 1 / mean(.data$.w),
      s2_h = if (dplyr::n() > 1L) stats::var(.data$.w * .data$.y) else 0,
      .groups = "drop"
    ) |>
    dplyr::mutate(v_h = .data$n_h * (1 - .data$f_h) * .data$s2_h)
  sqrt(sum(vc$v_h)) / sum(w)
}

#' @keywords internal
.stratified_var_lin <- function(d, strata_vars, residuals) {
  d$.resid <- residuals
  ve <- d |>
    dplyr::group_by(dplyr::across(dplyr::all_of(strata_vars))) |>
    dplyr::summarise(
      n_h = dplyr::n(),
      v_h = .data$n_h / pmax(.data$n_h - 1, 1) *
            sum((.data$.resid - mean(.data$.resid))^2),
      .groups = "drop"
    )
  sqrt(sum(ve$v_h))
}


# ---- Wilson confidence interval ----

#' Wilson score interval for a proportion
#'
#' Provides valid coverage even at p-hat = 0 or 1, unlike Wald.
#' Reference: Wilson (1927) JASA; Agresti & Coull (1998) TAS.
#'
#' @param p Estimated proportion.
#' @param n Effective sample size.
#' @param z Critical value (e.g., qnorm(0.975) for 95% CI).
#' @param side Character: "lower" or "upper".
#' @return Scalar bound, clamped to 0--1.
#' @keywords internal
.wilson_ci <- function(p, n, z, side = c("lower", "upper")) {
  side <- match.arg(side)
  if (is.na(p) || is.na(n) || n <= 0) return(NA_real_)
  denom <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denom
  margin <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denom
  if (side == "lower") {
    return(max(0, center - margin))
  } else {
    return(min(1, center + margin))
  }
}
