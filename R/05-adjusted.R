# ============================================================
# Combined design-weighted + delay-adjusted inference
# ============================================================

#' Combined design-weighted and delay-adjusted prevalence
#'
#' Estimates the prevalence of a lineage in each period from the sequences
#' reported by the reference date of a delay fit. Each record is weighted by
#' its design weight divided by the probability, under the fitted delay
#' distribution, that a record of its cell had been reported by that date.
#'
#' @param design A `surv_design` object with a report date column.
#' @param delay_fit A `surv_delay_fit` object. If it is stratified, its
#'   stratification variables must be columns of the design data.
#' @param lineage Character. Target lineage. Records whose lineage is
#'   missing are left out, with a warning, as in [surv_lineage_prevalence()].
#' @param time Character. Default `"epiweek"`. Records whose time value is
#'   missing are left out, with a warning that gives their number.
#' @param prevalence_method Character. Method of the `design_component`,
#'   passed to [surv_lineage_prevalence()]. Default `"hajek"`.
#' @param nowcast_method Character. Method of the `delay_component`, passed
#'   to [surv_nowcast_lineage()]. Default `"direct"`. `"em"` is deprecated:
#'   it gives a warning and the `"direct"` result.
#' @param conf_level Numeric. Default 0.95.
#' @param bootstrap_n Deprecated and ignored. No bootstrap is implemented:
#'   the standard error is always the delta-method one described in
#'   Details, which does not include the uncertainty of the fitted delay
#'   distribution. A value above 0 gives a deprecation warning. Default 0.
#'
#' @details
#' The reference date is that of `delay_fit`, `delay_fit$diagnostics$ref_date`,
#' or, for a fit without one, the last report date in the design data. Only
#' the records collected and reported on or before the reference date are
#' used, so that the data are those that were available on that date, and a
#' message gives the number of records set aside. The cut updates the
#' per-stratum counts of sequences of the design but not its sequencing
#' rates, which stay as the design computed them. It is an error if the
#' design has no report date column or if no record is left.
#'
#' The records of a period are grouped into cells by design stratum and, if
#' `delay_fit` is stratified, by delay stratum. Cell `c` has `n_c` records,
#' `y_c` of them of the target lineage, the design weight `w_c` and a
#' reporting probability `r_c`. `r_c` is the fitted delay distribution, of
#' the delay stratum of the cell if the fit is stratified, at the number of
#' days from the median collection date of the records of the period and
#' design stratum to the reference date; it is not taken below 0.01. The
#' estimate is
#'
#' `prevalence = sum(w_c * y_c / r_c) / sum(w_c * n_c / r_c)`.
#'
#' Taking `r_c` at the median collection date of the period and design
#' stratum, rather than at the collection date of each record, is an
#' approximation. In the most recent periods, where the reporting
#' probability changes quickly with the collection date, it can bias the
#' estimate slightly.
#'
#' If `r_c` is the same in every cell of a period, it cancels and the
#' estimate is the Hajek estimate of [surv_lineage_prevalence()]. With a
#' delay fit without strata, the cells of a period differ in `r_c` only
#' through their median collection dates, so the delay adjustment changes
#' the estimate little. With a stratified delay fit each delay stratum has
#' its own `r_c`: cells that report more slowly get more weight, and the
#' estimate differs from the Hajek estimate when these cells also differ in
#' the proportion of the lineage. It is an error if a stratification
#' variable of the fit is not in the design data, if a record has a missing
#' value of one, or if a stratum in the data has no fitted delay.
#'
#' `se` is the square root of the sum of two terms. The design term is
#' `p * (1 - p) * sum(w_c^2 * n_c) / sum(w_c * n_c)^2`, where
#' `p = sum(w_c * y_c) / sum(w_c * n_c)` is the estimate without delay
#' adjustment. The delay term is
#' `sum(w_c^2 * y_c * (1 - r_c) / r_c^2) / sum(w_c * n_c / r_c)^2`: the
#' binomial variance of `y_c / r_c`, as in [surv_nowcast_lineage()], for
#' the numerator, with the denominator taken as fixed. The interval is the
#' estimate plus or minus the normal quantile times `se`, cut to 0 and 1.
#' The reporting probabilities `r_c` are treated as known: `se` does not
#' include the uncertainty of the fitted delay distribution, so the
#' interval is too narrow when that uncertainty is not small.
#'
#' `prevalence_method` and `nowcast_method` change only the
#' `design_component` and `delay_component` of the result, not `estimates`.
#' Both components are computed from the records used for `estimates`, and
#' the `delay_component` as of the reference date.
#'
#' @return A `surv_adjusted` object. Its `estimates` tibble has one row per
#'   period, with columns `time`, `lineage`, `n_obs_raw`, `n_obs_adjusted`
#'   (`sum(n_c / r_c)`), `prevalence`, `se`, `ci_lower`, `ci_upper` and
#'   `mean_report_prob`, the mean of `r_c` weighted by `n_c`.
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' delay <- surv_estimate_delay(d)
#' adj <- surv_adjusted_prevalence(d, delay, "BA.2.86")
#' print(adj)
#'
#' @export
surv_adjusted_prevalence <- function(design, delay_fit, lineage,
                                     time = "epiweek",
                                     prevalence_method = "hajek",
                                     nowcast_method = "direct",
                                     conf_level = 0.95,
                                     bootstrap_n = 0L) {
  .assert_surv_design(design)
  .assert_surv_class(delay_fit, "surv_delay_fit")
  checkmate::assert_string(lineage)
  checkmate::assert_count(bootstrap_n)
  if (bootstrap_n > 0) {
    cli::cli_warn(c(
      paste("{.arg bootstrap_n} is deprecated and ignored: no bootstrap is",
            "implemented."),
      "i" = paste("The delta-method standard error is returned. It does not",
                  "include the uncertainty of the fitted delay",
                  "distribution.")
    ), class = "deprecatedWarning")
  }

  r_col <- design$col_date_reported
  if (is.null(r_col)) {
    cli::cli_abort(paste(
      "{.arg design} has no report date column, which the delay",
      "adjustment needs."
    ))
  }
  if (all(is.na(design$data[[r_col]]))) {
    cli::cli_abort("No record in the design data has a report date.")
  }
  # As-of analysis at the reference date of the delay fit: the records
  # collected and reported by then.
  ref_date <- delay_fit$diagnostics$ref_date
  if (is.null(ref_date) || length(ref_date) != 1L || is.na(ref_date)) {
    ref_date <- max(design$data[[r_col]], na.rm = TRUE)
  }
  ref_date <- as.Date(ref_date)
  design <- .design_at_reporting_cutoff(design, ref_date)
  if (design$n_obs == 0L) {
    cli::cli_abort(paste(
      "No record was collected and reported by {format(ref_date)}, the",
      "reference date of {.arg delay_fit}."
    ))
  }

  dat <- .map_weights_to_obs(design)
  dat$.delay_stratum <- .delay_strata_of(dat, delay_fit)
  d_col <- design$col_date_collected
  lin_col <- design$col_lineage
  sv <- design$strata_vars

  resolved <- .resolve_time_column(dat, time, d_col)
  time_col <- resolved$col
  # The warnings about the lineage and the records left out are given here,
  # in the order of surv_lineage_prevalence() and surv_nowcast_lineage();
  # the components below leave out the same records and do not repeat them.
  .check_lineage_found(design, lineage)
  dat <- .drop_missing_time(resolved$data, time_col)
  dat <- .drop_missing_lineage(dat, lin_col)

  z_alpha <- stats::qnorm(1 - (1 - conf_level) / 2)
  dat$.is_target <- as.integer(dat[[lin_col]] == lineage)
  dat$.time <- dat[[time_col]]

  # Per cell of time, design stratum and delay stratum: reporting
  # probability of the delay stratum at the days since the median
  # collection date of the time and design stratum. Without delay strata
  # the delay stratum is the same for all records.
  cell <- dat |>
    dplyr::group_by(.data$.time, !!!rlang::syms(sv)) |>
    dplyr::mutate(.med_coll = stats::median(.data[[d_col]])) |>
    dplyr::group_by(.data$.time, !!!rlang::syms(sv), .data$.delay_stratum) |>
    dplyr::summarise(
      n_obs = dplyr::n(), n_target = sum(.data$.is_target),
      mean_weight = mean(.data$weight),
      med_coll = .data$.med_coll[1L],
      .groups = "drop"
    ) |>
    dplyr::mutate(
      days_ago = as.integer(ref_date - .data$med_coll),
      report_prob = .cell_report_prob(delay_fit, .data$days_ago,
                                      .data$.delay_stratum),
      report_prob = pmax(.data$report_prob, 0.01),
      n_obs_adj = .data$n_obs / .data$report_prob,
      n_target_adj = .data$n_target / .data$report_prob
    )

  # Aggregate by time with design weights
  estimates <- cell |>
    dplyr::group_by(.data$.time) |>
    dplyr::summarise(
      n_obs_raw = sum(.data$n_obs),
      n_obs_adjusted = sum(.data$n_obs_adj),
      prevalence = sum(.data$mean_weight * .data$n_target_adj) /
        sum(.data$mean_weight * .data$n_obs_adj),
      var_design = {
        p <- sum(.data$mean_weight * .data$n_target) /
          sum(.data$mean_weight * .data$n_obs)
        sum(.data$mean_weight^2 * .data$n_obs * p * (1 - p)) /
          sum(.data$mean_weight * .data$n_obs)^2
      },
      var_delay = sum(.data$mean_weight^2 * .data$n_target *
                        (1 - .data$report_prob) /
                        pmax(.data$report_prob^2, 1e-4)) /
        sum(.data$mean_weight * .data$n_obs_adj)^2,
      mean_report_prob = stats::weighted.mean(.data$report_prob, .data$n_obs),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      se = sqrt(.data$var_design + .data$var_delay),
      ci_lower = pmax(0, .data$prevalence - z_alpha * .data$se),
      ci_upper = pmin(1, .data$prevalence + z_alpha * .data$se),
      lineage = lineage
    ) |>
    dplyr::rename(time = ".time") |>
    dplyr::select("time", "lineage", "n_obs_raw", "n_obs_adjusted",
                  "prevalence", "se", "ci_lower", "ci_upper",
                  "mean_report_prob")

  withCallingHandlers(
    {
      design_comp <- surv_lineage_prevalence(design, lineage, time,
                                             prevalence_method, conf_level)
      delay_comp <- surv_nowcast_lineage(design, delay_fit, lineage, time,
                                         ref_date = ref_date,
                                         method = nowcast_method)
    },
    survinger_lineage_not_found = function(w) invokeRestart("muffleWarning"),
    survinger_missing_time = function(w) invokeRestart("muffleWarning"),
    survinger_missing_lineage = function(w) invokeRestart("muffleWarning")
  )

  # The method of the delay component, "direct" also for the deprecated "em"
  new_surv_adjusted(estimates, design_comp, delay_comp,
                    paste0("design:", prevalence_method, "+delay:",
                           delay_comp$method))
}

# Reporting probability of each cell at its days since collection. When no
# record is left there is no cell, and a stratified fit has no stratum to
# look up.
#' @keywords internal
#' @noRd
.cell_report_prob <- function(delay_fit, days_ago, delay_stratum) {
  if (length(days_ago) == 0L) return(numeric(0))
  surv_reporting_probability(
    delay_fit, pmax(days_ago, 0L),
    stratum = if (is.null(delay_fit$strata)) NULL else delay_stratum
  )
}

# Design restricted to the records collected and reported on or before
# `ref_date`, with a message that gives the number of records set aside.
#' @keywords internal
#' @noRd
.design_at_reporting_cutoff <- function(design, ref_date) {
  d_col <- design$col_date_collected
  r_col <- design$col_date_reported
  keep <- !is.na(design$data[[d_col]]) & !is.na(design$data[[r_col]]) &
    design$data[[d_col]] <= ref_date & design$data[[r_col]] <= ref_date
  n_out <- sum(!keep)
  if (n_out > 0L) {
    cli::cli_inform(paste(
      "Setting aside {n_out} record{?s} not collected and reported by",
      "{format(ref_date)}."
    ))
  }
  design$data <- design$data[keep, , drop = FALSE]
  design$n_obs <- nrow(design$data)
  # The per-stratum counts of sequences describe the records that are left,
  # as they do in surv_design().
  kept <- design$data |>
    dplyr::group_by(dplyr::across(dplyr::all_of(design$strata_vars))) |>
    dplyr::summarise(.n_kept = dplyr::n(), .groups = "drop")
  counts <- dplyr::left_join(design$strata_info[design$strata_vars], kept,
                             by = design$strata_vars)$.n_kept
  counts[is.na(counts)] <- 0L
  design$strata_info$n_sequenced_obs <- as.integer(counts)
  design
}
