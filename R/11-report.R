# ============================================================
# Surveillance design report
# ============================================================

#' Print a summary report of a surveillance design
#'
#' Prints the size and period of the design, the inequality of the
#' sequencing rates between strata, the effective sample size, the mean
#' absolute difference between the weighted and the naive prevalence of a
#' target lineage, and the weekly probability of detecting a lineage at a
#' given prevalence, with the number of sequences needed for 95%
#' detection.
#'
#' @param design A `surv_design` object.
#' @param target_lineage Character or `NULL`. Lineage to focus on.
#'   If `NULL`, uses the most common non-"Other" lineage of the design
#'   data; the levels of a factor lineage column that no sequence has are
#'   not candidates. If no sequence has a lineage, no lineage is selected:
#'   the report then names none and gives the difference between the
#'   weighted and the naive prevalence as not available.
#' @param target_prevalence Numeric. Assumed prevalence for detection
#'   calculations. Default 0.01.
#'
#' @details
#' Sequences whose lineage is missing are counted in the numbers of the
#' whole design: the total number of sequences, the effective sample size
#' and the detection probability, which [surv_detection_probability()]
#' computes from every sequence. The mean difference between the weighted
#' and the naive prevalence leaves them out, as [surv_lineage_prevalence()]
#' does, with one warning. To leave them out everywhere, remove them with
#' [surv_filter()] first.
#'
#' The inequality of the sequencing rates is labeled high when their Gini
#' coefficient is above 0.4, moderate when it is above 0.2, and low
#' otherwise. How far the weighted and the naive prevalence differ also
#' depends on how much the lineage mix differs between strata; the report
#' gives that difference as well.
#'
#' @return Invisibly returns a named list of computed metrics including
#'   n_obs, n_strata, rate_range, gini, effective_n, detection_prob,
#'   and mean_bias. Despite its name, `mean_bias` is not an estimate of
#'   bias: it is the mean absolute difference between the weighted (Hajek)
#'   and the naive prevalence of the target lineage over the periods that
#'   have both, as a proportion.
#'
#' @seealso [surv_design()], [surv_lineage_prevalence()],
#'   [surv_detection_probability()], [surv_optimize_allocation()]
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' surv_report(d)
#'
#' @export
surv_report <- function(design,
                        target_lineage = NULL,
                        target_prevalence = 0.01) {
  .assert_surv_design(design)

  info <- design$strata_info
  dat <- design$data

  # Auto-select target lineage
  if (is.null(target_lineage)) {
    target_lineage <- .default_target_lineage(design)
  }

  n_obs <- design$n_obs
  n_strata <- design$n_strata
  rate_range <- range(info$seq_rate)
  rate_ratio <- rate_range[2] / rate_range[1]
  gini <- .gini_coefficient(info$seq_rate)

  weighted_dat <- .map_weights_to_obs(design)
  eff_n <- .kish_eff_n(weighted_dat$weight)
  eff_ratio <- eff_n / n_obs

  det <- surv_detection_probability(design, target_prevalence)
  req <- surv_required_sequences(target_prevalence)
  bias <- .mean_abs_bias(design, target_lineage)

  cli::cli_h1("Surveillance System Report")

  cli::cli_h2("Design Structure")
  n_fmt <- formatC(n_obs, big.mark = ",")
  cli::cli_text("Total sequences: {.strong {n_fmt}}")
  cli::cli_text("Strata: {.strong {n_strata}}")
  dates <- dat[[design$col_date_collected]]
  if (all(is.na(dates))) {
    cli::cli_text("Period: no sequence has a collection date")
  } else {
    dr <- range(dates, na.rm = TRUE)
    cli::cli_text("Period: {dr[1]} to {dr[2]}")
  }

  cli::cli_h2("Sequencing Inequality")
  lo <- round(rate_range[1] * 100, 2)
  hi <- round(rate_range[2] * 100, 2)
  rr <- round(rate_ratio, 1)
  gi <- round(gini, 3)
  cli::cli_text("Rate range: {lo}% to {hi}%")
  cli::cli_text("Rate ratio: {.strong {rr}}x")
  cli::cli_text("Gini coefficient: {.strong {gi}}")
  if (gini > 0.4) {
    cli::cli_alert_warning(
      "High inequality of sequencing rates (Gini > 0.4)."
    )
  } else if (gini > 0.2) {
    cli::cli_alert_info(
      "Moderate inequality of sequencing rates (Gini > 0.2)."
    )
  } else {
    cli::cli_alert_success(
      "Low inequality of sequencing rates (Gini <= 0.2)."
    )
  }

  cli::cli_h2("Estimation Impact")
  en <- round(eff_n)
  er <- round(eff_ratio * 100, 1)
  bp <- round(bias * 100, 2)
  cli::cli_text("Effective sample size: {.strong {en}} ({er}% of total)")
  if (is.nan(bias)) {
    # no period has both estimates
    cli::cli_text("Mean |weighted - naive| difference: not available")
  } else {
    cli::cli_text(
      "Mean |weighted - naive| difference: {.strong {bp}} percentage points"
    )
  }

  cli::cli_h2("Detection Power")
  dp <- round(det$overall * 100, 1)
  tp <- target_prevalence * 100
  # without any lineage in the design, none was selected
  target <- target_lineage %||% "a lineage"
  cli::cli_text("Target: detect {target} at {tp}% prevalence")
  cli::cli_text("Weekly detection probability: {.strong {dp}}%")
  cli::cli_text("Sequences needed for 95% detection: {.strong {req}}")

  invisible(list(
    n_obs = n_obs, n_strata = n_strata,
    rate_range = rate_range, rate_ratio = rate_ratio, gini = gini,
    effective_n = eff_n, eff_ratio = eff_ratio,
    detection_prob = det$overall, required_sequences = req,
    mean_bias = bias
  ))
}

# Most frequent lineage of the design data other than "Other", or "Other"
# if it is the only one. NULL when no sequence has a lineage, also when the
# lineage column is a factor: its levels without sequences are not
# candidates.
#' @keywords internal
#' @noRd
.default_target_lineage <- function(design) {
  lin_tab <- sort(table(design$data[[design$col_lineage]]), decreasing = TRUE)
  lin_tab <- lin_tab[lin_tab > 0]
  if (length(lin_tab) == 0L) return(NULL)
  non_other <- names(lin_tab)[!grepl("^other$", names(lin_tab),
                                     ignore.case = TRUE)]
  if (length(non_other) > 0L) non_other[1L] else names(lin_tab)[1L]
}

# Mean absolute difference between the Hajek and the naive prevalence of
# `lineage` over the periods that have both estimates; NaN when there is
# none.
#' @keywords internal
#' @noRd
.mean_abs_bias <- function(design, lineage) {
  # NULL when no sequence has a lineage, so that none could be selected.
  # The estimators then leave every sequence out, whatever the lineage.
  if (is.null(lineage)) lineage <- ""
  .with_one_warning({
    weighted <- surv_lineage_prevalence(design, lineage, method = "hajek")
    naive <- surv_naive_prevalence(design, lineage)
  })
  mean(abs(weighted$estimates$prevalence - naive$estimates$prevalence),
       na.rm = TRUE)
}

#' @keywords internal
.gini_coefficient <- function(x) {
  x <- sort(x)
  n <- length(x)
  if (n <= 1L || sum(x) == 0) return(0)
  i <- seq_len(n)
  2 * sum(i * x) / (n * sum(x)) - (n + 1) / n
}
