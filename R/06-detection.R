# ============================================================
# Detection probability
# ============================================================

#' Variant detection probability under current design
#'
#' @param design A `surv_design` object.
#' @param true_prevalence Numeric in (0,1).
#' @param delay_fit Optional `surv_delay_fit`. A fit with strata is an
#'   error, because one reporting probability is applied to every stratum.
#' @param n_periods Integer. Accumulation periods. Default 1.
#' @param detection_threshold Integer. Min detections. Default 1.
#'
#' @details
#' The sequences per week of a stratum are its sequences divided by the
#' number of epiweeks with sequences in the design. A sequence without a
#' collection date is counted among the sequences and adds no week.
#'
#' Every sequence of the design is counted, also one whose lineage is
#' missing, which [surv_lineage_prevalence()] leaves out. To count only
#' sequences with a lineage, remove the others with [surv_filter()] first.
#'
#' @return A list with `overall`, `cumulative`, `by_stratum`, `parameters`.
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' surv_detection_probability(d, 0.01)
#'
#' @export
surv_detection_probability <- function(design, true_prevalence,
                                       delay_fit = NULL,
                                       n_periods = 1L,
                                       detection_threshold = 1L) {
  .assert_surv_design(design)
  checkmate::assert_number(true_prevalence, lower = 0, upper = 1)
  checkmate::assert_count(n_periods, positive = TRUE)
  checkmate::assert_count(detection_threshold, positive = TRUE)
  if (!is.null(delay_fit)) {
    .assert_unstratified_delay_fit(delay_fit, "surv_detection_probability")
  }

  info <- design$strata_info
  # weeks of the collection dates; an undated sequence adds none
  weeks <- .date_to_epiweek(design$data[[design$col_date_collected]])
  n_weeks <- length(unique(weeks[!is.na(weeks)]))
  n_seq <- info$n_sequenced_obs / max(1L, n_weeks)

  p_detect <- 1 - (1 - true_prevalence)^n_seq

  if (!is.null(delay_fit)) {
    avg_rp <- surv_reporting_probability(delay_fit, delta = 7L)
    p_detect <- p_detect * avg_rp
  }

  lambda <- -sum(log(1 - pmin(p_detect, 0.999)))
  p_per <- if (detection_threshold == 1L) {
    1 - exp(-lambda)
  } else {
    stats::ppois(detection_threshold - 1L, lambda, lower.tail = FALSE)
  }

  p_cum <- numeric(n_periods)
  p_no <- 1
  for (k in seq_len(n_periods)) {
    p_no <- p_no * (1 - p_per)
    p_cum[k] <- 1 - p_no
  }

  list(
    overall = p_per,
    cumulative = tibble::tibble(period = seq_len(n_periods), p_detect = p_cum),
    by_stratum = tibble::tibble(
      stratum_id = info$stratum_id, n_seq_per_period = n_seq,
      p_detect = p_detect
    ),
    parameters = list(true_prevalence = true_prevalence,
                      n_periods = n_periods,
                      detection_threshold = detection_threshold,
                      delay_adjusted = !is.null(delay_fit))
  )
}

# Stops unless `delay_fit` is a delay fit without strata. `fn` is the name
# of the calling function, which applies one reporting probability to every
# stratum.
#' @keywords internal
.assert_unstratified_delay_fit <- function(delay_fit, fn) {
  .assert_surv_class(delay_fit, "surv_delay_fit")
  if (!is.null(delay_fit$strata) || nrow(delay_fit$parameters) != 1L) {
    cli::cli_abort(
      c("{.fn {fn}} needs a delay fit without strata.",
        "i" = paste("Pass a fit from {.fn surv_estimate_delay} without",
                    "{.arg strata}.")),
      call = rlang::caller_env()
    )
  }
  invisible(delay_fit)
}


#' Required sequences for target detection probability
#'
#' @param true_prevalence Numeric.
#' @param target_probability Numeric. Default 0.95.
#' @param n_periods Integer. Default 1.
#' @param detection_threshold Integer. Default 1.
#'
#' @return Integer.
#'
#' @examples
#' surv_required_sequences(0.01)
#' surv_required_sequences(0.05, target_probability = 0.99)
#'
#' @export
surv_required_sequences <- function(true_prevalence,
                                    target_probability = 0.95,
                                    n_periods = 1L,
                                    detection_threshold = 1L) {
  checkmate::assert_number(true_prevalence, lower = 1e-6, upper = 1)
  checkmate::assert_number(target_probability, lower = 0, upper = 1)

  if (detection_threshold == 1L && n_periods == 1L) {
    return(as.integer(ceiling(
      log(1 - target_probability) / log(1 - true_prevalence)
    )))
  }

  for (n in seq_len(100000L)) {
    lambda <- -n * log(1 - true_prevalence)
    p_per <- stats::ppois(detection_threshold - 1L, lambda, lower.tail = FALSE)
    p_cum <- 1 - (1 - p_per)^n_periods
    if (p_cum >= target_probability) return(as.integer(n))
  }
  NA_integer_
}
