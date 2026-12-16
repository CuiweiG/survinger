# ============================================================
# Reporting delay estimation and nowcasting
# ============================================================

#' Estimate reporting delay distribution
#'
#' Estimates the distribution of the delay, in days, between sample
#' collection and sequence reporting from records that are right-truncated
#' at a reference date.
#'
#' @param design A `surv_design` object with both collection and report dates.
#' @param distribution Character: `"negbin"` (default), `"poisson"`,
#'   `"lognormal"`, or `"nonparametric"`.
#' @param strata Optional one-sided formula for delay stratification, for
#'   example `~ region`. The variables must be columns of the design data.
#'   One distribution is fitted per stratum. Records with a missing value of
#'   a stratification variable are not used, and a message gives their
#'   number.
#' @param max_delay Integer. Maximum plausible delay in days. Default 60.
#'   Records with a longer delay are not used.
#' @param ref_date Date. Reference date for right-truncation: the date on
#'   which the data were extracted. Default is the last report date among
#'   the records with a delay between 0 and `max_delay` days. This is the
#'   last report date in the data unless a record reported later has a
#'   negative delay or one above `max_delay`. When `ref_date` is given, only
#'   records reported on or before it are used, and a message gives the
#'   number of records set aside.
#'
#' @details
#' A record collected `T` days before `ref_date` can be in the data only if
#' its delay `D` is at most `T`, so short delays are over-represented among
#' recently collected records. All four distributions are fitted with this
#' right truncation taken into account, on the assumption that, within a
#' stratum, the delay does not depend on the collection date. Records with
#' a missing report date, a negative delay or a delay above `max_delay` are
#' not used.
#'
#' Giving `ref_date` makes the fit an as-of analysis: records that were
#' reported after `ref_date`, or have no report date, were not in the data
#' on that date and are set aside. With the default, no record with a delay
#' between 0 and `max_delay` is set aside.
#'
#' The parametric fits maximize the truncated likelihood, the product over
#' records of `f(D) / F(min(T, max_delay))`, where `f` is the probability
#' function and `F` the distribution function of the delay. A record is
#' used only if its delay is at most `T` and at most `max_delay`, which is
#' why `F` is taken at the smaller of the two. For `"lognormal"`, the
#' probability of a delay of `d` days is that of a log-normal variable
#' between `d` and `d + 1`.
#'
#' `"nonparametric"` is the product-limit estimator for right-truncated
#' data (Kalbfleisch and Lawless 1989; Lawless 1994). It is built from the
#' reverse-time hazards `g(d) = P(D = d | D <= d)`. For a record with
#' `T >= d`, truncation does not change this probability, so `g(d)` is
#' estimated from the records with `T >= d`, as the number of them with
#' `D = d` over the number with `D <= d`. Because
#' `F(d - 1) = F(d) * (1 - g(d))`,
#'
#' `F(d) / F(m) = (1 - g(d + 1)) * ... * (1 - g(m))`,
#'
#' where `m`, the largest observable delay, is the smaller of `max_delay`
#' and the largest `T`. The data hold no information about delays above
#' `m`. What is estimated is therefore the distribution of the delay given
#' that it is at most `m`, and reporting probabilities taken from it are
#' too high if longer delays occur. When every `T` is at least as large as
#' the largest delay in the data, the estimate is the empirical
#' distribution function of the delays.
#'
#' If no record has `D <= d <= T`, `g(d)` cannot be estimated and is set to
#' 0. This happens only at delays to which the estimate gives probability 0
#' in any case. The estimate can also give probability 0 to delays that
#' were observed, when no record that is old enough to show some longer
#' delay has a shorter one. The share of the shorter delays is then not
#' identified, and a warning is given. The steps for the longest delays
#' rest on the earliest records only, so the estimate varies a lot when few
#' records were collected `m` or nearly `m` days before `ref_date`; a
#' smaller `max_delay` avoids this.
#'
#' @return A `surv_delay_fit` object. Its `parameters` tibble has one row
#'   per stratum, or one row with stratum `"all"` without `strata`. A
#'   stratum is labeled by its values of the stratification variables,
#'   joined by `"."` if there are several. For the parametric distributions
#'   the row holds the fitted parameters. For `"nonparametric"` the
#'   list-columns `pmf` and `cdf` hold the fitted probabilities and the
#'   distribution function for delays 0 to `max_delay`, and
#'   `max_observable` is `m`. `data_summary` holds the number of records
#'   used (`n`) and the mean and the median of their delays as observed
#'   (`mean_delay`, `median_delay`), which are not corrected for the
#'   truncation; `print()` shows the mean as the mean observed delay.
#'
#' @references
#' Kalbfleisch, J. D. and Lawless, J. F. (1989). Inference based on
#' retrospective ascertainment: an analysis of the data on
#' transfusion-related AIDS. *Journal of the American Statistical
#' Association*, 84(406), 360--372.
#'
#' Lawless, J. F. (1994). Adjustments for reporting delays and the
#' prediction of occurred but not reported events. *Canadian Journal of
#' Statistics*, 22(1), 15--31.
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' fit <- surv_estimate_delay(d)
#' print(fit)
#'
#' # One distribution per region, as of an earlier date
#' fit_region <- surv_estimate_delay(d, strata = ~ region,
#'                                   ref_date = "2024-04-01")
#' surv_reporting_probability(fit_region, delta = 7, stratum = "Region_A")
#'
#' @export
surv_estimate_delay <- function(design,
                                distribution = c("negbin", "poisson",
                                                 "lognormal", "nonparametric"),
                                strata = NULL,
                                max_delay = 60L,
                                ref_date = NULL) {

  .assert_surv_design(design)
  distribution <- match.arg(distribution)
  checkmate::assert_count(max_delay, positive = TRUE)

  if (is.null(design$col_date_reported)) {
    cli::cli_abort("Design has no reporting date column. Cannot estimate delays.")
  }

  dat <- design$data
  d_col <- design$col_date_collected
  r_col <- design$col_date_reported

  # As-of analysis: a record reported after ref_date was not in the data on
  # that date.
  n_set_aside <- 0L
  if (!is.null(ref_date)) {
    ref_date <- .as_ref_date(ref_date)
    n_all <- nrow(dat)
    dat <- .cut_as_of(dat, r_col, ref_date)
    n_set_aside <- n_all - nrow(dat)
  }

  dat$.delay <- as.integer(dat[[r_col]] - dat[[d_col]])
  valid <- !is.na(dat$.delay) & dat$.delay >= 0 & dat$.delay <= max_delay
  dat <- dat[valid, , drop = FALSE]

  if (nrow(dat) == 0L) {
    cli::cli_abort("No valid delay observations after filtering.")
  }

  if (is.null(ref_date)) ref_date <- max(dat[[r_col]], na.rm = TRUE)
  ref_date <- as.Date(ref_date)
  dat$.trunc_time <- as.integer(ref_date - dat[[d_col]])

  if (!is.null(strata)) {
    strata_vars_delay <- all.vars(strata)
    .assert_columns_exist(dat, strata_vars_delay)
    if (length(strata_vars_delay) == 0L) strata_vars_delay <- NULL
  } else {
    strata_vars_delay <- NULL
  }

  if (is.null(strata_vars_delay)) {
    params <- .fit_delay_single(dat$.delay, dat$.trunc_time,
                                distribution, max_delay)
    parameters <- tibble::tibble(stratum = "all", distribution = distribution,
                                 !!!params)
  } else {
    key <- .delay_strata_key(dat, strata_vars_delay)
    no_stratum <- is.na(key)
    if (any(no_stratum)) {
      cli::cli_inform(
        paste("Leaving out {sum(no_stratum)} record{?s} with a missing value",
              "of a delay stratification variable.")
      )
      dat <- dat[!no_stratum, , drop = FALSE]
      key <- key[!no_stratum]
      if (nrow(dat) == 0L) {
        cli::cli_abort("No valid delay observations after filtering.")
      }
    }
    # Strata in the order of the levels of the variables, the first
    # variable changing fastest; combinations without records are left out.
    in_order <- order(interaction(dat[strata_vars_delay], drop = TRUE))
    labels <- unique(key[in_order])
    parameters <- purrr::map_dfr(labels, function(g) {
      in_g <- which(key == g)
      p <- .fit_delay_single(dat$.delay[in_g], dat$.trunc_time[in_g],
                             distribution, max_delay, label = g)
      tibble::tibble(stratum = g, distribution = distribution, !!!p)
    })
  }

  new_surv_delay_fit(
    distribution = distribution,
    parameters = parameters,
    strata = strata_vars_delay,
    data_summary = list(n = nrow(dat), mean_delay = mean(dat$.delay),
                        median_delay = stats::median(dat$.delay)),
    diagnostics = list(ref_date = ref_date, max_delay = max_delay,
                       prop_truncated = mean(dat$.delay >= dat$.trunc_time),
                       n_set_aside = n_set_aside)
  )
}


#' Compute cumulative reporting probability
#'
#' Probability, under a fitted delay distribution, that a sequence is
#' reported within `delta` days of its collection.
#'
#' @param delay_fit A `surv_delay_fit` object.
#' @param delta Integer vector. Days since collection.
#' @param stratum Character: a stratum of the delay fit, or one stratum per
#'   element of `delta`. Required when the fit is stratified, where leaving
#'   it out is an error that lists the strata. Default `NULL`, for a fit
#'   without strata.
#'
#' @details
#' For a nonparametric fit the result is the fitted distribution function
#' at `delta`, and 1 for `delta` above the largest observable delay. It is
#' conditional on a delay of at most that many days; see
#' [surv_estimate_delay()].
#'
#' @return Numeric vector of probabilities.
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' fit <- surv_estimate_delay(d)
#' surv_reporting_probability(fit, delta = c(7, 14, 21))
#'
#' @export
surv_reporting_probability <- function(delay_fit, delta, stratum = NULL) {
  .assert_surv_class(delay_fit, "surv_delay_fit")
  checkmate::assert_integerish(delta, lower = 0)
  if (is.factor(stratum)) stratum <- as.character(stratum)
  checkmate::assert_character(stratum, any.missing = FALSE, min.len = 1L,
                              null.ok = TRUE)

  params <- delay_fit$parameters
  dist <- delay_fit$distribution

  if (is.null(stratum)) {
    if (!is.null(delay_fit$strata) || nrow(params) != 1L) {
      cli::cli_abort(c(
        "{.arg delay_fit} is stratified, so {.arg stratum} must be given.",
        "i" = "Strata of the fit: {.val {params$stratum}}."
      ))
    }
    return(.delay_cdf(dist, params, delta))
  }

  if (!length(stratum) %in% c(1L, length(delta))) {
    cli::cli_abort(
      "{.arg stratum} must have length 1 or the length of {.arg delta}."
    )
  }
  unknown <- setdiff(stratum, params$stratum)
  if (length(unknown) > 0L) {
    cli::cli_abort(c(
      paste("{length(unknown)} strat{?um/a} not found in the delay fit:",
            "{.val {unknown}}."),
      "i" = "Strata of the fit: {.val {params$stratum}}."
    ))
  }

  if (length(stratum) == 1L) {
    return(.delay_cdf(dist, params[match(stratum, params$stratum), ], delta))
  }
  out <- numeric(length(delta))
  for (s in unique(stratum)) {
    in_s <- stratum == s
    out[in_s] <- .delay_cdf(dist, params[match(s, params$stratum), ],
                            delta[in_s])
  }
  out
}


#' Nowcast lineage counts correcting for reporting delays
#'
#' Estimates, for each period, the number of sequences that will have been
#' reported once reporting is complete, from the number reported by a
#' reference date and a fitted reporting delay distribution.
#'
#' @param design A `surv_design` object.
#' @param delay_fit A `surv_delay_fit` object. If it is stratified, its
#'   stratification variables must be columns of the design data.
#' @param lineage Name of the target lineage, or `NULL`. When it is given,
#'   records whose lineage is missing are left out, with a warning, as in
#'   [surv_lineage_prevalence()]. With `NULL` (default) every record is
#'   counted.
#' @param time Character. Default `"epiweek"`. Records whose time value is
#'   missing are left out, with a warning that gives their number.
#' @param horizon Integer. Number of most recent periods marked as nowcast
#'   in the column `is_nowcast`. Default 4. It changes nothing else: every
#'   period is estimated in the same way, whatever `horizon` is.
#' @param ref_date Date or `NULL`. Date as of which the counts are taken.
#'   Default is the last report date in the data, or the current date if
#'   the design has no report date column. Only records reported on or
#'   before `ref_date` are counted, and a message gives the number of
#'   records set aside. With the default, these are the records without a
#'   report date.
#' @param method Character. `"direct"` (default). `"em"` is deprecated: it
#'   gives a warning and returns the `"direct"` result.
#'
#' @details
#' For each period, `n_observed` is the number of records and `days_ago`
#' the number of days from their median collection date to `ref_date`. With
#' `r` the reporting probability at `days_ago` under `delay_fit`, or 0.01
#' if it is smaller,
#'
#' `n_estimated = n_observed / r`.
#'
#' Each period therefore uses the reporting probability at the median
#' collection date of its records, not one for each record; with a
#' stratified delay fit, one for each delay stratum at that date, as below.
#' In the most recent periods, where the reporting probability changes
#' quickly with the collection date, this is an approximation.
#'
#' If `N` sequences of the period will be reported in the end and each of
#' them has been reported by `ref_date` with probability `r`, independently
#' of the others, `n_observed` is binomial and `n_observed / r` has mean
#' `N` and variance `N * (1 - r) / r`. `se` is the square root of this
#' variance with `n_estimated` in place of `N`, and the interval is
#' `n_estimated` plus or minus 1.96 `se`, cut at 0. `r` is treated as
#' known: the uncertainty of the fitted delay distribution is not included.
#'
#' With a stratified delay fit, each record belongs to the delay stratum
#' given by its values of the stratification variables. The counts of the
#' delay strata are nowcast separately and added, and so are their
#' variances:
#'
#' `n_estimated = sum(n_s / r_s)` and `se^2 = sum(n_s * (1 - r_s) / r_s^2)`,
#'
#' where `n_s` is the number of records of the period in delay stratum `s`
#' and `r_s` the reporting probability of that stratum at the `days_ago` of
#' the period. `report_prob` is then `n_observed / n_estimated`. If the
#' delay distribution is the same in every stratum, this is the result
#' without strata. It is an error if a stratification variable is not in
#' the design data, if a record has a missing value of one, or if a stratum
#' in the data has no fitted delay.
#'
#' Records that were reported after `ref_date`, or have no report date, are
#' set aside before counting, so the result is the nowcast that could have
#' been made on that date. It is an error if no record of the design data
#' has a report date. A design without a report date column is used as it
#' is.
#'
#' With a column as `time`, a record can have a time value and no
#' collection date. It is counted in its period, and the median collection
#' date is taken over the records that have one. A period in which no
#' record has a collection date gets a missing nowcast, with a warning.
#'
#' `method = "em"` was an iteration that started at its own fixed point,
#' `n_observed / r`, so its estimates were those of `"direct"`; its
#' standard error was that of `"direct"` divided by `sqrt(r)`, which does
#' not follow from the binomial model above.
#'
#' @return A `surv_nowcast` object. Its `estimates` tibble has one row per
#'   period, with columns `time`, `n_observed`, `median_collection`,
#'   `days_ago`, `report_prob`, `n_estimated`, `se`, `ci_lower`, `ci_upper`
#'   and `is_nowcast`, which marks the last `horizon` periods and is the
#'   only column that depends on `horizon`.
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' fit <- surv_estimate_delay(d)
#' nc <- surv_nowcast_lineage(d, fit, "BA.2.86")
#' print(nc)
#'
#' @export
surv_nowcast_lineage <- function(design, delay_fit, lineage = NULL,
                                 time = "epiweek", horizon = 4L,
                                 ref_date = NULL,
                                 method = c("direct", "em")) {
  .assert_surv_design(design)
  .assert_surv_class(delay_fit, "surv_delay_fit")
  method <- match.arg(method)
  checkmate::assert_count(horizon, positive = TRUE)
  checkmate::assert_string(lineage, null.ok = TRUE)

  if (method == "em") {
    cli::cli_warn(c(
      paste("{.code method = \"em\"} is deprecated and returns the",
            "{.val direct} result."),
      "i" = paste("Its estimates were those of {.val direct}; only its",
                  "standard error differed.")
    ))
    method <- "direct"
  }

  dat <- design$data
  d_col <- design$col_date_collected
  r_col <- design$col_date_reported
  lin_col <- design$col_lineage

  if (!is.null(r_col)) {
    if (all(is.na(dat[[r_col]]))) {
      cli::cli_abort("No record in the design data has a report date.")
    }
    ref_date <- if (is.null(ref_date)) {
      as.Date(max(dat[[r_col]], na.rm = TRUE))
    } else {
      .as_ref_date(ref_date)
    }
    # As-of analysis: count the records that had been reported by ref_date.
    # With the default date these are the records with a report date.
    dat <- .cut_as_of(dat, r_col, ref_date)
  } else {
    ref_date <- if (is.null(ref_date)) Sys.Date() else .as_ref_date(ref_date)
  }

  dat$.delay_stratum <- .delay_strata_of(dat, delay_fit)

  resolved <- .resolve_time_column(dat, time, d_col)
  time_col <- resolved$col
  n_counted <- nrow(resolved$data)
  # lineages of the records to count, with or without a time value
  counted <- resolved$data[[lin_col]]
  dat <- .drop_missing_time(resolved$data, time_col)
  # there are records to count, and none of them has a time value
  no_time <- n_counted > 0L && nrow(dat) == 0L

  if (!is.null(lineage)) {
    # a record without a lineage cannot be counted for one
    dat <- .drop_missing_lineage(dat, lin_col)
    dat <- dat[dat[[lin_col]] == lineage, , drop = FALSE]
  }
  if (nrow(dat) == 0L) {
    if (no_time) {
      cli::cli_warn(paste("No record to count has a time value.",
                          "Returning empty nowcast."))
    } else if (!is.null(lineage) && lineage %in% counted) {
      cli::cli_warn(paste("No record of lineage {.val {lineage}} to count has",
                          "a time value. Returning empty nowcast."))
    } else if (!is.null(lineage) && n_counted > 0L && all(is.na(counted))) {
      cli::cli_warn(paste("No record to count has a lineage.",
                          "Returning empty nowcast."))
    } else if (!is.null(lineage)) {
      cli::cli_warn("No sequences found for lineage {.val {lineage}}. Returning empty nowcast.")
    } else {
      cli::cli_warn("No sequences to count. Returning empty nowcast.")
    }
    empty_est <- tibble::tibble(
      time = character(0), n_observed = integer(0),
      median_collection = as.Date(character(0)),
      days_ago = integer(0), report_prob = numeric(0),
      n_estimated = numeric(0), se = numeric(0),
      ci_lower = numeric(0), ci_upper = numeric(0),
      is_nowcast = logical(0)
    )
    return(new_surv_nowcast(empty_est, delay_fit, horizon, method, lineage))
  }

  dat$.time <- dat[[time_col]]
  time_summary <- dat |>
    dplyr::group_by(.data$.time) |>
    dplyr::summarise(
      n_observed = dplyr::n(),
      # with a column as time, a record can lack a collection date
      median_collection = stats::median(.data[[d_col]], na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(.data$.time) |>
    dplyr::mutate(days_ago = as.integer(ref_date - .data$median_collection))

  n_undated <- sum(is.na(time_summary$median_collection))
  if (n_undated > 0L) {
    cli::cli_warn(c(
      paste("{n_undated} period{?s} {?has/have} no record with a collection",
            "date, so {?its/their} nowcast is missing."),
      "i" = "The reporting probability needs the days since collection."
    ))
  }

  days <- pmax(time_summary$days_ago, 0L)
  if (is.null(delay_fit$strata)) {
    report_prob <- pmax(surv_reporting_probability(delay_fit, days), 0.01)
    n_estimated <- time_summary$n_observed / report_prob
    variance <- n_estimated * (1 - report_prob) / report_prob
  } else {
    # One nowcast per period and delay stratum, at the days_ago of the
    # period; estimates and variances are added over the delay strata.
    cells <- dplyr::count(dat, .time = .data$.time,
                          .delay_stratum = .data$.delay_stratum,
                          name = "n_cell")
    period <- match(cells$.time, time_summary$.time)
    cell_prob <- pmax(
      surv_reporting_probability(delay_fit, days[period],
                                 cells$.delay_stratum),
      0.01
    )
    cell_estimate <- cells$n_cell / cell_prob
    n_estimated <- as.numeric(rowsum(cell_estimate, period))
    variance <- as.numeric(
      rowsum(cell_estimate * (1 - cell_prob) / cell_prob, period)
    )
    report_prob <- time_summary$n_observed / n_estimated
  }

  all_times <- sort(unique(time_summary$.time))
  nowcast_times <- utils::tail(all_times, horizon)
  se <- sqrt(variance)

  estimates <- time_summary |>
    dplyr::mutate(
      report_prob = report_prob,
      n_estimated = n_estimated,
      se = se,
      ci_lower = pmax(0, n_estimated - stats::qnorm(0.975) * se),
      ci_upper = n_estimated + stats::qnorm(0.975) * se,
      is_nowcast = .data$.time %in% nowcast_times
    ) |>
    dplyr::rename(time = ".time")

  new_surv_nowcast(estimates, delay_fit, horizon, method, lineage)
}


# ---- Internal delay fitting ----

#' @keywords internal
.fit_delay_single <- function(delays, trunc_times, distribution, max_delay,
                              label = NULL) {
  if (distribution == "nonparametric") {
    return(.fit_delay_nonparametric(delays, trunc_times, max_delay, label))
  }

  # A record is used only if its delay is at most its truncation time and
  # at most max_delay, so the likelihood is truncated at the smaller one.
  trunc_at <- pmin(trunc_times, max_delay)
  negloglik <- function(par) {
    if (distribution == "negbin") {
      mu <- exp(par[1]); size <- exp(par[2])
      log_f <- stats::dnbinom(delays, mu = mu, size = size, log = TRUE)
      log_F <- stats::pnbinom(trunc_at, mu = mu, size = size, log.p = TRUE)
    } else if (distribution == "poisson") {
      lambda <- exp(par[1])
      log_f <- stats::dpois(delays, lambda = lambda, log = TRUE)
      log_F <- stats::ppois(trunc_at, lambda = lambda, log.p = TRUE)
    } else {
      meanlog <- par[1]; sdlog <- exp(par[2])
      log_f <- log(pmax(stats::plnorm(delays + 1, meanlog, sdlog) -
                          stats::plnorm(delays, meanlog, sdlog), 1e-300))
      log_F <- stats::plnorm(trunc_at + 1, meanlog, sdlog, log.p = TRUE)
    }
    -sum(log_f - log_F)
  }

  init <- switch(distribution,
    "negbin"    = c(log(mean(delays) + 0.1), log(1)),
    "poisson"   = log(mean(delays) + 0.1),
    "lognormal" = c(log(mean(delays) + 1), log(0.5))
  )

  # Use Brent for 1D (poisson), Nelder-Mead for 2D (negbin, lognormal)
  if (length(init) == 1L) {
    fit <- stats::optim(init, negloglik, method = "Brent",
                        lower = log(0.01), upper = log(200),
                        control = list(maxit = 5000))
  } else {
    fit <- stats::optim(init, negloglik, method = "Nelder-Mead",
                        control = list(maxit = 5000))
  }

  switch(distribution,
    "negbin"    = list(mu = exp(fit$par[1]), size = exp(fit$par[2]),
                       converged = fit$convergence == 0),
    "poisson"   = list(lambda = exp(fit$par[1]),
                       converged = fit$convergence == 0),
    "lognormal" = list(meanlog = fit$par[1], sdlog = exp(fit$par[2]),
                       converged = fit$convergence == 0)
  )
}

# Product-limit estimator of the delay distribution under right truncation.
#
# Record i has delay D_i and truncation time T_i and is observed only if
# D_i <= T_i. With g(d) = P(D = d | D <= d), F(d - 1) = F(d) (1 - g(d)), so
# F(d) / F(m) = prod_{j = d + 1}^{m} (1 - g(j)). For a record with T_i >= d,
# P(D_i = d | D_i <= d, D_i <= T_i) = g(d), so g(d) is estimated among the
# records with T_i >= d by #(D_i = d) / #(D_i <= d). m is the largest delay
# that can be observed, min(max_delay, max T_i); the result is the
# distribution of D given D <= m.
#
# The risk set {i: D_i <= d <= T_i} can be empty for d <= m. Then some
# record has D_i > d (the record with the largest T_i does), and at
# d* = min{D_i: D_i > d} every record at risk has D_i = d*, because a
# record with D_i <= d and T_i >= d* would be at risk at d. So g(d*) = 1
# and F(d) = 0 whatever value g(d) is given; it is set to 0.
#' @keywords internal
.fit_delay_nonparametric <- function(delays, trunc_times, max_delay,
                                     label = NULL) {
  observable <- !is.na(delays) & !is.na(trunc_times) & delays >= 0 &
    delays <= trunc_times & delays <= max_delay
  if (!any(observable)) {
    cli::cli_abort(
      "No delay is at most its truncation time and {.arg max_delay}."
    )
  }
  lo <- as.integer(delays[observable])
  m <- as.integer(min(max_delay, max(trunc_times[observable])))
  hi <- pmin(as.integer(trunc_times[observable]), m)

  # events[d + 1]: records with delay d; at_risk[d + 1]: records with
  # delay <= d <= truncation time, counted by adding 1 at the delay and
  # taking it off after the truncation time.
  events <- tabulate(lo + 1L, nbins = m + 1L)
  at_risk <- cumsum(tabulate(lo + 1L, nbins = m + 2L) -
                      tabulate(hi + 2L, nbins = m + 2L))[seq_len(m + 1L)]
  hazard <- ifelse(at_risk > 0, events / pmax(at_risk, 1), 0)

  # F(d) for d = 0, ..., m - 1 is the product of 1 - g(j) over j = d + 1,
  # ..., m, and F(m) = 1.
  cdf <- c(rev(cumprod(rev(1 - hazard[-1L]))), 1)

  first <- which(cdf > 0)[1L] - 1L
  n_below <- sum(lo < first)
  if (n_below > 0L) {
    where <- if (is.null(label)) "" else paste0(" in stratum ", label)
    cli::cli_warn(c(
      "The share of delays below {first} day{?s} is not identified{where}.",
      "i" = paste("No record collected {first} or more days before the",
                  "reference date has a shorter delay."),
      "i" = paste("The {n_below} record{?s} with a shorter delay get{?s/}",
                  "probability 0. A smaller {.arg max_delay} or a parametric",
                  "distribution avoids this.")
    ))
  }

  # Probabilities for delays 0 to max_delay; nothing above m.
  cdf <- c(cdf, rep(1, max_delay - m))
  list(pmf = list(diff(c(0, cdf))), cdf = list(cdf), converged = TRUE,
       max_observable = m)
}

# Distribution function of the fitted delay of one stratum (`params`: one
# row of the parameters of a delay fit) at `delta` days.
#' @keywords internal
.delay_cdf <- function(distribution, params, delta) {
  switch(distribution,
    "negbin"    = stats::pnbinom(delta, mu = params$mu, size = params$size),
    "poisson"   = stats::ppois(delta, lambda = params$lambda),
    "lognormal" = stats::plnorm(delta + 1, meanlog = params$meanlog,
                                sdlog = params$sdlog),
    "nonparametric" = {
      cdf <- params$cdf[[1L]]
      out <- rep(1, length(delta))
      out[is.na(delta)] <- NA_real_
      inside <- !is.na(delta) & delta < length(cdf)
      out[inside] <- cdf[as.integer(delta[inside]) + 1L]
      out
    }
  )
}

# Label of the delay stratum of each row of `df`: the values of the
# stratification variables joined by ".", as in the `stratum` column of a
# stratified delay fit. NA if any of the variables is missing.
#' @keywords internal
.delay_strata_key <- function(df, strata_vars) {
  cols <- lapply(strata_vars, function(v) as.character(df[[v]]))
  key <- do.call(paste, c(cols, list(sep = ".")))
  key[Reduce(`|`, lapply(cols, is.na))] <- NA_character_
  key
}

# Delay stratum of each row of the design data `dat` under `delay_fit`;
# "all" for a fit without strata. Stops if the fit is stratified by a
# variable that is not in the data, if a row has a missing value of one, or
# if a stratum in the data has no fitted delay.
#' @keywords internal
.delay_strata_of <- function(dat, delay_fit) {
  params <- delay_fit$parameters
  strata_vars <- delay_fit$strata
  if (is.null(strata_vars)) {
    if (nrow(params) != 1L) {
      cli::cli_abort(
        paste("{.arg delay_fit} has several strata but does not name its",
              "stratification variables."),
        call = rlang::caller_env()
      )
    }
    return(rep("all", nrow(dat)))
  }
  absent <- setdiff(strata_vars, names(dat))
  if (length(absent) > 0L) {
    cli::cli_abort(
      c(paste("{.arg delay_fit} is stratified by {.val {strata_vars}}, but the",
              "design data {?has/have} no column {.val {absent}}."),
        "i" = paste("Fit the delay with stratification variables that are in",
                    "the design data.")),
      call = rlang::caller_env()
    )
  }
  key <- .delay_strata_key(dat, strata_vars)
  n_missing <- sum(is.na(key))
  if (n_missing > 0L) {
    cli::cli_abort(
      c(paste("{n_missing} record{?s} of the design data {?has/have} a missing",
              "value of a delay stratification variable, so no delay stratum."),
        "i" = "Stratification variables of the fit: {.val {strata_vars}}."),
      call = rlang::caller_env()
    )
  }
  unknown <- setdiff(unique(key), params$stratum)
  if (length(unknown) > 0L) {
    cli::cli_abort(
      c(paste("No fitted delay for {length(unknown)} strat{?um/a} in the",
              "design data: {.val {unknown}}."),
        "i" = "Strata of the fit: {.val {params$stratum}}."),
      call = rlang::caller_env()
    )
  }
  key
}

# Reference date as a single Date.
#' @keywords internal
.as_ref_date <- function(ref_date) {
  out <- tryCatch(as.Date(ref_date), error = function(e) NULL)
  if (is.null(out) || length(out) != 1L || is.na(out)) {
    cli::cli_abort("{.arg ref_date} must be a single date.",
                   call = rlang::caller_env())
  }
  out
}

# Rows of `dat` that had been reported by `ref_date`, with a message that
# gives the number of rows set aside.
#' @keywords internal
.cut_as_of <- function(dat, r_col, ref_date) {
  reported <- !is.na(dat[[r_col]]) & dat[[r_col]] <= ref_date
  n_out <- sum(!reported)
  if (n_out > 0L) {
    cli::cli_inform(
      "Setting aside {n_out} record{?s} not reported by {format(ref_date)}."
    )
  }
  dat[reported, , drop = FALSE]
}
