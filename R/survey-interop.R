# ============================================================
# Interoperation with the survey package
# ============================================================

#' Convert a surveillance design to a survey design
#'
#' Builds a [survey::svydesign()] object from a `surv_design`, with the
#' strata and weights that [surv_lineage_prevalence()] uses, so that the
#' functions of the \pkg{survey} package can be applied to the same design.
#'
#' @param design A `surv_design` object.
#' @param time Character or `NULL`. Time aggregation that defines the
#'   periods: `"epiweek"` (default), `"month"`, `"date"` or a column name,
#'   as in [surv_lineage_prevalence()]. With `NULL` the periods are not
#'   part of the strata; see Details.
#' @param lineage Character or `NULL`. If given, sequences whose lineage is
#'   missing are left out, with a warning, as in [surv_lineage_prevalence()],
#'   and the column `surv_target` is added: 1 for a sequence of this
#'   lineage, 0 for one of another lineage.
#' @param fpc Logical. If `TRUE`, the population size of each stratum, its
#'   number of sequences divided by its sequencing rate, is passed to
#'   \pkg{survey} for a finite population correction of
#'   `1 - sequencing rate`. Default `FALSE`. It is an error when every
#'   stratum of the survey design has a population of one; see Details.
#'
#' @details
#' [surv_lineage_prevalence()] treats each period as a stratified simple
#' random sample of its own: the number of sequences in a stratum in a
#' period is taken as fixed, and the variance is computed within these
#' stratum-by-period cells. With `time` set, the survey design therefore
#' has one stratum per cell (`surv_stratum`), and a period is selected with
#' `subset()` or [survey::svyby()] on `surv_period`.
#'
#' What carries over:
#'
#' * the sequence records, one row and one sampling unit per sequence;
#' * the weights, `1 / sequencing rate` of the stratum (`surv_weight`);
#' * the strata, as stratum-by-period cells (`surv_stratum`);
#' * the sequencing rate of the stratum (`surv_rate`);
#' * with `fpc = TRUE`, the population size of each stratum of the survey
#'   design (`surv_fpc`): its number of sequences divided by the sequencing
#'   rate, so that the sampling fraction is the sequencing rate. Sizes are
#'   passed instead of the rates because \pkg{survey} reads a column
#'   without a value below 1 as sizes, which would fail when every rate
#'   is 1. \pkg{survey} cannot take the correction when every population
#'   size is 1, that is when every stratum of the survey design has one
#'   sequence and a sequencing rate of 1, and the function stops. Every case
#'   is then sequenced, so the Horvitz-Thompson standard error is 0;
#'   `fpc = FALSE` builds the design without the correction.
#'
#' On this design, [survey::svymean()] of `surv_target` in a period gives
#' the estimate and the standard error of `method = "hajek"` with
#' `fpc = FALSE`, and those of `method = "horvitz_thompson"` with
#' `fpc = TRUE`.
#'
#' What does not carry over:
#'
#' * Population shares. `method = "poststratified"` is not a property of
#'   the design; apply [survey::postStratify()] to a period to get it.
#' * Weights stored with [surv_set_weights()]. The estimators do not use
#'   them, and neither does this function.
#' * The intervals. `ci_lower` and `ci_upper` of
#'   [surv_lineage_prevalence()] are Wilson intervals on the Kish effective
#'   sample size, which no method of [survey::svyciprop()] reproduces; see
#'   [surv_design_ci()].
#' * The treatment of thin periods. \pkg{survey} stops when a stratum has
#'   one sampling unit, unless `options(survey.lonely.psu = "certainty")`
#'   is set, which gives such a cell no variance, as this package does.
#'   Periods with fewer than `min_obs` sequences are not flagged.
#' * Clustering, delay fits and the columns of the population table other
#'   than the sequencing rate. The design has no clusters: sequences from
#'   one laboratory or outbreak are treated as independent.
#'
#' With `time = NULL` the strata are those of the `surv_design` and the
#' periods are domains. Point estimates of a period are the same, but the
#' standard errors are not those of this package, because the domain
#' variance treats the number of sequences per period as random.
#'
#' Missing time values are treated as in [surv_lineage_prevalence()]. A
#' sequence whose time value is missing, for example one without a
#' collection date, cannot be assigned to a period: with `time` set, it is
#' left out of the survey design, and a warning gives the number of such
#' sequences. When no sequence has a time value, the design would have no
#' rows and the function stops. With `time = NULL` every sequence is kept.
#'
#' Missing lineages are treated as in [surv_lineage_prevalence()] as well.
#' With `lineage` given, a sequence whose lineage is missing cannot be
#' counted for or against the lineage: it is left out of the survey design,
#' and a warning gives the number of such sequences, counted among those
#' with a time value. [survey::svymean()] of `surv_target` in a period then
#' gives the estimate and the standard error of this package without
#' `na.rm = TRUE`; with `fpc = TRUE`, the population sizes are computed from
#' the sequences that are kept. When no sequence is left, the function
#' stops. Without `lineage`, sequences whose lineage is missing are kept.
#'
#' @return A `survey.design2` object as returned by [survey::svydesign()].
#'   Its data are the sequence records, without those whose time value is
#'   missing unless `time = NULL` and without those whose lineage is
#'   missing if `lineage` is given, with the added columns `surv_weight`,
#'   `surv_rate`, `surv_stratum`, `surv_period` (unless `time = NULL`),
#'   `surv_target` (if `lineage` is given) and `surv_fpc` (if `fpc = TRUE`).
#'
#' @seealso [surv_design()], [surv_lineage_prevalence()],
#'   [surv_design_ci()]
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 6,
#'                      total_positive_per_week = 4000, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' if (requireNamespace("survey", quietly = TRUE)) {
#'   old <- options(survey.lonely.psu = "certainty")
#'   des <- as_svydesign(d, lineage = "BA.5")
#'   print(survey::svyby(~surv_target, ~surv_period, des, survey::svymean))
#'   options(old)
#' }
#' surv_lineage_prevalence(d, "BA.5")$estimates[c("time", "prevalence", "se")]
#'
#' @export
as_svydesign <- function(design, time = "epiweek", lineage = NULL,
                         fpc = FALSE) {
  .assert_surv_design(design)
  checkmate::assert_string(time, null.ok = TRUE)
  checkmate::assert_string(lineage, null.ok = TRUE)
  checkmate::assert_flag(fpc)
  if (!requireNamespace("survey", quietly = TRUE)) {
    cli::cli_abort(
      "Package {.pkg survey} is needed for {.fn as_svydesign}."
    )
  }

  added <- c("surv_weight", "surv_rate", "surv_stratum", "surv_period",
             "surv_target", "surv_fpc")
  clash <- intersect(added, names(design$data))
  if (length(clash) > 0L) {
    cli::cli_abort(c(
      "The data already have {length(clash)} column{?s} named {.val {clash}}.",
      "i" = "{.fn as_svydesign} adds columns with these names."
    ))
  }

  # the warnings in the order of surv_lineage_prevalence()
  if (!is.null(lineage)) .check_lineage_found(design, lineage)

  dat <- .map_weights_to_obs(design)
  stratum <- .make_strata_key(dat, design$strata_vars)
  out <- as.data.frame(design$data)
  out$surv_weight <- dat$weight
  out$surv_rate <- dat$seq_rate
  if (is.null(time)) {
    out$surv_stratum <- stratum
  } else {
    resolved <- .resolve_time_column(dat, time, design$col_date_collected)
    period <- resolved$data[[resolved$col]]
    # as the estimators: a record without a time value is in no period
    dated <- !is.na(period)
    if (!any(dated)) {
      cli::cli_abort(c(
        paste("No sequence has a time value, so the survey design would",
              "have no rows."),
        "i" = "{.code time = NULL} builds the design without periods."
      ))
    }
    if (!all(dated)) {
      .warn_missing_time(sum(!dated))
      out <- out[dated, , drop = FALSE]
      rownames(out) <- NULL
    }
    out$surv_period <- period[dated]
    out$surv_stratum <- paste(stratum[dated], period[dated], sep = " | ")
  }
  if (!is.null(lineage)) {
    # as the estimators: a sequence without a lineage is left out
    typed <- !is.na(out[[design$col_lineage]])
    if (!any(typed)) {
      none <- if (is.null(time)) "No sequence" else
        "No sequence with a time value"
      cli::cli_abort(c(
        "{none} has a lineage, so the survey design would have no rows.",
        "i" = "Without {.arg lineage}, every sequence is kept."
      ))
    }
    if (!all(typed)) {
      .warn_missing_lineage(sum(!typed))
      out <- out[typed, , drop = FALSE]
      rownames(out) <- NULL
    }
    out$surv_target <- as.numeric(out[[design$col_lineage]] == lineage)
  }

  if (fpc) {
    # Population sizes, not sampling fractions: survey reads an fpc column
    # with no value below 1 as sizes, so rates that are all 1 would fail.
    n_cell <- stats::ave(out$surv_rate, out$surv_stratum, FUN = length)
    out$surv_fpc <- as.numeric(n_cell) / out$surv_rate
    if (nrow(out) > 0L && all(out$surv_fpc <= 1)) {
      cli::cli_abort(c(
        paste("{.pkg survey} cannot take a finite population correction",
              "when every stratum has a population of one."),
        "i" = paste("Every case is then sequenced, so the Horvitz-Thompson",
                    "standard error is 0."),
        "i" = paste("{.code fpc = FALSE} builds the design without the",
                    "correction.")
      ))
    }
    survey::svydesign(ids = ~1, strata = ~surv_stratum,
                      weights = ~surv_weight, fpc = ~surv_fpc, data = out)
  } else {
    survey::svydesign(ids = ~1, strata = ~surv_stratum,
                      weights = ~surv_weight, data = out)
  }
}


#' Design-based confidence intervals for a prevalence estimate
#'
#' Computes intervals from the prevalence and the design-based standard
#' error of a `surv_prevalence` object, with the formulas of
#' [survey::svyciprop()]. The \pkg{survey} package is not needed.
#'
#' @param x A `surv_prevalence` object from [surv_lineage_prevalence()] or
#'   [surv_naive_prevalence()].
#' @param method Character. `"logit"` (default) or `"beta"`; see Details.
#' @param conf_level Numeric or `NULL`. Confidence level. With `NULL`
#'   (default) the level stored in `x` is used.
#'
#' @details
#' The intervals stored in `x` are Wilson intervals on the Kish effective
#' sample size and do not use `se`. The intervals computed here do.
#'
#' `"logit"` is a t interval for the log odds, with standard error
#' `se / (p * (1 - p))`, transformed back to a proportion. It is the
#' `"xlogit"` method of [survey::svyciprop()], and agrees with its
#' `"logit"` method up to the convergence tolerance of the model fit that
#' the latter uses.
#'
#' `"beta"` is the interval of Korn and Graubard (1998): a
#' Clopper-Pearson interval on the effective sample size
#' `p * (1 - p) / se^2`, adjusted for the degrees of freedom. It is the
#' `"beta"` method of [survey::svyciprop()].
#'
#' The degrees of freedom of a period are the number of sequences minus
#' the number of strata with sequences in the period, as
#' [survey::degf()] gives for the design of that period; for a naive
#' estimate they are the number of sequences minus one. Sequences whose
#' lineage is missing are left out of the estimate and of both numbers.
#'
#' For a naive estimate, `se` is `sqrt(p * (1 - p) / n)`, as
#' [surv_naive_prevalence()] stores it. \pkg{survey} divides by `n - 1` for
#' a simple random sample, so its standard error is larger by the factor
#' `sqrt(n / (n - 1))`, and its intervals for an unstratified design with
#' equal weights are wider than the ones computed here by about that
#' factor.
#'
#' Both bounds are `NA` when the prevalence is `NA`, 0 or 1, when `se` is
#' zero, or when there are no degrees of freedom: the design-based variance
#' then carries no information about the uncertainty. The Wilson interval
#' in `x` remains available in these periods. The intervals inherit every
#' limit of `se`: a stratum with one sequence in a period contributes no
#' variance, and clustering is ignored.
#'
#' @return A tibble with one row per period and the columns `time`,
#'   `lineage`, `prevalence`, `se`, `df`, `ci_lower`, `ci_upper` and
#'   `ci_method`. It has no rows, and a warning is given, when `x` has no
#'   periods.
#'
#' @references
#' Korn, E. L. and Graubard, B. I. (1998). Confidence intervals for
#' proportions with small expected number of positive counts estimated
#' from survey data. *Survey Methodology*, 24, 193-201.
#'
#' @seealso [surv_lineage_prevalence()], [as_svydesign()]
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 6,
#'                      total_positive_per_week = 4000, seed = 1)
#' d <- surv_design(sim$sequences, ~ region,
#'                  sim$population[c("region", "seq_rate")], sim$population)
#' prev <- surv_lineage_prevalence(d, "BA.5")
#' surv_design_ci(prev)
#' surv_design_ci(prev, method = "beta")
#'
#' @export
surv_design_ci <- function(x, method = c("logit", "beta"),
                           conf_level = NULL) {
  .assert_surv_class(x, "surv_prevalence")
  method <- match.arg(method)
  if (is.null(conf_level)) conf_level <- x$conf_level
  checkmate::assert_number(conf_level, lower = 0.5, upper = 0.999)

  est <- x$estimates
  if (nrow(est) == 0L) {
    cli::cli_warn(c(
      "{.arg x} has no periods, so no interval is computed.",
      "i" = paste("The estimates of a design without time values or",
                  "without lineages have no rows.")
    ))
  }
  design <- x$design
  resolved <- .resolve_time_column(design$data, x$time_unit,
                                   design$col_date_collected)
  period <- resolved$data[[resolved$col]]
  if (identical(x$method, "naive")) {
    n_strata <- rep(1L, nrow(est))
  } else {
    stratum <- .make_strata_key(design$data, design$strata_vars)
    # the strata of the sequences that the estimate uses
    typed <- !is.na(design$data[[design$col_lineage]])
    cells <- tapply(stratum[typed], as.character(period[typed]),
                    function(s) length(unique(s)))
    n_strata <- as.integer(cells[as.character(est$time)])
  }

  p <- est$prevalence
  se <- est$se
  n <- est$n_obs
  df <- n - n_strata
  usable <- !is.na(p) & !is.na(se) & !is.na(df) & p > 0 & p < 1 &
    se > 0 & df >= 1
  lower <- rep(NA_real_, nrow(est))
  upper <- rep(NA_real_, nrow(est))
  alpha <- 1 - conf_level

  if (any(usable)) {
    pu <- p[usable]
    seu <- se[usable]
    dfu <- df[usable]
    if (method == "logit") {
      center <- log(pu / (1 - pu))
      half <- stats::qt(1 - alpha / 2, dfu) * seu / (pu * (1 - pu))
      lower[usable] <- stats::plogis(center - half)
      upper[usable] <- stats::plogis(center + half)
    } else {
      n_eff <- pu * (1 - pu) / seu^2 *
        (stats::qt(alpha / 2, n[usable] - 1) / stats::qt(alpha / 2, dfu))^2
      lower[usable] <- stats::qbeta(alpha / 2, n_eff * pu,
                                    n_eff * (1 - pu) + 1)
      upper[usable] <- stats::qbeta(1 - alpha / 2, n_eff * pu + 1,
                                    n_eff * (1 - pu))
    }
  }

  tibble::tibble(
    time = est$time, lineage = est$lineage, prevalence = p, se = se,
    df = as.numeric(df), ci_lower = lower, ci_upper = upper,
    ci_method = method
  )
}
