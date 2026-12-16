#' Convert Date vector to ISO epiweek strings (YYYY-Wnn)
#' @param dates Date vector.
#' @return Character vector of epiweek labels, `NA` for a missing date.
#' @keywords internal
.date_to_epiweek <- function(dates) {
  dates <- as.Date(dates)
  yr <- format(dates, "%G")
  wk <- format(dates, "%V")
  labels <- paste0(yr, "-W", wk)
  labels[is.na(dates)] <- NA_character_
  labels
}

#' Leave out records without a time value
#'
#' A record whose time value is missing cannot be assigned to a period.
#'
#' @param dat Data frame.
#' @param time_col Name of the time column in dat.
#' @param warn Logical. Warn with the number of records left out.
#' @return dat without the rows whose time value is missing.
#' @keywords internal
.drop_missing_time <- function(dat, time_col, warn = TRUE) {
  undated <- is.na(dat[[time_col]])
  if (!any(undated)) return(dat)
  if (warn) .warn_missing_time(sum(undated))
  dat[!undated, , drop = FALSE]
}

#' Warn that records without a time value were left out
#' @param n Number of records.
#' @return Called for the warning, of class `survinger_missing_time`.
#' @keywords internal
.warn_missing_time <- function(n) {
  cli::cli_warn(
    c("{n} record{?s} with a missing time value {?was/were} left out.",
      "i" = "Without a time value, a record cannot be assigned to a period."),
    class = "survinger_missing_time", n_missing = n
  )
}

#' Give one warning for the records without a time value
#'
#' Functions that call several estimators would repeat the warning of
#' [.drop_missing_time()]. The warnings raised by `expr` are replaced by one.
#'
#' @param expr Expression to evaluate.
#' @param combine Function that reduces the numbers of records of the
#'   warnings to one number: `max` when the calls use the same records,
#'   `sum` when they use separate ones.
#' @return The value of `expr`.
#' @keywords internal
.with_one_time_warning <- function(expr, combine = max) {
  n <- integer(0)
  out <- withCallingHandlers(
    expr,
    survinger_missing_time = function(w) {
      n <<- c(n, w$n_missing)
      invokeRestart("muffleWarning")
    }
  )
  if (length(n) > 0L) .warn_missing_time(combine(n))
  out
}

#' Resolve user-specified time column
#'
#' Handles "epiweek", "month", "date", or a literal column name.
#'
#' @param dat Data frame.
#' @param time User specification string.
#' @param date_col Name of the date column in dat.
#' @return List with data (possibly modified) and col (column name).
#' @keywords internal
.resolve_time_column <- function(dat, time, date_col) {
  if (identical(time, "epiweek")) {
    if (!"epiweek" %in% names(dat)) {
      dat[["epiweek"]] <- .date_to_epiweek(dat[[date_col]])
    }
    return(list(data = dat, col = "epiweek"))
  }
  if (identical(time, "month")) {
    if (!"month" %in% names(dat)) {
      dat[["month"]] <- format(as.Date(dat[[date_col]]), "%Y-%m")
    }
    return(list(data = dat, col = "month"))
  }
  if (identical(time, "date")) {
    return(list(data = dat, col = date_col))
  }
  if (time %in% names(dat)) {
    return(list(data = dat, col = time))
  }
  cli::cli_abort(
    c("Time specification {.val {time}} not recognized.",
      "i" = "Use {.val epiweek}, {.val month}, {.val date}, or a column name."),
    call = rlang::caller_env()
  )
}
