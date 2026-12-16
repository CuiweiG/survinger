#' Assert required columns exist in a data frame
#' @param df Data frame to check.
#' @param cols Character vector of required column names.
#' @param arg_name Name of the argument for error messages.
#' @return Invisible TRUE if all columns exist.
#' @keywords internal
.assert_columns_exist <- function(df, cols, arg_name = "data") {
  missing_cols <- setdiff(cols, names(df))
  if (length(missing_cols) > 0L) {
    msg <- paste0("Column(s) not found in `", arg_name, "`: ",
                  paste(missing_cols, collapse = ", "))
    cli::cli_abort(msg, call = rlang::caller_env())
  }
  invisible(TRUE)
}

#' Assert object inherits from surv_design
#' @param x Object to check.
#' @param arg_name Name for error messages.
#' @return Invisible TRUE.
#' @keywords internal
.assert_surv_design <- function(x, arg_name = "design") {
  if (!inherits(x, "surv_design")) {
    cli::cli_abort(
      "{.arg {arg_name}} must be a {.cls surv_design} object, not {.cls {class(x)[1]}}.",
      call = rlang::caller_env()
    )
  }
  invisible(TRUE)
}

#' Assert object inherits from a specific surv_* class
#' @param x Object to check.
#' @param cls Expected class name.
#' @param arg_name Name for error messages.
#' @return Invisible TRUE.
#' @keywords internal
.assert_surv_class <- function(x, cls, arg_name = deparse(substitute(x))) {
  if (!inherits(x, cls)) {
    cli::cli_abort(
      "{.arg {arg_name}} must be a {.cls {cls}} object, not {.cls {class(x)[1]}}.",
      call = rlang::caller_env()
    )
  }
  invisible(TRUE)
}

#' Check that sequencing rates are in (0, 1]
#'
#' A sequencing rate is the share of the cases of a stratum that are
#' sequenced, so it must be greater than 0 and at most 1. A rate above 1 by
#' no more than `1e-8`, as floating-point arithmetic can give, is set to 1.
#' Any other rate stops the call with an error that names the strata; when
#' a rate is 0, or `NaN` as from 0 / 0, the error also says what to do with
#' a stratum without sequences.
#'
#' @param rates Numeric vector of sequencing rates.
#' @param strata Labels of the strata of `rates`, from [.make_strata_key()].
#' @return `rates`, with the rates just above 1 set to 1.
#' @keywords internal
.validate_seq_rates <- function(rates, strata) {
  near_one <- is.numeric(rates) & !is.na(rates) & rates > 1 &
    rates <= 1 + 1e-8
  rates[near_one] <- 1
  bad <- !is.numeric(rates) | is.na(rates) | !is.finite(rates) |
    rates <= 0 | rates > 1
  if (any(bad)) {
    shown <- paste0(strata[bad], " (",
                    vapply(rates[bad], format, character(1)), ")")
    msg <- c(
      paste("{sum(bad)} strat{?um/a} ha{?s/ve} a sequencing rate that is",
            "not greater than 0 and at most 1: {shown}."),
      "i" = paste("A sequencing rate is the share of the cases of a stratum",
                  "that are sequenced.")
    )
    # A rate of 0, or 0 / 0, is what a stratum without sequences gets.
    no_seq <- is.numeric(rates) &&
      any(rates[bad] == 0 | is.nan(rates[bad]), na.rm = TRUE)
    if (no_seq) {
      msg <- c(msg, "i" = paste(
        "A stratum without sequences can be left out of {.arg population},",
        "or given the rate it is planned to have."
      ))
    }
    cli::cli_abort(msg, call = rlang::caller_env())
  }
  rates
}

#' Stop if a stratum has more than one entry
#' @param keys Labels of the strata of the rows of a table, or the names
#'   of a vector of rates, from [.make_strata_key()].
#' @param arg_name Name of the argument for the error message.
#' @param what What an entry is, for the error message.
#' @return Invisible TRUE if every label occurs once.
#' @keywords internal
.assert_unique_strata <- function(keys, arg_name, what = "row") {
  dups <- unique(keys[duplicated(keys)])
  if (length(dups) > 0L) {
    cli::cli_abort(c(
      paste("{length(dups)} strat{?um/a} {?has/have} more than one {what} in",
            "{.arg {arg_name}}: {.val {dups}}."),
      "i" = "{.arg {arg_name}} needs one {what} for each stratum."
    ), call = rlang::caller_env())
  }
  invisible(TRUE)
}
