#' Leave out sequences without a lineage
#'
#' A sequence whose lineage is missing cannot be counted for or against a
#' lineage.
#'
#' @param dat Data frame.
#' @param lin_col Name of the lineage column in dat.
#' @param warn Logical. Warn with the number of sequences left out.
#' @return dat without the rows whose lineage is missing.
#' @keywords internal
.drop_missing_lineage <- function(dat, lin_col, warn = TRUE) {
  untyped <- is.na(dat[[lin_col]])
  if (!any(untyped)) return(dat)
  if (warn) .warn_missing_lineage(sum(untyped))
  dat[!untyped, , drop = FALSE]
}

#' Warn that sequences without a lineage were left out
#' @param n Number of sequences.
#' @return Called for the warning, of class `survinger_missing_lineage`.
#' @keywords internal
.warn_missing_lineage <- function(n) {
  cli::cli_warn(
    c("{n} sequence{?s} with a missing lineage {?was/were} left out.",
      "i" = paste("Without a lineage, a sequence cannot be counted for or",
                  "against a lineage.")),
    class = "survinger_missing_lineage", n_missing = n
  )
}

#' Give one warning for each kind of record left out
#'
#' Functions that call several estimators would repeat the warnings of
#' [.drop_missing_time()] and [.drop_missing_lineage()]. The warnings raised
#' by `expr` are replaced by one of each kind: those about lineages here,
#' those about time values by [.with_one_time_warning()].
#'
#' @param expr Expression to evaluate.
#' @param combine Function that reduces the numbers of records of the
#'   warnings of one kind to one number, as in [.with_one_time_warning()].
#' @return The value of `expr`.
#' @keywords internal
.with_one_warning <- function(expr, combine = max) {
  n <- integer(0)
  out <- .with_one_time_warning(
    withCallingHandlers(
      expr,
      survinger_missing_lineage = function(w) {
        n <<- c(n, w$n_missing)
        invokeRestart("muffleWarning")
      }
    ),
    combine
  )
  if (length(n) > 0L) .warn_missing_lineage(combine(n))
  out
}
