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

#' Treat a factor level `NA` as a missing lineage
#'
#' [addNA()] makes `NA` a level of a factor, and [is.na()] is then `FALSE`
#' for the sequences of that level. The level is dropped, so that these
#' sequences are `NA`, as the functions that leave out missing lineages
#' expect. The other levels, used or not, are kept in their order.
#'
#' @param x The lineage column.
#' @return `x`, without a level `NA` if it is a factor.
#' @keywords internal
.drop_na_level <- function(x) {
  if (is.factor(x) && anyNA(levels(x))) {
    x <- factor(x, levels = levels(x)[!is.na(levels(x))],
                ordered = is.ordered(x))
  }
  x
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

#' Warn that the target lineage is not in the design data
#'
#' The warning lists up to ten lineages of the data and suggests the
#' closest one. It is not given when no sequence has a lineage, as there is
#' none to suggest; the estimators then warn about the missing lineages.
#'
#' @param design A `surv_design` object.
#' @param lineage Name of the target lineage.
#' @return `NULL`, invisibly. Called for the warning, of class
#'   `survinger_lineage_not_found`.
#' @keywords internal
.check_lineage_found <- function(design, lineage) {
  available_lineages <- unique(design$data[[design$col_lineage]])
  available_lineages <- available_lineages[!is.na(available_lineages)]
  if (length(available_lineages) > 0L && !lineage %in% available_lineages) {
    distances <- utils::adist(lineage, available_lineages)[1, ]
    closest <- available_lineages[which.min(distances)]
    avail_str <- paste(utils::head(sort(available_lineages), 10),
                       collapse = ", ")
    cli::cli_warn(c(
      "Lineage {.val {lineage}} not found in data.",
      "i" = "Available lineages: {avail_str}",
      "i" = "Did you mean {.val {closest}}?"
    ), class = "survinger_lineage_not_found")
  }
  invisible(NULL)
}

#' Give one warning for each kind of record left out
#'
#' Functions that call several estimators would repeat the warnings of
#' [.drop_missing_time()], [.drop_missing_lineage()] and
#' [.check_lineage_found()]. The warnings raised by `expr` are replaced by
#' one of each kind: those about lineages here, those about time values by
#' [.with_one_time_warning()]. Of the warnings that the target lineage is
#' not in the data, the first is given where it arises and the others are
#' dropped.
#'
#' @param expr Expression to evaluate.
#' @param combine Function that reduces the numbers of records of the
#'   warnings of one kind to one number, as in [.with_one_time_warning()].
#' @return The value of `expr`.
#' @keywords internal
.with_one_warning <- function(expr, combine = max) {
  n <- integer(0)
  not_found <- FALSE
  out <- .with_one_time_warning(
    withCallingHandlers(
      expr,
      survinger_lineage_not_found = function(w) {
        if (not_found) invokeRestart("muffleWarning")
        not_found <<- TRUE
      },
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
