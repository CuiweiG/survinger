# ============================================================
# Surveillance data simulator
# ============================================================

#' Simulate genomic surveillance data
#'
#' Generates synthetic surveillance datasets with realistic features:
#' multiple regions with unequal sequencing rates, multiple lineages
#' with time-varying prevalence, configurable reporting delays, and
#' multiple sample sources.
#'
#' @param n_regions Integer. Number of geographic regions. Default 5.
#' @param n_weeks Integer. Number of epiweeks. Default 26.
#' @param total_positive_per_week Integer. Mean total positive cases
#'   per week across all regions. Default 1000.
#' @param sequencing_rates Numeric vector of length `n_regions`.
#'   Per-region sequencing probability, greater than 0 and at most 1.
#'   If `NULL`, generated from a Beta distribution with realistic
#'   inequality. Default `NULL`.
#' @param lineage_dynamics Named list of functions, each taking a
#'   week number and returning a positive weight. If `NULL`, uses
#'   a default four-lineage scenario. Default `NULL`.
#' @param delay_params List with `mu` and `size` for negative binomial
#'   reporting delay. Default `list(mu = 10, size = 3)`.
#' @param sources Character vector of sample source types.
#'   Default `c("clinical", "wastewater", "sentinel")`.
#' @param source_weights Numeric vector (same length as `sources`).
#'   Default `c(0.7, 0.2, 0.1)`.
#' @param seed Integer or `NULL`. Random seed. Default `NULL`.
#' @param stratum_effects Persistent differences between regions in the
#'   lineage mix. `NULL` (default) for none; a single non-negative number,
#'   the standard deviation of effects drawn once per region and lineage
#'   from a normal distribution; or a numeric matrix with one row per
#'   region and one column per lineage. See Details.
#' @param as_of Date, or `NULL`. Reporting cut-off: only sequences with a
#'   report date on or before this date are returned. Default `NULL`, no
#'   cut-off.
#'
#' @details
#' In every week the lineage weights are scaled to proportions that are
#' common to all regions. The prevalences of a region in a week are these
#' proportions plus independent normal noise with standard deviation 0.02,
#' drawn anew for each region and week, so that without `stratum_effects`
#' no region differs from the others systematically.
#'
#' With `stratum_effects`, the common proportion of lineage `l` is first
#' multiplied by `exp(e[r, l])` in region `r` and the result is rescaled to
#' sum to 1; the weekly noise is added afterwards. The effects `e` are the
#' same in every week. They are differences in the log odds between
#' lineages, so adding a constant to a row changes nothing. Effects that
#' are related to the sequencing rates make the unweighted proportion
#' differ systematically from the proportion among all cases; effects
#' drawn at random are related to the rates only by chance.
#'
#' With `as_of`, `sequences` holds the records reported by that date, as a
#' data extract taken on that day would. Recent weeks are then incomplete
#' (right truncation). `truth` and `population` are not truncated: they
#' describe all sequences, including those reported later, so the
#' sequencing rates in `population` are the final ones.
#'
#' With the default `stratum_effects` and `as_of`, `sequences`,
#' `population` and `truth` for a given `seed` are the same as in earlier
#' versions, except for the `seq_rate` of a region without any sequence,
#' which was 0; see the `population` element below.
#'
#' Within a region, every case has the same probability of being
#' sequenced in every week, and sequences are independent of each other.
#' Without `as_of`, data simulated here therefore satisfy the assumptions
#' of the estimators of this package, and agreement with the simulated
#' truth does not show how the estimators behave when these assumptions
#' fail. With `as_of`, the share of cases that are present in `sequences`
#' is below the sequencing rate in `population` in recent weeks. The delay
#' does not depend on region or lineage, so weighted prevalences are not
#' biased by the cut-off, but the finite population correction of
#' `method = "horvitz_thompson"` then uses a rate that is too high.
#'
#' A rate of 0 in `sequencing_rates` is an error: the region would have no
#' sequences and a sequencing rate of 0, which [surv_design()] does not
#' accept. When positive rates draw no sequence by chance, which low rates
#' and few cases make possible, `sequences` has no rows but its usual
#' columns, and a warning is given. Such a table cannot be passed to
#' [surv_design()], which needs at least one row.
#'
#' @return A named list with elements:
#' \describe{
#'   \item{sequences}{Tibble of individual sequence records.}
#'   \item{population}{Tibble with one row per region. `seq_rate` is
#'     `n_sequenced / n_positive`, the share of the cases of the region
#'     that were sequenced. In a region in which no case was sequenced,
#'     which low rates and few cases make possible, it is the rate of the
#'     region in `sequencing_rates` instead, so that every rate is greater
#'     than 0, as [surv_design()] requires. `pop_total` is a double, as it
#'     can exceed the largest integer.}
#'   \item{truth}{Tibble of true lineage prevalence by region and week.}
#'   \item{parameters}{List of all input parameters. `stratum_effects` is
#'     the matrix of effects that was used, or `NULL`; `n_unreported` is
#'     the number of sequences left out because of `as_of`.}
#' }
#'
#' @examples
#' sim <- surv_simulate(n_regions = 3, n_weeks = 8, seed = 42)
#' head(sim$sequences)
#' sim$population
#'
#' # The first lineage is persistently more common in the region with the
#' # lowest sequencing rate; records are cut off on 2024-02-20.
#' effects <- matrix(0, nrow = 3, ncol = 4)
#' effects[3, 1] <- 1
#' sim2 <- surv_simulate(n_regions = 3, n_weeks = 8,
#'                       sequencing_rates = c(0.3, 0.1, 0.02),
#'                       stratum_effects = effects,
#'                       as_of = as.Date("2024-02-20"), seed = 42)
#' max(sim2$sequences$report_date)
#' sim2$parameters$n_unreported
#'
#' @export
surv_simulate <- function(n_regions = 5L,
                          n_weeks = 26L,
                          total_positive_per_week = 1000L,
                          sequencing_rates = NULL,
                          lineage_dynamics = NULL,
                          delay_params = list(mu = 10, size = 3),
                          sources = c("clinical", "wastewater", "sentinel"),
                          source_weights = c(0.7, 0.2, 0.1),
                          seed = NULL,
                          stratum_effects = NULL,
                          as_of = NULL) {

  checkmate::assert_count(n_regions, positive = TRUE)
  checkmate::assert_count(n_weeks, positive = TRUE)
  checkmate::assert_count(total_positive_per_week, positive = TRUE)
  checkmate::assert_list(delay_params)
  checkmate::assert_character(sources, min.len = 1L)
  checkmate::assert_numeric(source_weights, len = length(sources), lower = 0)
  if (!is.null(as_of)) {
    as_of <- as.Date(as_of)
    checkmate::assert_date(as_of, len = 1L, any.missing = FALSE)
  }

  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = globalenv()))
      get(".Random.seed", envir = globalenv()) else NULL
    on.exit({
      if (is.null(old_seed)) {
        rm(".Random.seed", envir = globalenv())
      } else {
        assign(".Random.seed", old_seed, envir = globalenv())
      }
    }, add = TRUE)
    set.seed(seed)
  }

  region_names <- paste0("Region_", LETTERS[seq_len(n_regions)])

  pop_shares <- stats::rgamma(n_regions, shape = 2, rate = 1)
  pop_shares <- pop_shares / sum(pop_shares)

  if (is.null(sequencing_rates)) {
    sequencing_rates <- stats::rbeta(n_regions, shape1 = 2, shape2 = 10)
    sequencing_rates <- pmax(sequencing_rates, 0.005)
    sequencing_rates <- pmin(sequencing_rates, 0.5)
  } else {
    checkmate::assert_numeric(sequencing_rates, len = n_regions,
                              lower = 0, upper = 1, any.missing = FALSE)
    if (any(sequencing_rates == 0)) {
      zero <- region_names[sequencing_rates == 0]
      cli::cli_abort(c(
        "Every element of {.arg sequencing_rates} must be positive.",
        "x" = "{.val {zero}} {?has/have} a rate of 0.",
        "i" = paste("A region with a rate of 0 has no sequences, and",
                    "{.fn surv_design} needs a rate above 0 for every",
                    "stratum.")
      ))
    }
  }
  names(sequencing_rates) <- region_names

  if (is.null(lineage_dynamics)) {
    lineage_dynamics <- list(
      "BA.5" = function(w) pmax(0.01, 0.6 * exp(-0.05 * w)),
      "XBB.1.5" = function(w) pmax(0.01, 0.3 * exp(-0.03 * (w - 5))),
      "BA.2.86" = function(w) {
        if (w < 8) 0.01 else 0.01 + 0.5 * stats::plogis((w - 15) / 3)
      },
      "Other" = function(w) 0.10
    )
  }
  lineage_names <- names(lineage_dynamics)
  n_lineages <- length(lineage_names)

  if (is.matrix(stratum_effects)) {
    checkmate::assert_matrix(stratum_effects, mode = "numeric",
                             nrows = n_regions, ncols = n_lineages,
                             any.missing = FALSE)
    if (!all(is.finite(stratum_effects))) {
      cli::cli_abort("{.arg stratum_effects} must be finite.")
    }
  } else if (!is.null(stratum_effects)) {
    checkmate::assert_number(stratum_effects, lower = 0, finite = TRUE)
    stratum_effects <- matrix(
      stats::rnorm(n_regions * n_lineages, 0, stratum_effects),
      nrow = n_regions, ncol = n_lineages
    )
  }
  if (!is.null(stratum_effects)) {
    dimnames(stratum_effects) <- list(region_names, lineage_names)
  }

  all_records <- vector("list", n_regions * n_weeks)
  truth_records <- vector("list", n_regions * n_weeks)
  idx <- 0L

  for (w in seq_len(n_weeks)) {
    week_start <- as.Date("2024-01-01") + (w - 1L) * 7L
    ew_label <- paste0(format(week_start, "%G"), "-W", format(week_start, "%V"))

    global_prev <- vapply(lineage_dynamics, function(f) f(w), numeric(1))
    global_prev <- global_prev / sum(global_prev)

    for (r in seq_len(n_regions)) {
      idx <- idx + 1L
      region <- region_names[r]
      n_positive <- max(1L, stats::rpois(1L, total_positive_per_week * pop_shares[r]))
      n_sequenced <- stats::rbinom(1L, n_positive, sequencing_rates[r])

      region_base <- global_prev
      if (!is.null(stratum_effects)) {
        # Shifted by the row maximum, which cancels in the rescaling, so
        # that large effects do not overflow exp().
        effect <- stratum_effects[r, ]
        region_base <- global_prev * exp(effect - max(effect))
        region_base <- region_base / sum(region_base)
      }
      region_prev <- region_base + stats::rnorm(n_lineages, 0, 0.02)
      region_prev <- pmax(region_prev, 0.001)
      region_prev <- region_prev / sum(region_prev)

      truth_records[[idx]] <- tibble::tibble(
        epiweek = ew_label, region = region,
        lineage = lineage_names, true_prevalence = region_prev,
        n_positive = n_positive, n_sequenced = n_sequenced
      )

      if (n_sequenced == 0L) next

      coll_dates <- week_start + sample(0:6, n_sequenced, replace = TRUE)
      delays <- stats::rnbinom(n_sequenced, mu = delay_params$mu, size = delay_params$size)
      all_records[[idx]] <- tibble::tibble(
        sequence_id = paste0("seq_", w, "_", r, "_", seq_len(n_sequenced)),
        region = region,
        source_type = sample(sources, n_sequenced, replace = TRUE,
                             prob = source_weights / sum(source_weights)),
        lineage = sample(lineage_names, n_sequenced, replace = TRUE,
                         prob = region_prev),
        collection_date = coll_dates,
        report_date = coll_dates + delays,
        epiweek = ew_label
      )
    }
  }

  sequences <- dplyr::bind_rows(all_records)
  n_drawn <- nrow(sequences)
  if (n_drawn == 0L) {
    cli::cli_warn(c(
      "No sequence was drawn.",
      "i" = paste("{.field sequences} has no rows; larger",
                  "{.arg sequencing_rates} or",
                  "{.arg total_positive_per_week} make this less likely.")
    ))
    # bind_rows() of no records has no columns
    sequences <- tibble::tibble(
      sequence_id = character(0), region = character(0),
      source_type = character(0), lineage = character(0),
      collection_date = as.Date(character(0)),
      report_date = as.Date(character(0)), epiweek = character(0)
    )
  }
  n_unreported <- 0L
  if (!is.null(as_of)) {
    reported <- sequences$report_date <= as_of
    n_unreported <- sum(!reported)
    sequences <- sequences[reported, , drop = FALSE]
  }
  if (n_drawn > 0L && nrow(sequences) == 0L) {
    cli::cli_abort("No sequence is reported by {.arg as_of} ({as_of}).")
  }
  truth <- dplyr::bind_rows(truth_records)

  pop_summary <- truth |>
    dplyr::group_by(.data$region) |>
    dplyr::summarise(
      n_positive_total = sum(.data$n_positive),
      n_sequenced_total = sum(.data$n_sequenced),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      n_positive = as.integer(.data$n_positive_total / n_lineages),
      n_sequenced = as.integer(.data$n_sequenced_total / n_lineages),
      # The share of the cases that were sequenced. A region in which no
      # case was sequenced gets its rate in `sequencing_rates`: a rate of 0
      # cannot be the sequencing rate of a design.
      seq_rate = dplyr::if_else(
        .data$n_sequenced > 0L,
        .data$n_sequenced / pmax(.data$n_positive, 1L),
        unname(sequencing_rates[.data$region])
      ),
      # a double: the value passes the largest integer at low rates
      pop_total = trunc(.data$n_positive / mean(sequencing_rates) * 10)
    ) |>
    dplyr::select("region", "n_positive", "n_sequenced", "seq_rate", "pop_total")

  list(
    sequences = sequences,
    population = pop_summary,
    truth = truth,
    parameters = list(
      n_regions = n_regions, n_weeks = n_weeks,
      total_positive_per_week = total_positive_per_week,
      sequencing_rates = sequencing_rates, delay_params = delay_params,
      sources = sources, source_weights = source_weights,
      seed = seed, lineage_names = lineage_names,
      stratum_effects = stratum_effects, as_of = as_of,
      n_unreported = n_unreported
    )
  )
}
