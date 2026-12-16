# Shared test fixtures - auto-loaded by testthat

make_test_data <- function(n_regions = 3, n_weeks = 4, seed = 42) {
  withr::local_seed(seed)
  regions <- paste0("Region_", LETTERS[seq_len(n_regions)])
  lineages <- c("BA.5", "XBB.1.5", "BA.2.86", "Other")
  sources <- c("clinical", "wastewater", "sentinel")
  records <- vector("list", n_regions * n_weeks)
  idx <- 0L
  for (w in seq_len(n_weeks)) {
    week_start <- as.Date("2024-01-01") + (w - 1L) * 7L
    for (r in seq_len(n_regions)) {
      idx <- idx + 1L
      n <- sample(20:50, 1L)
      records[[idx]] <- tibble::tibble(
        sequence_id = paste0("s_", w, "_", r, "_", seq_len(n)),
        region = regions[r],
        source_type = sample(sources, n, replace = TRUE, prob = c(.7, .2, .1)),
        lineage = sample(lineages, n, replace = TRUE, prob = c(.4, .3, .2, .1)),
        collection_date = week_start + sample(0:6, n, replace = TRUE),
        report_date = week_start + sample(0:6, n, replace = TRUE) +
          stats::rnbinom(n, mu = 10, size = 3)
      )
    }
  }
  sequences <- dplyr::bind_rows(records)
  seq_rates <- c(0.10, 0.02, 0.005)[seq_len(n_regions)]
  n_pos <- c(500, 300, 200)[seq_len(n_regions)] * n_weeks
  population <- tibble::tibble(
    region = regions, n_positive = n_pos,
    n_sequenced = as.integer(n_pos * seq_rates),
    seq_rate = seq_rates,
    pop_total = c(50000, 30000, 20000)[seq_len(n_regions)]
  )
  list(sequences = sequences, population = population)
}

# Hand-made design with one row of `population` per stratum. `targets` is a
# named list giving, per stratum, a 0/1 vector that marks the sequences of
# the lineage "target"; `n_positive` gives the stratum sizes. The weight of a
# stratum is its size over its number of sequences, so multiplying
# `n_positive` by a constant multiplies every weight by that constant.
# All sequences are collected on the same day and fall in one period.
make_stratified_design <- function(targets, n_positive, delays = NULL) {
  n_sequenced <- lengths(targets, use.names = FALSE)
  sequences <- data.frame(
    region = rep(names(targets), n_sequenced),
    lineage = ifelse(unlist(targets, use.names = FALSE) == 1,
                     "target", "other"),
    collection_date = as.Date("2024-01-01")
  )
  if (!is.null(delays)) {
    sequences$report_date <- sequences$collection_date + delays
  }
  population <- data.frame(
    region = names(targets),
    n_positive = n_positive,
    n_sequenced = n_sequenced
  )
  surv_design(sequences, ~ region, ~ n_sequenced / n_positive, population,
              date_reported = if (is.null(delays)) NULL else "report_date")
}

# Design for delay tests, with one region per distinct value of `region`
# and one record per element of `collection_day` and `delay`: days from
# 2024-01-01 to collection and from collection to report.
make_delay_design <- function(collection_day, delay, region = "A",
                              lineage = "x") {
  origin <- as.Date("2024-01-01")
  sequences <- data.frame(
    region = region,
    lineage = lineage,
    collection_date = origin + collection_day,
    report_date = origin + collection_day + delay
  )
  population <- data.frame(region = sort(unique(sequences$region)),
                           seq_rate = 0.5)
  surv_design(sequences, ~ region, population, population)
}

# Poisson delay fit with the given means: a pooled fit for an unnamed
# `lambda`, otherwise one stratum of `strata_var` per name.
make_poisson_delay_fit <- function(lambda, strata_var = "region") {
  stratified <- !is.null(names(lambda))
  new_surv_delay_fit(
    distribution = "poisson",
    parameters = tibble::tibble(
      stratum = if (stratified) names(lambda) else "all",
      distribution = "poisson",
      lambda = unname(lambda),
      converged = TRUE
    ),
    strata = if (stratified) strata_var else NULL,
    data_summary = list(n = NA_integer_, mean_delay = NA_real_,
                        median_delay = NA_real_),
    diagnostics = list()
  )
}

# Copy of a pooled delay fit with one identical row of parameters for each
# value of the column `strata_var` of the design data.
repeat_delay_fit <- function(fit, design, strata_var) {
  strata <- sort(unique(as.character(design$data[[strata_var]])))
  fit$parameters <- fit$parameters[rep(1L, length(strata)), ]
  fit$parameters$stratum <- strata
  fit$strata <- strata_var
  fit
}

# The delay estimator of versions up to 0.1.1: probabilities proportional
# to the sum of 1 / F(T) over the records with each delay, iterated from
# the uniform distribution. Returns the distribution function for delays
# 0 to `max_delay`.
ipw_delay_cdf <- function(delays, trunc_times, max_delay) {
  pmf <- rep(1 / (max_delay + 1), max_delay + 1)
  for (iter in seq_len(50)) {
    included <- cumsum(pmf)[pmin(trunc_times + 1L, max_delay + 1L)]
    new_pmf <- as.numeric(tapply(
      1 / pmax(included, 1e-10),
      factor(delays, levels = 0:max_delay), sum, default = 0
    ))
    new_pmf <- new_pmf / sum(new_pmf)
    if (max(abs(new_pmf - pmf)) < 1e-8) break
    pmf <- new_pmf
  }
  cumsum(pmf)
}
