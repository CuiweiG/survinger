# Changelog

## survinger 0.1.2

- A sequencing rate must now be greater than 0 and at most 1.
  [`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md)
  and
  [`surv_update_rates()`](https://cuiweig.github.io/survinger/reference/surv_update_rates.md)
  stop when a rate is missing, not finite, 0 or below, or above 1, and
  name the strata with their rates; a rate above 1 by at most 1e-8, as
  floating-point arithmetic can give, is taken as 1. When a rate is 0,
  or `NaN` as from 0 / 0, the error also says that a stratum without
  sequences can be left out of `population` or given the rate it is
  planned to have. Before, rates of 0 or below were set to 0.001, and
  rates above 1, including `Inf`, to 1, with a warning, so that such
  strata got weights that did not follow from the data.

- [`surv_simulate()`](https://cuiweig.github.io/survinger/reference/surv_simulate.md)
  now stops when a value of `sequencing_rates` is 0, and names the
  regions: such a region has no sequences and a sequencing rate of 0,
  which
  [`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md)
  no longer accepts. Before, it stopped only when every rate was 0. A
  region in which positive rates draw no sequence by chance now has its
  value in `sequencing_rates` as `seq_rate` in `population`, so that
  every rate there is greater than 0; before, it had 0. Otherwise the
  simulated sequences, population and truth for a given seed are
  unchanged.

- [`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md)
  now stops, naming the strata, when `population` has more than one row
  for a stratum, or `sequencing_rate` more than one row or element.
  Before, duplicated rows gave the stratum two rows in the design, and
  the estimators then stopped with the error “Each row in `x` must match
  at most 1 row in `y`”; of duplicated elements of a named vector, the
  first was used.

- [`surv_update_rates()`](https://cuiweig.github.io/survinger/reference/surv_update_rates.md)
  now stops, naming the strata, when `new_rates` has no rate for a
  stratum of the design or more than one. Before, a missing stratum gave
  the error “Sequencing rates contain NA values”; a stratum with several
  rows in a data frame got as many rows in the design, and of duplicated
  elements of a named vector, the first was used.

- A factor level `NA` in the lineage column, as made by
  [`addNA()`](https://rdrr.io/r/base/factor.html), is now a missing
  lineage, as an `NA` value is:
  [`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md)
  drops the level from the stored data, so every function leaves such
  sequences out, with the warning about missing lineages. Before, they
  were counted as sequences of none of the lineages, so they entered the
  denominators of the estimates, and
  [`print()`](https://rdrr.io/r/base/print.html) of a design and
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  counted the level as a lineage.

- When no sequence has a lineage and the lineage column is a factor,
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  and
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md)
  no longer take the first level of the factor as the target lineage:
  the target is missing, as for a character column. A level without
  sequences is never taken as the default target.

- [`as_svydesign()`](https://cuiweig.github.io/survinger/reference/as_svydesign.md)
  with `lineage` now leaves out sequences with a missing lineage, with a
  warning, as
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  does, so that
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  gives the estimate and standard error of every period without `na.rm`;
  when no sequence is left, the function stops with a message that says
  so. In 0.1.1.1 such sequences had `surv_target` `NA`, and `svymean()`
  with `na.rm = TRUE` gave the same estimate but in general another
  standard error.

- A lineage that is not in the data now gives one warning per call, of
  class `survinger_lineage_not_found`. Before, functions that run
  several estimators gave it several times: four times in
  [`surv_sensitivity()`](https://cuiweig.github.io/survinger/reference/surv_sensitivity.md)
  (five with `delay_fit`), twice in
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  and
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md),
  and once per group in
  [`surv_prevalence_by()`](https://cuiweig.github.io/survinger/reference/surv_prevalence_by.md),
  which also warned for every group without the lineage when other
  groups had it. Such a group still gets estimates of 0, now without a
  warning.

- [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)
  now gives its warnings in the order of
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md):
  the warning about sequences with a missing lineage comes before the
  warning that no sequence of the requested lineage was found. Before,
  it came after it.

- [`surv_set_weights()`](https://cuiweig.github.io/survinger/reference/surv_set_weights.md)
  is deprecated and will be removed in survinger 0.2.0. It still stores
  the weights, but every call gives a deprecation warning that says so,
  that the weights do not enter any estimate, since the estimators
  compute the weights from the sequencing rates, and that
  [`surv_update_rates()`](https://cuiweig.github.io/survinger/reference/surv_update_rates.md)
  changes the rates. Its help page marks it as deprecated.

- The `bootstrap_n` argument of
  [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)
  is deprecated: a value above 0 gives a deprecation warning that no
  bootstrap is implemented and that the delta-method standard error is
  returned. The help page says that the argument is ignored, and that
  the standard error does not include the uncertainty of the fitted
  delay distribution.

- Names added in 0.1.1.1 now use American spelling, as the rest of the
  package does: the `diagnostics$method` of a search within a budget is
  `"exact_pareto_dynamic_program"`, and the total cost is
  `constraints$realized_cost`.

- [`print()`](https://rdrr.io/r/base/print.html) of a delay fit now
  labels the mean delay “Mean observed delay” and says that it is not
  corrected for truncation: it is the mean of the delays in the data,
  which is in general below the mean of the fitted distribution when
  recent records are not yet reported. The help pages of
  [`surv_estimate_delay()`](https://cuiweig.github.io/survinger/reference/surv_estimate_delay.md)
  (`data_summary`) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html)
  (`mean_delay` and `median_delay`) say the same.

- [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md)
  now labels the mean absolute difference between the weighted and the
  naive estimates “Mean \|weighted - naive\| difference” instead of
  “Mean \|weighted - naive\| bias”, as the difference is not an estimate
  of bias. The help pages of
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md)
  (`mean_bias`) and
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  (`mean_abs_bias_pp`) say the same; the names of the element and the
  column are unchanged.

- The notes of
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md)
  on the inequality of the sequencing rates now only classify it, and
  its help page gives the cut-offs: high for a Gini coefficient above
  0.4, moderate above 0.2, low otherwise. The notes used to say that
  design weighting was essential or recommended, or that naive estimates
  might be acceptable, which also depends on how much the lineage mix
  differs between strata. The help page no longer calls the report
  comprehensive and says what it prints.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a delay
  fit now shows every stratum of a stratified fit, one panel per
  stratum, and the delays from 0 to the `max_delay` of the fit. Before,
  it showed the first stratum only, for delays of 0 to 60 days.

- The help page of
  [`surv_table()`](https://cuiweig.github.io/survinger/reference/surv_table.md)
  no longer says that the table is shown automatically in R Markdown
  documents. It is not: printing a result in a chunk uses its
  [`print()`](https://rdrr.io/r/base/print.html) method, and the table
  is shown by passing the result of
  [`surv_table()`](https://cuiweig.github.io/survinger/reference/surv_table.md)
  to a function such as
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html).

- Help pages now also say: which population column gives the stratum
  shares of
  [`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md)
  and
  [`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
  (`n_positive`, else `pop_total`, else equal shares) and of the
  post-stratified estimator of
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  (`pop_total` first), and that the two differ when both columns exist
  and are not proportional; that the strategies `"equal"` and
  `"proportional"` of
  [`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
  ignore `min_per_stratum` and `budget`; how sequences with a missing
  lineage are counted by
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md),
  [`surv_detection_probability()`](https://cuiweig.github.io/survinger/reference/surv_detection_probability.md),
  [`surv_power_curve()`](https://cuiweig.github.io/survinger/reference/surv_power_curve.md)
  and `surv_estimate(correct_delay = TRUE)`; and, for
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md),
  that `horizon` only sets the column `is_nowcast` and that each period
  uses the reporting probability at the median collection date of its
  records.

- With few sequences per stratum, the exact allocations of 0.1.1.1 can
  differ more from the rounded ones than its NEWS entry said: on a grid
  of 2892 cases with 10 sequences per stratum, `"min_mse"` differed by
  up to 6 sequences.

- Suggests no longer lists MASS, Matrix, nloptr, scales, tidyr and
  vctrs, which no code, test or vignette used; scales and tidyr are used
  only by the scripts in `data-raw/`, which are not part of the package.
  The package description says “right-truncated” instead of
  “right-censored” reporting data, and that the standard errors treat
  the fitted delay distribution as known.

- The three README figures are redrawn with the current version by the
  scripts in `data-raw/`, and their labels no longer call the example
  data real or the difference between the naive and the design-weighted
  estimates an error or a bias, and the panels of the first figure are
  labeled “Naive count” and “Design-weighted estimate” instead of
  “Without survinger” and “With survinger”. The first figure, drawn by
  `data-raw/make_necessity_figures.R`, now shows the COG-UK example, in
  which the two estimates differ by at most 1.9 percentage points. The
  simulation figure now plots the mean absolute error against the Gini
  coefficient of the simulated sequencing rates instead of against a
  parameter of their distribution, and the README gives its recomputed
  values. The folder `vignettes/figures` is removed, 1.4 MB in all: it
  held the six figures of the ECDC case study, its allocation figure
  among them, made with an earlier version by a script that is no longer
  in the repository, and 16 figures that no vignette, the README or the
  pkgdown site used. The text of the case study gives the values
  computed by the current version, and the scripts in `data-raw/` no
  longer write figures to that folder.

- The ECDC example in the README and in
  [`vignette("real-world-ecdc")`](https://cuiweig.github.io/survinger/articles/real-world-ecdc.md)
  now uses only the rows that ECDC takes from GISAID, without the cap of
  200 records per country, week and variant. Earlier versions counted
  most sequences twice, once from GISAID and once from TESSy, and the
  cap changed the shares between countries and variants. The example now
  has 115,799 records instead of 99,093, and XBB.1.5-like+F456L replaces
  BQ.1 among its variant groups. The numbers and the figure are
  recomputed.

- The vignettes now say what their output shows. In the example data the
  nowcast adds less than one sequence to any week and the delay-adjusted
  prevalence differs from the design-weighted one by less than 0.0001;
  the introduction no longer calls the gap between the weighted and the
  naive estimates a bias, since the simulated regions have the same
  lineage mix apart from noise; and the allocation vignette says how
  long a search within a budget takes. The README comparison table now
  lists what survey, the allocation packages stratallo, optimall and
  PracTools, and the nowcasting packages baselinenowcast, surveillance,
  NobBS and epinowcast do better, and the README says that the
  estimators have not yet been validated against known truth in a
  systematic simulation study. The README now says that the coverage of
  Wilson intervals dips for proportions very near 0 or 1, instead of
  saying that it stays close to nominal there, and the README, the
  vignettes and the help pages of
  [`theme_survinger()`](https://cuiweig.github.io/survinger/reference/theme_survinger.md),
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md),
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md),
  [`surv_sensitivity()`](https://cuiweig.github.io/survinger/reference/surv_sensitivity.md)
  and
  [`surv_power_curve()`](https://cuiweig.github.io/survinger/reference/surv_power_curve.md)
  no longer describe the package in promotional terms.

- The validation tests now compute the Wilson interval with the function
  the estimators use, check it against
  [`prop.test()`](https://rdrr.io/r/stats/prop.test.html) and check its
  exact coverage over a grid of sample sizes and prevalences; the
  comparison with
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  uses a tolerance of 1e-8 for the estimates and standard errors of
  every period.

## survinger 0.1.1.1

CRAN release: 2026-12-18

- Released on CRAN on 18 December 2026.
- `surv_lineage_prevalence(method = "horvitz_thompson")` reported a
  standard error that was too small. The stratified variance divided
  `var(w * y)` by `n_h - 1` a second time, so `se` was low by a factor
  of about `sqrt(n_h - 1)` in versions 0.1.0 and 0.1.1. The prevalence
  estimates were not affected, nor were the Wilson intervals
  (`ci_lower`, `ci_upper`), which use the Kish effective sample size,
  nor the default Hajek and the post-stratified estimators. The
  corrected standard error also changes the Horvitz-Thompson rows of
  [`surv_sensitivity()`](https://cuiweig.github.io/survinger/reference/surv_sensitivity.md);
  [`surv_design_effect()`](https://cuiweig.github.io/survinger/reference/surv_design_effect.md)
  and [`glance()`](https://generics.r-lib.org/reference/glance.html) for
  Horvitz-Thompson fits;
  [`surv_prevalence_by()`](https://cuiweig.github.io/survinger/reference/surv_prevalence_by.md)
  and
  [`surv_estimate()`](https://cuiweig.github.io/survinger/reference/surv_estimate.md)
  with `method = "horvitz_thompson"`; and the `design_component` of
  `surv_adjusted_prevalence(prevalence_method = "horvitz_thompson")`.
- New tests check the Horvitz-Thompson standard error against the
  stratified design-based variance and
  [`survey::svytotal()`](https://rdrr.io/pkg/survey/man/surveysummary.html),
  and the Hajek estimate and standard error against
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html).
- `surv_lineage_prevalence(method = "poststratified")` gave estimates
  that were too low, and overstated `effective_n`, in periods in which a
  stratum had no sequences: the population shares were taken over all
  strata, but only the observed strata entered the sum. The shares are
  now taken over the strata observed in the period, and `effective_n`
  uses the same shares. A row is flagged `"missing_strata"` instead of
  `"ok"` when a stratum with sequences in other periods has none in that
  period, and one warning gives the number of such periods and names up
  to five of them. Strata with no sequences in the design at all, for
  example after
  [`surv_filter()`](https://cuiweig.github.io/survinger/reference/surv_filter.md),
  are left out of the shares without a flag. This also changes the
  post-stratified rows of
  [`surv_sensitivity()`](https://cuiweig.github.io/survinger/reference/surv_sensitivity.md),
  and
  [`surv_estimate()`](https://cuiweig.github.io/survinger/reference/surv_estimate.md),
  [`surv_prevalence_by()`](https://cuiweig.github.io/survinger/reference/surv_prevalence_by.md)
  and the `design_component` of
  [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)
  with this method. With `by` set to a stratification variable,
  `surv_prevalence_by(method = "poststratified")` multiplied each
  estimate by the share of its group in the population; it now gives the
  proportion within the group.
- `surv_lineage_prevalence(method = "poststratified")` now stops when
  the population column it uses (`pop_total`, else `n_positive`) has
  missing, infinite or negative values, sums to zero, or is zero for a
  stratum with sequences. Before, it returned `NA` or `NaN` estimates,
  or estimates from negative shares, flagged `"ok"`; the sequences of a
  stratum of size zero were left out of the estimate, which was 0 in a
  period with sequences from such strata only. In these cases
  [`surv_sensitivity()`](https://cuiweig.github.io/survinger/reference/surv_sensitivity.md)
  leaves out the post-stratified rows with a warning.
- The ECDC case study and the README now say what the example data are:
  records reconstructed from ECDC’s weekly aggregate counts, with
  collection dates within the week and reporting delays simulated. They
  are an illustration, not a validation against observed data. The
  figures were not regenerated; the text next to them says that their
  labels (“real data”, “estimation error”) predate this wording.
- `citation("survinger")` gives the CRAN DOI and the installed version.
- [`surv_set_weights()`](https://cuiweig.github.io/survinger/reference/surv_set_weights.md)
  now stops when a weight is missing, infinite or negative, or when all
  weights are zero. Missing, infinite and all-zero weights were accepted
  before.
- The help page of
  [`surv_set_weights()`](https://cuiweig.github.io/survinger/reference/surv_set_weights.md)
  now says that, in this version, the estimators compute the weights
  from the sequencing rates: weights set with
  [`surv_set_weights()`](https://cuiweig.github.io/survinger/reference/surv_set_weights.md)
  are stored and printed but do not change any estimate.
- New tests work through small two-stratum designs by hand: the Hajek,
  post-stratified and delay-adjusted estimates, standard errors and
  intervals do not change when every weight is multiplied by a constant,
  while the Horvitz-Thompson standard error does, through the finite
  population correction.
- [`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md)
  could return an allocation that did not sum to `total_capacity`. When
  `min_per_stratum` raised a stratum above its rounded target, the
  excess was removed in a fixed number of passes, and a pass that
  reached a stratum already at the minimum removed nothing: targets of
  8, 1 and 1 sequences out of 10 with a minimum of 2 gave 7, 2 and 2.
  For all three objectives the allocation now sums to `total_capacity`,
  with every stratum at or above `min_per_stratum`.
- `"min_mse"` and `"min_imbalance"` now return the integer allocation
  with the smallest value of their criterion among all allocations with
  this total and this minimum. They are found by marginal allocation:
  every stratum gets `min_per_stratum` sequences, and the remaining
  sequences are assigned one at a time to the stratum in which one more
  sequence lowers the criterion most. Before, real-valued targets were
  rounded, which could miss the minimum, in particular when the minimum
  per stratum applied. For example, with population shares of 0.6, 0.3,
  0.05 and 0.05, 20 sequences and a minimum of 3, `"min_imbalance"` now
  gives 10, 4, 3 and 3 sequences; earlier versions gave 11, 5, 3 and 3,
  which sum to
  22. Where the earlier allocation summed to `total_capacity`, the
      difference is small: in 3000 random cases with two to six strata
      and up to 200 sequences, it was at most one sequence per stratum
      for `"min_imbalance"`, and at most two for `"min_mse"` with the
      same lineage shares. `diagnostics$method` is `"exact_marginal"`
      instead of `"neyman_rounded"` and `"proportional_rounded"`, and
      the new `diagnostics$objective_value` is the value of the
      criterion.
- `"min_mse"` minimizes `sum(pi_h^2 * p_h * (1 - p_h) / n_h)`, the
  variance of the estimated share of `target_lineage` among positive
  cases, with `p_h = (y_h + 0.5) / (m_h + 1)`, where `y_h` of the `m_h`
  sequences of stratum `h` in the design data are of `target_lineage`; a
  stratum without sequences gets this smoothed share computed over all
  sequences. Before, the targets were proportional to
  `pi_h * sqrt(p_h * (1 - p_h) + 0.001)` with `p_h = y_h / m_h`, and
  0.01 for a stratum without sequences. By default `target_lineage` is
  now the most frequent lineage other than `"Other"`; before, it was the
  most frequent lineage, which could be `"Other"`. A `target_lineage`
  that is not in the design data is now an error, for every objective;
  before, it was accepted and its share was taken as 0 in every stratum
  with sequences. Sequences with a missing lineage are left out of `y_h`
  and `m_h`, and a stratum without a sequence whose lineage is known
  gets the smoothed share computed over all sequences that have one;
  before, one missing lineage value made the share of its stratum
  missing, and it was then taken as 0.01, as for a stratum without
  sequences.
- The `"proportional"` row of
  [`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
  now rounds the targets `pi_h * total_capacity` by largest remainders:
  each target is rounded down, and the sequences left over go to the
  strata with the largest fractional parts. Before, the targets were
  rounded to the nearest integer and any difference from the capacity
  was added to or taken from the largest strata. Each stratum is now
  within one sequence of its target. For the same shares, the allocation
  is the same as in earlier versions or differs from it by one sequence,
  rarely two, in some strata.
- `surv_optimize_allocation(objective = "max_detection")` gives
  different allocations from earlier versions. The objective was an
  inverse-prevalence rule, with more sequences for strata in which the
  most frequent lineage (or `target_lineage`) was less common, and it
  maximized no stated criterion. It now maximizes the probability of
  sequencing at least one copy of a variant that is present in one
  stratum only, which is stratum `h` with probability equal to its share
  `pi_h`, at prevalence `target_prevalence` among the sequences of that
  stratum: `sum(pi_h * (1 - (1 - target_prevalence)^n_h))`.
  `target_lineage` no longer affects this objective, and
  `diagnostics$method` is `"exact_marginal"` instead of
  `"detection_heuristic"`.
- The `detection_prob` column of
  [`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
  has different values from earlier versions. It was
  `1 - (1 - target_prevalence)^total_capacity`, the same number for
  every strategy. It is now the probability that `"max_detection"`
  maximizes, computed for the allocation of each strategy, so it differs
  between strategies and is no larger than the earlier value.
- Both allocation functions now take the stratum shares `pi_h` from the
  `n_positive` column of the population data, else from `pop_total`,
  else equal. These are the stratum weights of the share of a lineage
  among positive cases, the quantity that the default Hajek estimator
  estimates. Before,
  [`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md)
  took them from `pop_total` first, and
  [`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
  used equal shares whenever the population data had no `pop_total`
  column, so for a design with `n_positive` only, its `"proportional"`
  row and its `total_mse` and `imbalance` columns used other shares than
  the optimized allocations. Allocations and comparisons change for
  designs in which the shares of `pop_total` and `n_positive` differ.
  The allocation figure of the ECDC case study was made with the earlier
  version and was not regenerated; the text next to it gives the
  allocation of the current version.
- The `total_mse` column of
  [`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
  is now the criterion of `"min_mse"`, with the same smoothed `p_h`, for
  the `target_lineage` given in `...`, else for the most frequent
  lineage other than `"Other"`. It is `Inf` when a stratum with a
  positive term gets no sequences. Before, it used `p_h = y_h / m_h` for
  the most frequent lineage, `"Other"` included, whatever
  `target_lineage` was given, and counted a stratum without sequences as
  one with one sequence, so the `"min_mse"` row could have a larger
  `total_mse` than the other strategies.
- Both allocation functions stop, naming the column, when the population
  column they use has missing, infinite or negative values or sums to
  zero. Before, missing or infinite values or a sum of zero gave the
  error “missing value where TRUE/FALSE needed” and negative values were
  used as they were, except with `"max_detection"`, which did not use
  the shares.
  [`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
  now checks that `total_capacity` is a positive whole number and
  `target_prevalence` a number between 0 and 1, and
  `surv_optimize_allocation(objective = "max_detection")` checks
  `target_prevalence`.
- The `budget` and `cost_col` arguments of
  [`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md)
  now work together. `cost_col` names a column of the population data
  with the cost of one sequence in each stratum, and `budget` is the
  largest total cost of the allocation; without `cost_col` every
  sequence costs 1. Costs change the allocation only through `budget`.
  With a budget, the result is the allocation with the best value of the
  criterion among those that cost at most `budget`: the allocation found
  without a budget if it is within the budget (`diagnostics$method`
  `"exact_marginal_budget_nonbinding"`), else the result of a dynamic
  programming search (`"exact_pareto_dynamic_programme"`), whose run
  time grows quickly with `total_capacity` and, for the same number of
  sequences above the per-stratum minimum, with the number of strata. It
  is an error if every allocation costs more than `budget`, and if the
  cost column is missing or has values that are not finite and positive.
  With `cost_col` or `budget`, the allocation table has the columns
  `per_sequence_cost` and `allocated_cost`, and
  `constraints$realised_cost` is the total cost. Before, `budget` was
  accepted and never used, and `cost_col` divided the `"min_mse"`
  targets by the square root of the cost; a `cost_col` that was not a
  column was ignored.
- [`print()`](https://rdrr.io/r/base/print.html) for an allocation is
  headed “Sequencing Allocation” instead of “Optimal Sequencing
  Allocation”.
- The help pages of
  [`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md)
  and
  [`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
  give the formulas of the objectives and of the compared columns, the
  shares, the tie rules and how a budget is applied, and the allocation
  vignette describes the objectives, the shares, a budget and the
  comparison table accordingly.
- New tests compare every objective, with and without a budget and with
  a binding and a non-binding minimum, with the best of all integer
  allocations of up to 16 sequences to two to four strata; check the
  rounding of `"proportional"` against examples worked by hand and over
  a random grid of targets, capacities and minima; and check `total_mse`
  and `detection_prob` against their formulas.
- After `surv_estimate_delay(distribution = "nonparametric")`,
  [`surv_reporting_probability()`](https://cuiweig.github.io/survinger/reference/surv_reporting_probability.md)
  returned the same value for every `delta`, the fitted probability of a
  delay of 0 days: the fitted probabilities were stored as one row of
  `parameters` per delay, and only the first row was read. `parameters`
  now has one row per stratum, with the probabilities and the
  distribution function for delays 0 to `max_delay` in the list-columns
  `pmf` and `cdf`, and
  [`surv_reporting_probability()`](https://cuiweig.github.io/survinger/reference/surv_reporting_probability.md)
  returns the fitted distribution function at `delta`, and 1 above the
  largest observable delay. Nowcasts, adjusted prevalences and detection
  probabilities computed with a nonparametric fit change, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of such a fit
  shows the whole distribution instead of one bar. Code that read
  `parameters$pmf` or `parameters$cdf` as numeric columns must take the
  list element, for example `parameters$cdf[[1]]`.
- The nonparametric delay estimate is now the product-limit estimator
  for right-truncated data (Kalbfleisch and Lawless 1989; Lawless 1994):
  the reverse-time hazard `P(delay = d | delay <= d)` is estimated from
  the records collected at least `d` days before the reference date, and
  the distribution function is the product of one minus these hazards.
  Before, the probabilities were proportional to the sum of `1 / F(T)`
  over the records with each delay, iterated, where `T` is the number of
  days from collection to the reference date; this gives too much weight
  to short delays whenever some records have `T` below `max_delay`. In
  300 simulated data sets with 30 days of collection and negative
  binomial delays of mean 8, the largest error of the earlier
  distribution function was 0.12 to 0.16 and that of the new one 0.004
  to 0.034. The estimate is the distribution of the delay given that it
  is at most the largest observable delay, the smaller of `max_delay`
  and the largest `T`, which is in the new column `max_observable`. When
  no delay is hidden by truncation, both estimates are the empirical
  distribution of the delays. A warning is given when the share of the
  shortest delays is not identified.
- `ref_date` in
  [`surv_estimate_delay()`](https://cuiweig.github.io/survinger/reference/surv_estimate_delay.md)
  and
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  now makes an as-of analysis: records reported after `ref_date`, or
  without a report date, are set aside, and a message gives their
  number. Before, these records stayed in. The delay fit then used
  delays longer than the time to the reference date and returned other
  parameters than a fit to the records available on that date, or
  stopped with “function cannot be evaluated at initial parameters” when
  a record was collected after `ref_date`; the nowcast counted sequences
  that had not been reported yet and divided them by the reporting
  probability as well. The default reference dates are unchanged: for
  [`surv_estimate_delay()`](https://cuiweig.github.io/survinger/reference/surv_estimate_delay.md)
  the last report date among the records with a delay between 0 and
  `max_delay`, as its help page now says, and for
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  the last report date in the data. With them, the delay fit uses the
  same records as before, apart from those without a report date (see
  below), while the nowcast now sets aside the records without a report
  date, with a message, where before it counted them.
  [`print()`](https://rdrr.io/r/base/print.html) of a delay fit shows
  the reference date when records were set aside, and their number is in
  `diagnostics$n_set_aside`.
- [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)
  now works as of the reference date of `delay_fit`,
  `delay_fit$diagnostics$ref_date`: it uses the records collected and
  reported on or before that date, with a message that gives the number
  set aside, and computes the reporting probabilities and the
  `delay_component` at that date. Before, it used all records and the
  last report date in the data, whatever the date of the fit, so a fit
  as of an earlier date was applied to records that it had not seen.
  Results change when the reference date of the fit is before the last
  report date in the data, or when records have no report date. It is
  now an error if the design has no report date column, if no record has
  a report date or if no record is left; before, a design without any
  report date gave missing estimates with warnings from base R. The
  per-stratum counts of sequences follow the cut, so they agree with the
  records that are left; with `prevalence_method = "poststratified"`
  this matters for a stratum of population size zero whose records were
  all reported after the reference date, which stopped the function. The
  cut does not change the sequencing rates, which stay as the design
  computed them.
- [`surv_estimate_delay()`](https://cuiweig.github.io/survinger/reference/surv_estimate_delay.md)
  leaves out records without a report date. Before, one such record
  stopped the fit with “non-finite value supplied by `optim`”.
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  now stops when no record has a report date; before, it returned
  missing estimates with the warning “no non-missing arguments to max”.
- The parametric delay fits now truncate each delay at the smaller of
  `T` and `max_delay`: the likelihood of a delay `D` is
  `f(D) / F(min(T, max_delay))`, where `T` is the number of days from
  collection to the reference date. Before, it was `f(D) / F(T)`,
  although delays above `max_delay` are left out of the fit, so the
  fitted delays were too short whenever `max_delay` was below `T` for
  some records. In 200 simulated data sets with 4000 records collected
  over 60 days, Poisson delays with a mean of 8 days and
  `max_delay = 10`, the mean of the estimated Poisson mean was 8.01 with
  the new truncation and 7.07 with the old one. Parametric fits, and the
  nowcasts and adjusted prevalences computed with them, change whenever
  `T` is above `max_delay` for some records; the change is small when
  few delays are longer than `max_delay`.
- `surv_estimate_delay(strata = )` leaves out records with a missing
  value of a stratification variable, and a message gives their number;
  `data_summary$n` no longer counts them. Before, they were left out of
  the fits without a message but counted in `data_summary$n`.
- [`surv_reporting_probability()`](https://cuiweig.github.io/survinger/reference/surv_reporting_probability.md)
  now stops for a stratified delay fit when `stratum` is not given, and
  lists the strata. Before, it returned the value of the first stratum.
  `stratum` can also have one value per element of `delta`.
  [`surv_detection_probability()`](https://cuiweig.github.io/survinger/reference/surv_detection_probability.md)
  and
  [`surv_power_curve()`](https://cuiweig.github.io/survinger/reference/surv_power_curve.md)
  apply one reporting probability to every stratum, so with a stratified
  fit they now stop with a message that names the function and asks for
  a fit without strata, instead of using its first stratum.
- [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  and
  [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)
  now use a stratified delay fit by stratum. Before, they applied the
  delay distribution of the first stratum to all records, so a fit with
  `strata` gave the results of that one distribution. The nowcast is now
  the sum over delay strata of the observed count over the reporting
  probability of the stratum, with the variances added, and the adjusted
  prevalence gives each cell the reporting probability of its delay
  stratum. Both stop when a stratification variable of the fit is not in
  the design data, when a record has a missing value of one, or when a
  stratum in the data has no fitted delay. Results with a stratified fit
  change, also for `surv_sensitivity(delay_fit = )`; results with a fit
  without strata do not.
- [`surv_estimate_delay()`](https://cuiweig.github.io/survinger/reference/surv_estimate_delay.md)
  with two or more stratification variables leaves out combinations that
  have no records. Before, such a combination stopped the fit with an
  error or, for `"poisson"`, got a row with a mean delay of 200 days.
- `surv_nowcast_lineage(method = "em")` is deprecated: it gives a
  warning and returns the `"direct"` result. Its iteration started at
  its fixed point, so its estimates were those of `"direct"` already.
  Its standard error was that of `"direct"` divided by
  `sqrt(report_prob)`, which does not follow from the binomial model of
  the nowcast; standard errors and intervals from `"em"` are therefore
  narrower than before in incomplete periods. This also holds for the
  `delay_component` of
  `surv_adjusted_prevalence(nowcast_method = "em")`, whose method label
  now names `"direct"`, the method of that component, instead of `"em"`.
- The `bootstrap_n` argument of
  [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)
  was accepted and never used. A value above 0 now gives a warning that
  no bootstrap is implemented and that the delta-method standard error
  is returned, and the help page says that the argument is not used.
- [`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md)
  now stops when a stratum of the data has no row in `population`, and
  names the strata. Before, the sequences of such a stratum got a
  missing weight, and
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  returned `NA` estimates flagged `"ok"` for every period that had one.
  A stratum without a row in a `sequencing_rate` data frame is named as
  well; before, the error was “Sequencing rates contain NA values”.
- The help pages of
  [`surv_estimate_delay()`](https://cuiweig.github.io/survinger/reference/surv_estimate_delay.md),
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  and
  [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)
  give the estimators, their standard errors and what they assume,
  including that the adjusted prevalence takes the reporting probability
  of a cell at its median collection date, an approximation that can
  bias the most recent periods slightly. The delay vignette now says
  that a reporting probability common to all strata cancels out of a
  prevalence, that delays which differ between strata do not, how the
  standard error of the adjusted prevalence differs from that of
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md),
  and what the nonparametric fit estimates.
- The tests of the delay fits now constrain the estimates. Before, a
  relative tolerance of 3 accepted any mean delay between -20 and 40 for
  a true value of 10, and the nonparametric fit was only checked for a
  non-decreasing distribution function. The negative binomial parameters
  are now checked within about four standard errors, with and without
  truncation; the nonparametric estimate against an example worked by
  hand, the numerical maximum of the truncated likelihood and a
  simulated truncated sample; the parametric fits against simulated data
  in which `max_delay` is below the truncation time; as-of fits,
  nowcasts and adjusted prevalences against data cut by hand; and
  stratified nowcasts and adjusted prevalences against values computed
  by hand and
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html).
- New function
  [`as_svydesign()`](https://cuiweig.github.io/survinger/reference/as_svydesign.md)
  converts a `surv_design` to a
  [`survey::svydesign()`](https://rdrr.io/pkg/survey/man/svydesign.html)
  object, with one sampling unit per sequence, the weights
  `1 / sequencing rate`, and one stratum for each stratum and period,
  which is how
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  computes its variance. `fpc = TRUE` adds a finite population
  correction of `1 - sequencing rate`, passed to survey as the
  population size of each stratum (column `surv_fpc`, the number of
  sequences divided by the rate), which also works when every rate is 1,
  unless every stratum of the survey design then has one sequence:
  survey cannot take a correction when every population size is 1, and
  `as_svydesign(fpc = TRUE)` stops with a message that says so. Every
  case is then sequenced, the Horvitz-Thompson standard error is 0, and
  `fpc = FALSE` builds the design without the correction. On this design
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  returns the estimate and standard error of `method = "hajek"` in every
  period, and with `fpc = TRUE` those of `method = "horvitz_thompson"`.
  With `time = NULL` the strata are those of the design and the periods
  are domains; the point estimates are then the same and the standard
  errors are not. The help page lists what does not carry over:
  population shares, weights stored with
  [`surv_set_weights()`](https://cuiweig.github.io/survinger/reference/surv_set_weights.md),
  the Wilson intervals, the `min_obs` flag, clustering and delay fits.
  Sequences whose time value is missing, such as those without a
  collection date, are left out with a warning, as in
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md),
  unless `time = NULL`; when no sequence has a time value, the design
  would have no rows and the function stops with a message that says so.
  A sequence with a missing lineage has `surv_target` `NA`, while
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  leaves it out:
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  with `na.rm = TRUE` then gives the same estimate for its period and in
  general another standard error, unless such sequences are removed with
  [`surv_filter()`](https://cuiweig.github.io/survinger/reference/surv_filter.md)
  before the conversion. The function needs the survey package, which
  stays in Suggests.
- New function
  [`surv_design_ci()`](https://cuiweig.github.io/survinger/reference/surv_design_ci.md)
  computes confidence intervals from the prevalence and the design-based
  standard error of a `surv_prevalence` object: the logit interval
  (`"xlogit"` in
  [`survey::svyciprop()`](https://rdrr.io/pkg/survey/man/svyciprop.html))
  and the interval of Korn and Graubard (`"beta"`), with the number of
  sequences minus the number of observed strata as degrees of freedom.
  It returns a tibble and does not change the `ci_lower` and `ci_upper`
  columns of
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md),
  which remain Wilson intervals on the Kish effective sample size. The
  bounds are `NA` when the prevalence is 0 or 1, the standard error is
  zero or there are no degrees of freedom. For a naive estimate the
  standard error is `sqrt(p * (1 - p) / n)`, where survey divides by
  `n - 1`. For estimates without periods, the tibble has no rows and a
  warning is given.
- [`surv_simulate()`](https://cuiweig.github.io/survinger/reference/surv_simulate.md)
  gains two arguments. `stratum_effects` gives each region a persistent
  difference in the lineage mix, either drawn once per region and
  lineage with a given standard deviation or passed as a matrix; before,
  regions differed only by noise drawn anew every week, so simulated
  data could not show a systematic difference between the unweighted and
  the weighted proportion. `as_of` keeps only the sequences reported by
  a cut-off date, so that recent weeks are incomplete as in a data
  extract of that day; `truth` and `population` are not truncated. With
  the defaults, the simulated sequences, population and truth for a
  given seed are unchanged. Effects of any finite size are accepted.
  With `as_of`, fewer cases of the recent weeks are in the sequences
  than the sequencing rate in `population` says: the cut-off does not
  depend on region or lineage and does not bias weighted prevalences,
  but the finite population correction of `method = "horvitz_thompson"`
  then uses a rate that is too high.
- New tests compare, over all periods of simulated designs that include
  cells with one sequence and a period with an empty stratum: the Hajek
  and Horvitz-Thompson estimates and standard errors with
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html),
  the post-stratified ones with
  [`survey::postStratify()`](https://rdrr.io/pkg/survey/man/postStratify.html),
  and the intervals of
  [`surv_design_ci()`](https://cuiweig.github.io/survinger/reference/surv_design_ci.md)
  with
  [`survey::svyciprop()`](https://rdrr.io/pkg/survey/man/svyciprop.html).
  The stored Wilson intervals are not compared for agreement: a test
  records that they differ from the `"wilson"` method of
  [`survey::svyciprop()`](https://rdrr.io/pkg/survey/man/svyciprop.html),
  which uses another effective sample size.
- New vignette “Agreement with the survey package” shows these
  comparisons on simulated data. The data are simulated under the
  assumptions of the estimators, so the vignette shows that the two
  packages compute the same numbers, not how the estimators behave when
  sequencing rates are misreported or change over time, or when
  sequences are clustered.
- A column named `seq_rate` in the sequence data made
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  and the functions that call it
  ([`surv_estimate()`](https://cuiweig.github.io/survinger/reference/surv_estimate.md),
  [`surv_prevalence_by()`](https://cuiweig.github.io/survinger/reference/surv_prevalence_by.md)
  and
  [`surv_sensitivity()`](https://cuiweig.github.io/survinger/reference/surv_sensitivity.md)),
  [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md),
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  and
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md)
  stop with an error about incompatible sizes: joining the stratum rates
  to the data renamed both columns, so no weight could be computed. The
  weights now come from the sequencing rates of the design whatever the
  columns of the data are called, and such a column is left as it is in
  the design.
- [`surv_simulate()`](https://cuiweig.github.io/survinger/reference/surv_simulate.md)
  now stops when every value of `sequencing_rates` is 0: at least one
  rate must be positive. Before, it returned `sequences` as a table
  without rows or columns, with a warning about missing values from the
  conversion to integer, because the population sizes are divided by the
  mean sequencing rate. When positive rates draw no sequence by chance,
  the function returns its usual list, in which `sequences` has no rows
  and the usual columns, with one warning that no sequence was drawn;
  before, that table had no columns either. The help page says that such
  a table cannot be passed to
  [`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md),
  which needs at least one row. A missing value in `sequencing_rates` is
  now reported as an error in that argument; before, the call stopped
  later with “missing value where TRUE/FALSE needed”.
- `population$pop_total` of
  [`surv_simulate()`](https://cuiweig.github.io/survinger/reference/surv_simulate.md)
  is now a double. It was an integer, and `NA` with a warning about the
  conversion when the value passed the largest integer, which a mean
  sequencing rate below about 1.4e-4 with 30000 positive cases in a
  region reaches. The values themselves are unchanged.
- A sequence whose time value is missing, for example one without a
  collection date, cannot be assigned to a period and is now left out of
  every period, with one warning that gives the number of such
  sequences. Before, with `time = "month"`, `time = "date"` or a column
  as `time`, a single such sequence made the estimates of every period
  `NA`, with an inflated `n_obs` and the flag `"ok"`, in
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  and
  [`surv_naive_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_naive_prevalence.md);
  with `time = "epiweek"`, sequences without a collection date formed a
  period labeled `"NA-WNA"`. This holds for
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md),
  [`surv_naive_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_naive_prevalence.md),
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  and
  [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md),
  and so for
  [`surv_estimate()`](https://cuiweig.github.io/survinger/reference/surv_estimate.md),
  [`surv_prevalence_by()`](https://cuiweig.github.io/survinger/reference/surv_prevalence_by.md),
  [`surv_sensitivity()`](https://cuiweig.github.io/survinger/reference/surv_sensitivity.md),
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  and
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md),
  which give the warning once. The `epiweek` column that
  [`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md)
  adds to the data is `NA` for a sequence without a collection date, and
  [`surv_detection_probability()`](https://cuiweig.github.io/survinger/reference/surv_detection_probability.md)
  no longer counts such sequences as a week of their own when it divides
  the sequences by the number of weeks. When no sequence has a time
  value, the `estimates` of
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  and
  [`surv_naive_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_naive_prevalence.md)
  have their usual columns and no rows, and so has the table of
  [`surv_sensitivity()`](https://cuiweig.github.io/survinger/reference/surv_sensitivity.md);
  [`surv_prevalence_by()`](https://cuiweig.github.io/survinger/reference/surv_prevalence_by.md)
  gives a group without any time value one row with a missing `time`,
  `n_obs` 0 and missing estimates, as it does for a group with fewer
  than five sequences;
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  returns its row with a mean bias that is not a number; and
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md)
  says that no sequence has a collection date and that the bias is not
  available. Before, the estimates of such a design were a table without
  columns for every `time` other than `"epiweek"`.
- [`surv_prevalence_by()`](https://cuiweig.github.io/survinger/reference/surv_prevalence_by.md)
  stopped with an error about combining vectors of two types when a
  group had fewer than five sequences and the time values were dates,
  numbers or date-times: with `time = "date"`, or with a numeric,
  integer or date-time column as `time`. With a factor column the result
  had a character `time`. The row of such a group now has a missing
  `time` of the type of the time values, as has the row of a group
  without any time value. An unrecognized `time` now stops the call also
  when every group has fewer than five sequences, where it returned rows
  without estimates.
- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) of a `surv_design`
  in which no sequence has a collection date now say so. Before, they
  gave the warnings “no non-missing arguments to min” and “no
  non-missing arguments to max”. The `date_range` of the summary is then
  two missing dates.
- [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  now returns an empty nowcast, with a warning that names the cause,
  when no record to count has a time value, or when no record of the
  requested lineage has one while other records do. Before, such records
  were counted in a row of their own, labeled `"NA-WNA"` for epiweeks
  and with a missing `time` otherwise.
- [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  with a column as `time` now counts a record without a collection date
  in its period and takes the median collection date over the records
  that have one. Before, one such record made the nowcast of its whole
  period missing, with no warning. A period in which no record has a
  collection date still has a missing nowcast, and the function now
  warns about it.
- [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  now checks that `lineage` is one name or `NULL`. Before, a missing
  value gave one row with a missing `time` and missing estimates that
  counted every record, and a vector of several names was recycled along
  the records.
- A sequence whose lineage is missing cannot be counted for or against a
  lineage and is now left out, as a sequence without a time value is,
  with one warning that gives the number of such sequences among those
  with a time value. Before, a single such sequence made the estimates
  of its period `NA` in
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  and
  [`surv_naive_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_naive_prevalence.md),
  with the flag `"ok"`, and in
  [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md),
  and
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  with a `lineage` returned one more row, with a missing `time`, that
  counted these sequences. This holds for these four functions, and so
  for
  [`surv_estimate()`](https://cuiweig.github.io/survinger/reference/surv_estimate.md),
  [`surv_prevalence_by()`](https://cuiweig.github.io/survinger/reference/surv_prevalence_by.md),
  [`surv_sensitivity()`](https://cuiweig.github.io/survinger/reference/surv_sensitivity.md),
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  and
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md),
  which give the warning once;
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md)
  without a `lineage` counts every record, as before. When no sequence
  has a lineage, the results are those of a design without any time
  value: estimates with their usual columns and no rows, an empty
  nowcast with a warning that says why, one row for each group in
  [`surv_prevalence_by()`](https://cuiweig.github.io/survinger/reference/surv_prevalence_by.md),
  and a mean bias that is not a number in
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  and
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md).
  Before, the estimators warned that the lineage was not found and
  returned rows of `NA`, and
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  and
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md)
  stopped with an internal error unless a lineage was given.
  [`print()`](https://rdrr.io/r/base/print.html) of a design and the
  `n_lineages` of
  [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md)
  no longer count a missing lineage as a lineage, and
  [`print()`](https://rdrr.io/r/base/print.html) gives the number of
  sequences without one.

## survinger 0.1.1

CRAN release: 2026-04-05

- Released on CRAN on 5 April 2026.
- Fix test failure on M1 Mac (ARM64): Wilson CI is not centred on the
  point estimate by construction. Added floating-point tolerance to the
  CI-containment test (test-03-prevalence.R:63). Only the test was
  affected; no changes to estimation code.

## survinger 0.1.0

CRAN release: 2026-04-02

- Released on CRAN on 2 April 2026.
- Initial release.
- Core functions:
  [`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md),
  [`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md),
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md),
  [`surv_estimate_delay()`](https://cuiweig.github.io/survinger/reference/surv_estimate_delay.md),
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md),
  [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md),
  [`surv_detection_probability()`](https://cuiweig.github.io/survinger/reference/surv_detection_probability.md),
  [`surv_required_sequences()`](https://cuiweig.github.io/survinger/reference/surv_required_sequences.md).
- Three prevalence estimators: Horvitz-Thompson, Hajek, post-stratified.
- Three allocation objectives: min_mse, max_detection, min_imbalance.
- Reporting delay estimation with right-truncation correction.
- Diagnostic tools:
  [`surv_compare_estimates()`](https://cuiweig.github.io/survinger/reference/surv_compare_estimates.md),
  [`surv_design_effect()`](https://cuiweig.github.io/survinger/reference/surv_design_effect.md).
- Example dataset: `sarscov2_surveillance`.
