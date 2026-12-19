# Combined design-weighted and delay-adjusted prevalence

Estimates the prevalence of a lineage in each period from the sequences
reported by the reference date of a delay fit. Each record is weighted
by its design weight divided by the probability, under the fitted delay
distribution, that a record of its cell had been reported by that date.

## Usage

``` r
# S3 method for class 'surv_adjusted'
print(x, ...)

# S3 method for class 'surv_adjusted'
as.data.frame(x, ...)

surv_adjusted_prevalence(
  design,
  delay_fit,
  lineage,
  time = "epiweek",
  prevalence_method = "hajek",
  nowcast_method = "direct",
  conf_level = 0.95,
  bootstrap_n = 0L
)
```

## Arguments

- x:

  Object to print.

- ...:

  Additional arguments (unused).

- design:

  A `surv_design` object with a report date column.

- delay_fit:

  A `surv_delay_fit` object. If it is stratified, its stratification
  variables must be columns of the design data.

- lineage:

  Character. Target lineage. Records whose lineage is missing are left
  out, with a warning, as in
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md).

- time:

  Character. Default `"epiweek"`. Records whose time value is missing
  are left out, with a warning that gives their number.

- prevalence_method:

  Character. Method of the `design_component`, passed to
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md).
  Default `"hajek"`.

- nowcast_method:

  Character. Method of the `delay_component`, passed to
  [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md).
  Default `"direct"`. `"em"` is deprecated: it gives a warning and the
  `"direct"` result.

- conf_level:

  Numeric. Default 0.95.

- bootstrap_n:

  Deprecated and ignored. No bootstrap is implemented: the standard
  error is always the delta-method one described in Details, which does
  not include the uncertainty of the fitted delay distribution. A value
  above 0 gives a deprecation warning. Default 0.

## Value

Invisibly returns the input object.

A `surv_adjusted` object. Its `estimates` tibble has one row per period,
with columns `time`, `lineage`, `n_obs_raw`, `n_obs_adjusted`
(`sum(n_c / r_c)`), `prevalence`, `se`, `ci_lower`, `ci_upper` and
`mean_report_prob`, the mean of `r_c` weighted by `n_c`.

## Details

The reference date is that of `delay_fit`,
`delay_fit$diagnostics$ref_date`, or, for a fit without one, the last
report date in the design data. Only the records collected and reported
on or before the reference date are used, so that the data are those
that were available on that date, and a message gives the number of
records set aside. The cut updates the per-stratum counts of sequences
of the design but not its sequencing rates, which stay as the design
computed them. It is an error if the design has no report date column or
if no record is left.

The records of a period are grouped into cells by design stratum and, if
`delay_fit` is stratified, by delay stratum. Cell `c` has `n_c` records,
`y_c` of them of the target lineage, the design weight `w_c` and a
reporting probability `r_c`. `r_c` is the fitted delay distribution, of
the delay stratum of the cell if the fit is stratified, at the number of
days from the median collection date of the records of the period and
design stratum to the reference date; it is not taken below 0.01. The
estimate is

`prevalence = sum(w_c * y_c / r_c) / sum(w_c * n_c / r_c)`.

Taking `r_c` at the median collection date of the period and design
stratum, rather than at the collection date of each record, is an
approximation. In the most recent periods, where the reporting
probability changes quickly with the collection date, it can bias the
estimate slightly.

If `r_c` is the same in every cell of a period, it cancels and the
estimate is the Hajek estimate of
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md).
With a delay fit without strata, the cells of a period differ in `r_c`
only through their median collection dates, so the delay adjustment
changes the estimate little. With a stratified delay fit each delay
stratum has its own `r_c`: cells that report more slowly get more
weight, and the estimate differs from the Hajek estimate when these
cells also differ in the proportion of the lineage. It is an error if a
stratification variable of the fit is not in the design data, if a
record has a missing value of one, or if a stratum in the data has no
fitted delay.

`se` is the square root of the sum of two terms. The design term is
`p * (1 - p) * sum(w_c^2 * n_c) / sum(w_c * n_c)^2`, where
`p = sum(w_c * y_c) / sum(w_c * n_c)` is the estimate without delay
adjustment. The delay term is
`sum(w_c^2 * y_c * (1 - r_c) / r_c^2) / sum(w_c * n_c / r_c)^2`: the
binomial variance of `y_c / r_c`, as in
[`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md),
for the numerator, with the denominator taken as fixed. The interval is
the estimate plus or minus the normal quantile times `se`, cut to 0
and 1. The reporting probabilities `r_c` are treated as known: `se` does
not include the uncertainty of the fitted delay distribution, so the
interval is too narrow when that uncertainty is not small.

`prevalence_method` and `nowcast_method` change only the
`design_component` and `delay_component` of the result, not `estimates`.
Both components are computed from the records used for `estimates`, and
the `delay_component` as of the reference date.

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
delay <- surv_estimate_delay(d)
adj <- surv_adjusted_prevalence(d, delay, "BA.2.86")
print(adj)
#> ── Design-Weighted Delay-Adjusted Prevalence ───────────────────────────────────
#> Correction: "design:hajek+delay:direct"
#> 
#> # A tibble: 12 × 9
#>    time     lineage n_obs_raw n_obs_adjusted prevalence     se ci_lower ci_upper
#>    <chr>    <chr>       <int>          <dbl>      <dbl>  <dbl>    <dbl>    <dbl>
#>  1 2024-W01 BA.2.86        74           74.0     0.0432 0.0277   0        0.0975
#>  2 2024-W02 BA.2.86        58           58.0     0.0378 0.0283   0        0.0934
#>  3 2024-W03 BA.2.86        74           74.0     0      0        0        0     
#>  4 2024-W04 BA.2.86        78           78.0     0      0        0        0     
#>  5 2024-W05 BA.2.86        78           78.0     0      0        0        0     
#>  6 2024-W06 BA.2.86        82           82.0     0.0288 0.0219   0        0.0717
#>  7 2024-W07 BA.2.86        82           82.0     0.0213 0.0183   0        0.0572
#>  8 2024-W08 BA.2.86        78           78.0     0.0604 0.0312   0        0.122 
#>  9 2024-W09 BA.2.86        69           69.0     0.0914 0.0397   0.0137   0.169 
#> 10 2024-W10 BA.2.86        86           86.0     0.122  0.0406   0.0427   0.202 
#> # ℹ 2 more rows
#> # ℹ 1 more variable: mean_report_prob <dbl>
```
