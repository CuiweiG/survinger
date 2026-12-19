# Nowcast lineage counts correcting for reporting delays

Estimates, for each period, the number of sequences that will have been
reported once reporting is complete, from the number reported by a
reference date and a fitted reporting delay distribution.

## Usage

``` r
# S3 method for class 'surv_nowcast'
print(x, ...)

# S3 method for class 'surv_nowcast'
as.data.frame(x, ...)

surv_nowcast_lineage(
  design,
  delay_fit,
  lineage = NULL,
  time = "epiweek",
  horizon = 4L,
  ref_date = NULL,
  method = c("direct", "em")
)
```

## Arguments

- x:

  Object to print.

- ...:

  Additional arguments (unused).

- design:

  A `surv_design` object.

- delay_fit:

  A `surv_delay_fit` object. If it is stratified, its stratification
  variables must be columns of the design data.

- lineage:

  Name of the target lineage, or `NULL`. When it is given, records whose
  lineage is missing are left out, with a warning, as in
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md).
  With `NULL` (default) every record is counted.

- time:

  Character. Default `"epiweek"`. Records whose time value is missing
  are left out, with a warning that gives their number.

- horizon:

  Integer. Number of most recent periods marked as nowcast in the column
  `is_nowcast`. Default 4. It changes nothing else: every period is
  estimated in the same way, whatever `horizon` is.

- ref_date:

  Date or `NULL`. Date as of which the counts are taken. Default is the
  last report date in the data, or the current date if the design has no
  report date column. Only records reported on or before `ref_date` are
  counted, and a message gives the number of records set aside. With the
  default, these are the records without a report date.

- method:

  Character. `"direct"` (default). `"em"` is deprecated: it gives a
  warning and returns the `"direct"` result.

## Value

Invisibly returns the input object.

A `surv_nowcast` object. Its `estimates` tibble has one row per period,
with columns `time`, `n_observed`, `median_collection`, `days_ago`,
`report_prob`, `n_estimated`, `se`, `ci_lower`, `ci_upper` and
`is_nowcast`, which marks the last `horizon` periods and is the only
column that depends on `horizon`.

## Details

For each period, `n_observed` is the number of records and `days_ago`
the number of days from their median collection date to `ref_date`. With
`r` the reporting probability at `days_ago` under `delay_fit`, or 0.01
if it is smaller,

`n_estimated = n_observed / r`.

Each period therefore uses the reporting probability at the median
collection date of its records, not one for each record; with a
stratified delay fit, one for each delay stratum at that date, as below.
In the most recent periods, where the reporting probability changes
quickly with the collection date, this is an approximation.

If `N` sequences of the period will be reported in the end and each of
them has been reported by `ref_date` with probability `r`, independently
of the others, `n_observed` is binomial and `n_observed / r` has mean
`N` and variance `N * (1 - r) / r`. `se` is the square root of this
variance with `n_estimated` in place of `N`, and the interval is
`n_estimated` plus or minus 1.96 `se`, cut at 0. `r` is treated as
known: the uncertainty of the fitted delay distribution is not included.

With a stratified delay fit, each record belongs to the delay stratum
given by its values of the stratification variables. The counts of the
delay strata are nowcast separately and added, and so are their
variances:

`n_estimated = sum(n_s / r_s)` and
`se^2 = sum(n_s * (1 - r_s) / r_s^2)`,

where `n_s` is the number of records of the period in delay stratum `s`
and `r_s` the reporting probability of that stratum at the `days_ago` of
the period. `report_prob` is then `n_observed / n_estimated`. If the
delay distribution is the same in every stratum, this is the result
without strata. It is an error if a stratification variable is not in
the design data, if a record has a missing value of one, or if a stratum
in the data has no fitted delay.

Records that were reported after `ref_date`, or have no report date, are
set aside before counting, so the result is the nowcast that could have
been made on that date. It is an error if no record of the design data
has a report date. A design without a report date column is used as it
is.

With a column as `time`, a record can have a time value and no
collection date. It is counted in its period, and the median collection
date is taken over the records that have one. A period in which no
record has a collection date gets a missing nowcast, with a warning.

`method = "em"` was an iteration that started at its own fixed point,
`n_observed / r`, so its estimates were those of `"direct"`; its
standard error was that of `"direct"` divided by `sqrt(r)`, which does
not follow from the binomial model above.

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
fit <- surv_estimate_delay(d)
nc <- surv_nowcast_lineage(d, fit, "BA.2.86")
print(nc)
#> ── Delay-Adjusted Nowcast ──────────────────────────────────────────────────────
#> Method: "direct"
#> Truncation window: 4 periods
#> Lineage: "BA.2.86"
#> 
#> # A tibble: 9 × 10
#>   time     n_observed median_collection days_ago report_prob n_estimated      se
#>   <chr>         <int> <date>               <int>       <dbl>       <dbl>   <dbl>
#> 1 2024-W01          2 2024-01-06             107       1.000        2.00 2.06e-5
#> 2 2024-W02          1 2024-01-12             101       1.000        1.00 3.02e-5
#> 3 2024-W06          2 2024-02-07              74       1.000        2.00 1.07e-3
#> 4 2024-W07          2 2024-02-17              64       1.000        2.00 3.45e-3
#> 5 2024-W08          6 2024-02-22              59       1.000        6.00 1.06e-2
#> 6 2024-W09          6 2024-03-02              51       1.000        6.00 2.64e-2
#> 7 2024-W10         11 2024-03-06              47       1.000       11.0  5.60e-2
#> 8 2024-W11         14 2024-03-13              39       0.998       14.0  1.52e-1
#> 9 2024-W12         17 2024-03-21              32       0.993       17.1  3.54e-1
#> # ℹ 3 more variables: ci_lower <dbl>, ci_upper <dbl>, is_nowcast <lgl>
```
