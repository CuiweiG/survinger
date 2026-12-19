# Estimate lineage prevalence with design weights

Estimates the prevalence of a specified pathogen lineage over time,
correcting for unequal sequencing rates across strata.

## Usage

``` r
# S3 method for class 'surv_prevalence'
print(x, ...)

# S3 method for class 'surv_prevalence'
as.data.frame(x, ...)

surv_lineage_prevalence(
  design,
  lineage,
  time = "epiweek",
  method = c("hajek", "horvitz_thompson", "poststratified"),
  conf_level = 0.95,
  min_obs = 5L
)
```

## Arguments

- x:

  Object to convert.

- ...:

  Additional arguments (unused).

- design:

  A `surv_design` object.

- lineage:

  Character. Target lineage name.

- time:

  Character. Time aggregation: `"epiweek"`, `"month"`, `"date"`, or a
  column name. Default `"epiweek"`.

- method:

  Character. Estimation method: `"hajek"` (default),
  `"horvitz_thompson"`, or `"poststratified"`.

- conf_level:

  Numeric. Confidence level. Default 0.95.

- min_obs:

  Integer. Minimum observations per time period. Default 5.

## Value

Invisibly returns the input object.

A data.frame.

A `surv_prevalence` object. Its `estimates` tibble has one row per
period, with columns `time`, `lineage`, `n_obs`, `n_target`,
`prevalence`, `se`, `ci_lower`, `ci_upper`, `effective_n` and `flag`.
`flag` is `"ok"`, `"insufficient_obs"` when the period has fewer than
`min_obs` sequences (the estimates are then `NA`), or, for
`"poststratified"`, `"missing_strata"` when a stratum with sequences in
other periods has none in this one.

## Details

Each sequence is weighted by the inverse of the sequencing rate of its
stratum, `w`. `"horvitz_thompson"` and `"hajek"` return the same point
estimate, `sum(w * y) / sum(w)`, where `y` is 1 for a sequence of the
target lineage and 0 otherwise.

`"poststratified"` combines the proportions of the target lineage in the
strata with the shares of the strata in the population, `pi_h`, taken
from the `pop_total` column of the population data or, if there is none,
from `n_positive`; without either column the shares are equal. The
shares are taken over the strata that have sequences in the period. If a
stratum with sequences in other periods has none in this one, the
estimate covers the observed strata only, the row is flagged
`"missing_strata"` and a warning is given. Strata with no sequences in
the design at all, such as those removed by
[`surv_filter()`](https://cuiweig.github.io/survinger/reference/surv_filter.md),
are left out of the shares without a flag. The population column must
not have missing, infinite or negative values, must not sum to zero and
must not be zero for a stratum with sequences. The allocation functions
[`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md)
and
[`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
take their shares in the other order, from `n_positive` first and from
`pop_total` only if there is no `n_positive`. When the population data
have both columns and they are not proportional, the post-stratified
estimate and the allocation therefore use different shares: the
post-stratified estimate weights the strata by `pop_total`, the
allocation by `n_positive`.

For `se`, `"horvitz_thompson"` applies the finite population correction,
`1 - sequencing rate`, in each stratum; `"hajek"` and `"poststratified"`
do not. Under all three methods, a stratum with a single sequence in a
period contributes no variance.

`ci_lower` and `ci_upper` are Wilson score intervals computed from the
prevalence and the Kish effective sample size, `effective_n`:
`sum(w)^2 / sum(w^2)` for `"horvitz_thompson"` and `"hajek"`, and
`1 / sum(pi_h^2 / n_h)` for `"poststratified"`, where `n_h` is the
number of sequences from stratum `h` in the period. The intervals do not
use `se`, and they can be too narrow when the lineage is concentrated in
strata with low sequencing rates.

A sequence whose time value is missing, for example one without a
collection date, cannot be assigned to a period. It is left out of every
period, and a warning gives the number of such sequences. When no
sequence has a time value, `estimates` has no rows.

A sequence whose lineage is missing cannot be counted for or against a
lineage: it is left out as well, so that `n_obs` does not count it, and
a second warning gives the number of such sequences among those with a
time value. When no sequence has a lineage, `estimates` has no rows.

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
prev <- surv_lineage_prevalence(d, "BA.2.86")
print(prev)
#> ── Lineage Prevalence Estimate ─────────────────────────────────────────────────
#> Lineage: "BA.2.86"
#> Method: "hajek"
#> Confidence level: 0.95
#> Time periods: 10
#> 
#> # A tibble: 10 × 10
#>    time   lineage n_obs n_target prevalence     se ci_lower ci_upper effective_n
#>    <chr>  <chr>   <int>    <int>      <dbl>  <dbl>    <dbl>    <dbl>       <dbl>
#>  1 2024-… BA.2.86    74        2     0.0427 0.0318  0.0128    0.133         54.7
#>  2 2024-… BA.2.86    58        1     0.0366 0.0366  0.00914   0.136         46.0
#>  3 2024-… BA.2.86    74        0     0      0       0         0.0627        57.5
#>  4 2024-… BA.2.86    78        0     0      0       0         0.0607        59.4
#>  5 2024-… BA.2.86    78        0     0      0       0         0.0651        55.1
#>  6 2024-… BA.2.86    82        2     0.0283 0.0244  0.00706   0.107         59.5
#>  7 2024-… BA.2.86    82        2     0.0218 0.0152  0.00478   0.0937        63.1
#>  8 2024-… BA.2.86    78        6     0.0605 0.0299  0.0226    0.152         59.2
#>  9 2024-… BA.2.86    69        6     0.0907 0.0420  0.0390    0.197         53.7
#> 10 2024-… BA.2.86    86       11     0.123  0.0403  0.0638    0.223         66.2
#> # ℹ 1 more variable: flag <chr>
```
