# Compute surveillance quality metrics

Returns a single-row tibble of design quality indicators, in the manner
of `broom::glance()` but for the surveillance design itself.

## Usage

``` r
surv_quality(design, target_lineage = NULL, target_prevalence = 0.01)
```

## Arguments

- design:

  A `surv_design` object.

- target_lineage:

  Character or `NULL`. Default `NULL` selects the lineage as
  [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md)
  does. If no sequence has a lineage, none is selected: `target_lineage`
  is then `NA` and `mean_abs_bias_pp` `NaN`.

- target_prevalence:

  Numeric. For detection calculation. Default 0.01.

## Value

A single-row tibble with columns `n_obs`, `n_strata`, `n_lineages`,
`gini`, `rate_min`, `rate_max`, `rate_ratio`, `effective_n`, `deff`,
`detection_at_1pct` (the detection probability at `target_prevalence`),
`mean_abs_bias_pp` (despite its name, not an estimate of bias: the mean
absolute difference between the weighted (Hajek) and the naive estimates
of the target lineage over the periods that have both, in percentage
points) and `target_lineage`. A missing lineage is not counted in
`n_lineages`; `n_obs`, `effective_n`, `deff` and `detection_at_1pct`
count every sequence of the design.

## See also

[`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md),
[`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md)

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
surv_quality(d)
#> # A tibble: 1 × 12
#>   n_obs n_strata n_lineages  gini rate_min rate_max rate_ratio effective_n  deff
#>   <int>    <int>      <int> <dbl>    <dbl>    <dbl>      <dbl>       <dbl> <dbl>
#> 1   759        3          4 0.356   0.0395    0.220        5.6         573  1.33
#> # ℹ 3 more variables: detection_at_1pct <dbl>, mean_abs_bias_pp <dbl>,
#> #   target_lineage <chr>
```
