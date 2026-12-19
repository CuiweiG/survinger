# Store custom stratum weights in a design (deprecated)

`surv_set_weights()` is deprecated and will be removed in survinger
0.2.0; every call gives a deprecation warning. The estimators compute
the weights from the sequencing rates, so weights set here are stored,
and shown by [`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html), but do not enter any
estimate. To change the weights that the estimators use, change the
sequencing rates with
[`surv_update_rates()`](https://cuiweig.github.io/survinger/reference/surv_update_rates.md).

## Usage

``` r
surv_set_weights(design, weights)
```

## Arguments

- design:

  A `surv_design` object.

- weights:

  Numeric vector of length equal to number of strata. Weights must be
  finite, not missing and not negative, and at least one must be
  positive; any other input is an error.

## Value

Updated `surv_design`.

## See also

[`surv_update_rates()`](https://cuiweig.github.io/survinger/reference/surv_update_rates.md)

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 4, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
# deprecated: gives a warning, and the weights enter no estimate
d2 <- surv_set_weights(d, rep(1.0, d$n_strata))
#> Warning: `surv_set_weights()` is deprecated and will be removed in survinger 0.2.0.
#> ℹ The weights it stores do not enter any estimate; the estimators compute the
#>   weights from the sequencing rates.
#> ℹ To change the sequencing rates, use `surv_update_rates()`.
```
