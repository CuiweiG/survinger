# Compute cumulative reporting probability

Probability, under a fitted delay distribution, that a sequence is
reported within `delta` days of its collection.

## Usage

``` r
surv_reporting_probability(delay_fit, delta, stratum = NULL)
```

## Arguments

- delay_fit:

  A `surv_delay_fit` object.

- delta:

  Integer vector. Days since collection.

- stratum:

  Character: a stratum of the delay fit, or one stratum per element of
  `delta`. Required when the fit is stratified, where leaving it out is
  an error that lists the strata. Default `NULL`, for a fit without
  strata.

## Value

Numeric vector of probabilities.

## Details

For a nonparametric fit the result is the fitted distribution function
at `delta`, and 1 for `delta` above the largest observable delay. It is
conditional on a delay of at most that many days; see
[`surv_estimate_delay()`](https://cuiweig.github.io/survinger/reference/surv_estimate_delay.md).

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
fit <- surv_estimate_delay(d)
surv_reporting_probability(fit, delta = c(7, 14, 21))
#> [1] 0.4058608 0.7799517 0.9356323
```
