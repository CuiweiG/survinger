# Estimate reporting delay distribution

Estimates the distribution of the delay, in days, between sample
collection and sequence reporting from records that are right-truncated
at a reference date.

## Usage

``` r
# S3 method for class 'surv_delay_fit'
print(x, ...)

surv_estimate_delay(
  design,
  distribution = c("negbin", "poisson", "lognormal", "nonparametric"),
  strata = NULL,
  max_delay = 60L,
  ref_date = NULL
)
```

## Arguments

- x:

  Object to print.

- ...:

  Additional arguments (unused).

- design:

  A `surv_design` object with both collection and report dates.

- distribution:

  Character: `"negbin"` (default), `"poisson"`, `"lognormal"`, or
  `"nonparametric"`.

- strata:

  Optional one-sided formula for delay stratification, for example
  `~ region`. The variables must be columns of the design data. One
  distribution is fitted per stratum. Records with a missing value of a
  stratification variable are not used, and a message gives their
  number.

- max_delay:

  Integer. Maximum plausible delay in days. Default 60. Records with a
  longer delay are not used.

- ref_date:

  Date. Reference date for right-truncation: the date on which the data
  were extracted. Default is the last report date among the records with
  a delay between 0 and `max_delay` days. This is the last report date
  in the data unless a record reported later has a negative delay or one
  above `max_delay`. When `ref_date` is given, only records reported on
  or before it are used, and a message gives the number of records set
  aside.

## Value

Invisibly returns the input object.

A `surv_delay_fit` object. Its `parameters` tibble has one row per
stratum, or one row with stratum `"all"` without `strata`. A stratum is
labeled by its values of the stratification variables, joined by `"."`
if there are several. For the parametric distributions the row holds the
fitted parameters. For `"nonparametric"` the list-columns `pmf` and
`cdf` hold the fitted probabilities and the distribution function for
delays 0 to `max_delay`, and `max_observable` is `m`. `data_summary`
holds the number of records used (`n`) and the mean and the median of
their delays as observed (`mean_delay`, `median_delay`), which are not
corrected for the truncation;
[`print()`](https://rdrr.io/r/base/print.html) shows the mean as the
mean observed delay.

## Details

A record collected `T` days before `ref_date` can be in the data only if
its delay `D` is at most `T`, so short delays are over-represented among
recently collected records. All four distributions are fitted with this
right truncation taken into account, on the assumption that, within a
stratum, the delay does not depend on the collection date. Records with
a missing report date, a negative delay or a delay above `max_delay` are
not used.

Giving `ref_date` makes the fit an as-of analysis: records that were
reported after `ref_date`, or have no report date, were not in the data
on that date and are set aside. With the default, no record with a delay
between 0 and `max_delay` is set aside.

The parametric fits maximize the truncated likelihood, the product over
records of `f(D) / F(min(T, max_delay))`, where `f` is the probability
function and `F` the distribution function of the delay. A record is
used only if its delay is at most `T` and at most `max_delay`, which is
why `F` is taken at the smaller of the two. For `"lognormal"`, the
probability of a delay of `d` days is that of a log-normal variable
between `d` and `d + 1`.

`"nonparametric"` is the product-limit estimator for right-truncated
data (Kalbfleisch and Lawless 1989; Lawless 1994). It is built from the
reverse-time hazards `g(d) = P(D = d | D <= d)`. For a record with
`T >= d`, truncation does not change this probability, so `g(d)` is
estimated from the records with `T >= d`, as the number of them with
`D = d` over the number with `D <= d`. Because
`F(d - 1) = F(d) * (1 - g(d))`,

`F(d) / F(m) = (1 - g(d + 1)) * ... * (1 - g(m))`,

where `m`, the largest observable delay, is the smaller of `max_delay`
and the largest `T`. The data hold no information about delays above
`m`. What is estimated is therefore the distribution of the delay given
that it is at most `m`, and reporting probabilities taken from it are
too high if longer delays occur. When every `T` is at least as large as
the largest delay in the data, the estimate is the empirical
distribution function of the delays.

If no record has `D <= d <= T`, `g(d)` cannot be estimated and is set to
0. This happens only at delays to which the estimate gives probability 0
in any case. The estimate can also give probability 0 to delays that
were observed, when no record that is old enough to show some longer
delay has a shorter one. The share of the shorter delays is then not
identified, and a warning is given. The steps for the longest delays
rest on the earliest records only, so the estimate varies a lot when few
records were collected `m` or nearly `m` days before `ref_date`; a
smaller `max_delay` avoids this.

## References

Kalbfleisch, J. D. and Lawless, J. F. (1989). Inference based on
retrospective ascertainment: an analysis of the data on
transfusion-related AIDS. *Journal of the American Statistical
Association*, 84(406), 360–372.

Lawless, J. F. (1994). Adjustments for reporting delays and the
prediction of occurred but not reported events. *Canadian Journal of
Statistics*, 22(1), 15–31.

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 12, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
fit <- surv_estimate_delay(d)
print(fit)
#> ── Reporting Delay Distribution ────────────────────────────────────────────────
#> Distribution: "negbin"
#> Strata: none (pooled)
#> Observations: 895
#> Mean observed delay: 10.1 days (not corrected for truncation)
#> 
#> # A tibble: 1 × 5
#>   stratum distribution    mu  size converged
#>   <chr>   <chr>        <dbl> <dbl> <lgl>    
#> 1 all     negbin        10.2  3.03 TRUE     

# One distribution per region, as of an earlier date
fit_region <- surv_estimate_delay(d, strata = ~ region,
                                  ref_date = "2024-04-01")
#> Setting aside 37 records not reported by 2024-04-01.
surv_reporting_probability(fit_region, delta = 7, stratum = "Region_A")
#> [1] 0.3933115
```
