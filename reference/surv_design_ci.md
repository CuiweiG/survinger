# Design-based confidence intervals for a prevalence estimate

Computes intervals from the prevalence and the design-based standard
error of a `surv_prevalence` object, with the formulas of
[`survey::svyciprop()`](https://rdrr.io/pkg/survey/man/svyciprop.html).
The survey package is not needed.

## Usage

``` r
surv_design_ci(x, method = c("logit", "beta"), conf_level = NULL)
```

## Arguments

- x:

  A `surv_prevalence` object from
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  or
  [`surv_naive_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_naive_prevalence.md).

- method:

  Character. `"logit"` (default) or `"beta"`; see Details.

- conf_level:

  Numeric or `NULL`. Confidence level. With `NULL` (default) the level
  stored in `x` is used.

## Value

A tibble with one row per period and the columns `time`, `lineage`,
`prevalence`, `se`, `df`, `ci_lower`, `ci_upper` and `ci_method`. It has
no rows, and a warning is given, when `x` has no periods.

## Details

The intervals stored in `x` are Wilson intervals on the Kish effective
sample size and do not use `se`. The intervals computed here do.

`"logit"` is a t interval for the log odds, with standard error
`se / (p * (1 - p))`, transformed back to a proportion. It is the
`"xlogit"` method of
[`survey::svyciprop()`](https://rdrr.io/pkg/survey/man/svyciprop.html),
and agrees with its `"logit"` method up to the convergence tolerance of
the model fit that the latter uses.

`"beta"` is the interval of Korn and Graubard (1998): a Clopper-Pearson
interval on the effective sample size `p * (1 - p) / se^2`, adjusted for
the degrees of freedom. It is the `"beta"` method of
[`survey::svyciprop()`](https://rdrr.io/pkg/survey/man/svyciprop.html).

The degrees of freedom of a period are the number of sequences minus the
number of strata with sequences in the period, as
[`survey::degf()`](https://rdrr.io/pkg/survey/man/svychisq.html) gives
for the design of that period; for a naive estimate they are the number
of sequences minus one. Sequences whose lineage is missing are left out
of the estimate and of both numbers.

For a naive estimate, `se` is `sqrt(p * (1 - p) / n)`, as
[`surv_naive_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_naive_prevalence.md)
stores it. survey divides by `n - 1` for a simple random sample, so its
standard error is larger by the factor `sqrt(n / (n - 1))`, and its
intervals for an unstratified design with equal weights are wider than
the ones computed here by about that factor.

Both bounds are `NA` when the prevalence is `NA`, 0 or 1, when `se` is
zero, or when there are no degrees of freedom: the design-based variance
then carries no information about the uncertainty. The Wilson interval
in `x` remains available in these periods. The intervals inherit every
limit of `se`: a stratum with one sequence in a period contributes no
variance, and clustering is ignored.

## References

Korn, E. L. and Graubard, B. I. (1998). Confidence intervals for
proportions with small expected number of positive counts estimated from
survey data. *Survey Methodology*, 24, 193-201.

## See also

[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md),
[`as_svydesign()`](https://cuiweig.github.io/survinger/reference/as_svydesign.md)

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 6,
                     total_positive_per_week = 4000, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
prev <- surv_lineage_prevalence(d, "BA.5")
surv_design_ci(prev)
#> # A tibble: 6 × 8
#>   time     lineage prevalence     se    df ci_lower ci_upper ci_method
#>   <chr>    <chr>        <dbl>  <dbl> <dbl>    <dbl>    <dbl> <chr>    
#> 1 2024-W01 BA.5         0.579 0.0352   279    0.508    0.646 logit    
#> 2 2024-W02 BA.5         0.499 0.0346   289    0.431    0.566 logit    
#> 3 2024-W03 BA.5         0.541 0.0351   286    0.472    0.609 logit    
#> 4 2024-W04 BA.5         0.514 0.0348   290    0.446    0.582 logit    
#> 5 2024-W05 BA.5         0.517 0.0372   260    0.444    0.590 logit    
#> 6 2024-W06 BA.5         0.574 0.0345   282    0.505    0.640 logit    
surv_design_ci(prev, method = "beta")
#> # A tibble: 6 × 8
#>   time     lineage prevalence     se    df ci_lower ci_upper ci_method
#>   <chr>    <chr>        <dbl>  <dbl> <dbl>    <dbl>    <dbl> <chr>    
#> 1 2024-W01 BA.5         0.579 0.0352   279    0.507    0.649 beta     
#> 2 2024-W02 BA.5         0.499 0.0346   289    0.429    0.569 beta     
#> 3 2024-W03 BA.5         0.541 0.0351   286    0.470    0.612 beta     
#> 4 2024-W04 BA.5         0.514 0.0348   290    0.444    0.584 beta     
#> 5 2024-W05 BA.5         0.517 0.0372   260    0.442    0.592 beta     
#> 6 2024-W06 BA.5         0.574 0.0345   282    0.503    0.642 beta     
```
