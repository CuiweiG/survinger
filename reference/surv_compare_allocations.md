# Compare multiple allocation strategies

Allocates the same total capacity under each strategy and gives three
criteria for each allocation.

## Usage

``` r
surv_compare_allocations(
  design,
  strategies = c("equal", "proportional", "min_mse", "max_detection", "min_imbalance"),
  total_capacity,
  target_prevalence = 0.01,
  ...
)
```

## Arguments

- design:

  A `surv_design` object.

- strategies:

  Character vector. Default includes all built-in: `"equal"`,
  `"proportional"` and the three objectives of
  [`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md).
  `"equal"` and `"proportional"` ignore `min_per_stratum` and `budget`.

- total_capacity:

  Integer. Total sequences.

- target_prevalence:

  Numeric between 0 and 1. Prevalence of the variant among the sequences
  of the stratum in which it is present, used for `detection_prob` and
  for the `"max_detection"` strategy. Default 0.01.

- ...:

  Passed to
  [`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md).
  A `target_lineage` given here is also the lineage of `total_mse`. A
  `min_per_stratum` or `budget` given here applies to the three
  objectives only, not to `"equal"` and `"proportional"`.

## Value

A tibble with one row per strategy and the columns `strategy`,
`total_mse`, `detection_prob` and `imbalance`.

## Details

`"equal"` gives every stratum the same number of sequences.
`"proportional"` rounds the targets `pi_h * total_capacity` by largest
remainders: each target is rounded down, and the sequences left over go,
one each, to the strata with the largest fractional parts; ties go to
the larger target and then to the stratum that comes first in the
design. Each stratum is therefore within one sequence of its target.
Neither strategy applies a minimum per stratum or a budget. The other
strategies are the objectives of
[`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md),
called with the arguments in `...`. All strategies and all columns use
the same shares `pi_h` as
[`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md):
from the `n_positive` column of the population data, else from
`pop_total`, else equal shares. The `"poststratified"` estimator of
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
takes `pop_total` first and `n_positive` only if there is no
`pop_total`, so when the population data have both columns and they are
not proportional, its shares differ from those used here.

With `n_h` the number of sequences allocated to stratum `h`:

- `total_mse` is `V(n) = sum(pi_h^2 * p_h * (1 - p_h) / n_h)`, the
  criterion of `"min_mse"`, with the smoothed shares `p_h` of
  `target_lineage` described in
  [`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md);
  the lineage is the `target_lineage` given in `...`, else the most
  frequent lineage other than `"Other"`. It is `Inf` when a stratum with
  a positive share gets no sequences.

- `detection_prob` is `D(n) = sum(pi_h * (1 - (1 - p)^n_h))` with
  `p = target_prevalence`: the probability of sequencing at least one
  copy of a variant that is present in one stratum only, which is `h`
  with probability `pi_h`, at prevalence `p` among the sequences of that
  stratum.

- `imbalance` is `sum((n_h / sum(n_h) - pi_h)^2)`, the criterion of
  `"min_imbalance"`.

`"min_mse"` has the smallest `total_mse`, `"max_detection"` the largest
`detection_prob` and `"min_imbalance"` the smallest `imbalance` of all
allocations that give every stratum at least `min_per_stratum` sequences
(2 unless set in `...`) and keep within a `budget` given in `...`.
`"equal"` and `"proportional"` apply no minimum and no budget, so they
can do better on a criterion when they give a stratum fewer sequences
than the minimum or cost more than the budget.

## Examples

``` r
sim <- surv_simulate(n_regions = 4, n_weeks = 10, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
surv_compare_allocations(d, total_capacity = 200)
#> # A tibble: 5 × 4
#>   strategy      total_mse detection_prob imbalance
#>   <chr>             <dbl>          <dbl>     <dbl>
#> 1 equal           0.00149          0.395 0.0499   
#> 2 proportional    0.00124          0.443 0.0000103
#> 3 min_mse         0.00124          0.443 0.0000103
#> 4 max_detection   0.00206          0.458 0.0189   
#> 5 min_imbalance   0.00124          0.443 0.0000103
```
