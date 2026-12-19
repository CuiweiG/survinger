# Optimize sequencing allocation across strata

Divides a fixed total sequencing capacity among the strata of a design
according to one of three objectives, optionally within a cost budget.

## Usage

``` r
# S3 method for class 'surv_allocation'
print(x, ...)

# S3 method for class 'surv_allocation'
as.data.frame(x, ...)

surv_optimize_allocation(
  design,
  objective = c("min_mse", "max_detection", "min_imbalance"),
  total_capacity,
  budget = NULL,
  min_per_stratum = 2L,
  target_lineage = NULL,
  target_prevalence = 0.01,
  cost_col = NULL
)
```

## Arguments

- x:

  Object to print.

- ...:

  Additional arguments (unused).

- design:

  A `surv_design` object.

- objective:

  Character. One of `"min_mse"`, `"max_detection"`, or
  `"min_imbalance"`. See Details.

- total_capacity:

  Integer. Total sequences available. Every allocation uses exactly this
  number.

- budget:

  Numeric or `NULL`. Largest total cost of the allocation,
  `sum(c_h * n_h)`, where `c_h` is the cost of one sequence in stratum
  `h`, taken from `cost_col`, or 1 without `cost_col`. Default `NULL`:
  no budget.

- min_per_stratum:

  Integer. Minimum per stratum. Default 2.

- target_lineage:

  Character or `NULL`. Lineage whose share in each stratum gives the
  stratum variances for `"min_mse"`. `NULL` (default) takes the most
  frequent lineage of the design data other than `"Other"`. A lineage
  that is not in the design data is an error. Not used by the other
  objectives.

- target_prevalence:

  Numeric between 0 and 1. For `"max_detection"`: prevalence of the
  variant among the sequences of the stratum in which it is present.
  Default 0.01.

- cost_col:

  Character or `NULL`. Column of the population data with the cost of
  one sequence in each stratum. The costs must be finite and positive.
  They change the allocation only through `budget`.

## Value

Invisibly returns the input object.

A `surv_allocation` object. Its `allocation` tibble has the
stratification variables, `n_allocated` and `proportion`, and, when
`cost_col` or `budget` is given, `per_sequence_cost` and
`allocated_cost`. `diagnostics$method` is `"exact_marginal"` without a
budget, `"exact_marginal_budget_nonbinding"` when the allocation found
without a budget is within it, and `"exact_pareto_dynamic_program"` when
the search within the budget was used; `diagnostics$objective_value` is
the value of `V`, of the imbalance or of `D`. `constraints` holds
`budget`, `min_per_stratum`, `cost_col` and `realized_cost`, the total
cost `sum(c_h * n_h)`.

## Details

In the following, `n_h` is the number of sequences allocated to stratum
`h`, `N` is `total_capacity`, and `pi_h` is the share of stratum `h`,
taken from the `n_positive` column of the population data or, if there
is none, from `pop_total`; without either column the shares are equal.
These shares are the stratum weights of the share of a lineage among
positive cases, which is the quantity that the default `"hajek"`
estimator of
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
estimates. The `"poststratified"` estimator of
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
takes its shares in the other order, from `pop_total` first and from
`n_positive` only if there is no `pop_total`. When the population data
have both columns and they are not proportional, the allocation and the
post-stratified estimate therefore use different shares. For every
objective the `n_h` are integers of at least `min_per_stratum` that sum
to `N`.

`"min_mse"` minimizes

`V(n) = sum(pi_h^2 * p_h * (1 - p_h) / n_h)`,

the variance of the stratified estimate of the share of `target_lineage`
when stratum `h` has `n_h` sequences. `p_h` is
`(y_h + 0.5) / (m_h + 1)`, where `m_h` is the number of sequences of
stratum `h` in the design data whose lineage is not missing and `y_h`
the number of them of `target_lineage`; sequences with a missing lineage
are left out. A stratum without such a sequence gets the same smoothed
share computed over all sequences with a lineage. A stratum with a
positive share and no sequences makes `V` infinite. `"min_imbalance"`
minimizes `sum((n_h / N - pi_h)^2)`.

Both are found by marginal allocation: every stratum first gets
`min_per_stratum` sequences, and the remaining sequences are assigned
one at a time to the stratum in which one more sequence lowers the
criterion most, the first such stratum in a tie. Decreases that are
equal except for rounding error count as tied. The decrease from one
more sequence in a stratum does not grow as its `n_h` grows, so the
result has the smallest value of the criterion of all integer
allocations with this total and this minimum.

`"max_detection"` maximizes the probability of sequencing at least one
copy of a variant under this model: the variant is present in one
stratum only; that stratum is `h` with probability `pi_h`; and each
sequence from that stratum is of the variant with probability
`p = target_prevalence`, independently of the others. The probability of
at least one copy among the allocated sequences is then

`D(n) = sum(pi_h * (1 - (1 - p)^n_h))`.

Every stratum first gets `min_per_stratum` sequences. The remaining
sequences are assigned one at a time to the stratum with the largest
gain in `D`, which is `pi_h * p * (1 - p)^n_h`; ties go to the stratum
with fewer sequences and then to the one that comes first in the design.
The gains are compared on the log scale, and two of them count as tied
when their logarithms differ by less than `1e-12` times the larger of 1
and the absolute value of the largest logarithm, so that gains that are
equal except for rounding error are tied. Because the gain of a stratum
does not increase as its `n_h` grows, the result has the largest `D` of
all integer allocations with this total and this minimum. The lineages
observed in the data are not used. The model is one of a variant
confined to a single stratum: for a variant with the same prevalence `p`
in every stratum the probability is `1 - (1 - p)^sum(n_h)`, which does
not depend on the allocation.

Costs change the allocation only through `budget`. With a budget, the
result is the allocation with the best value of the criterion among
those that cost at most `budget`. If the allocation found without a
budget costs no more than `budget`, it is returned. Otherwise a dynamic
programming search over the strata finds the best allocation within the
budget: for each number of sequences given to the strata so far, it
keeps the partial allocations that no partial allocation of the same or
lower cost beats on the criterion. Its run time grows with
`total_capacity` and, for the same number of sequences above the
per-stratum minimum, with the number of strata; it also depends on the
costs and on how tightly the budget binds: as a rough guide, a search
takes seconds for about a hundred sequences and can take minutes for
several hundred. The tie rules above do not apply to this search. It is
an error if every allocation of `N` sequences with at least
`min_per_stratum` in each stratum costs more than `budget`.

## Examples

``` r
sim <- surv_simulate(n_regions = 4, n_weeks = 10, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
a <- surv_optimize_allocation(d, "min_mse", total_capacity = 500)
print(a)
#> ── Sequencing Allocation ───────────────────────────────────────────────────────
#> Objective: min_mse
#> Total capacity: 500 sequences
#> Strata: 4
#> 
#> # A tibble: 4 × 3
#>   region   n_allocated proportion
#>   <chr>          <int>      <dbl>
#> 1 Region_A          44      0.088
#> 2 Region_B         178      0.356
#> 3 Region_C         176      0.352
#> 4 Region_D         102      0.204
```
