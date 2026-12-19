# Optimizing Sequencing Resource Allocation

## Why allocation matters

In genomic surveillance, the total number of sequences you can generate
each week is fixed by lab capacity and budget. The question is not *how
many* to sequence (phylosamp answers that), but *how to distribute* a
fixed number across regions, institutions, and sample sources.

If sequences are allocated in proportion to the samples submitted, the
regions that submit more samples get more sequences, and these are often
the regions that already have the highest sequencing rates.

## The three objectives

survinger supports three optimization objectives. For each, the result
is the allocation of whole sequences that is best for its criterion
among all allocations of `total_capacity` sequences with at least
`min_per_stratum` sequences in every region (2 by default). The
population share `pi_h` of region `h` is taken from the `n_positive`
column of the population data, else from `pop_total`; without either
column the shares are equal.

- **`min_mse`**: Minimize the variance of the estimated share of one
  lineage among positive cases, the quantity that
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  estimates by default. The lineage is `target_lineage`, by default the
  most common lineage in the data other than `"Other"`, and its
  proportion in each region is estimated from the design data. Regions
  with a large population share, and regions in which the proportion of
  the lineage is close to one half, get more sequences. This is Neyman
  allocation in whole sequences.

- **`max_detection`**: Maximize the probability of sequencing at least
  one copy of a variant that is present in one region only. The region
  is taken to be region `h` with probability equal to its population
  share `pi_h`, and the variant to make up a fraction
  `target_prevalence` of the sequences from that region. With `n_h`
  sequences from region `h`, the probability is
  `sum(pi_h * (1 - (1 - target_prevalence)^n_h))`. Each further sequence
  goes to the region where it adds most to this probability, so regions
  with a large share get more sequences, with diminishing returns.

- **`min_imbalance`**: Minimize the deviation from
  population-proportional representation,
  `sum((n_h / total_capacity - pi_h)^2)`. When no region is held at the
  minimum, each region is within one sequence of its proportional share
  `pi_h * total_capacity`.

## Example

``` r

library(survinger)
data(sarscov2_surveillance)

design <- surv_design(
  data = sarscov2_surveillance$sequences,
  strata = ~ region,
  sequencing_rate = sarscov2_surveillance$population[c("region", "seq_rate")],
  population = sarscov2_surveillance$population,
  source_type = "source_type"
)
```

### Optimize for minimum MSE

``` r

alloc_mse <- surv_optimize_allocation(design, "min_mse", total_capacity = 500)
print(alloc_mse)
#> ── Sequencing Allocation ───────────────────────────────────────────────────────
#> Objective: min_mse
#> Total capacity: 500 sequences
#> Strata: 5
#> 
#> # A tibble: 5 × 3
#>   region   n_allocated proportion
#>   <chr>          <int>      <dbl>
#> 1 Region_A         130      0.26 
#> 2 Region_B          42      0.084
#> 3 Region_C          44      0.088
#> 4 Region_D         166      0.332
#> 5 Region_E         118      0.236
plot(alloc_mse)
```

![](allocation-optimization_files/figure-html/min-mse-1.png)

### Optimize for detection

``` r

alloc_det <- surv_optimize_allocation(design, "max_detection",
                                      total_capacity = 500)
print(alloc_det)
#> ── Sequencing Allocation ───────────────────────────────────────────────────────
#> Objective: max_detection
#> Total capacity: 500 sequences
#> Strata: 5
#> 
#> # A tibble: 5 × 3
#>   region   n_allocated proportion
#>   <chr>          <int>      <dbl>
#> 1 Region_A         141      0.282
#> 2 Region_B          25      0.05 
#> 3 Region_C          37      0.074
#> 4 Region_D         166      0.332
#> 5 Region_E         131      0.262
```

### Compare all strategies

``` r

comparison <- surv_compare_allocations(design, total_capacity = 500)
print(comparison)
#> # A tibble: 5 × 4
#>   strategy      total_mse detection_prob  imbalance
#>   <chr>             <dbl>          <dbl>      <dbl>
#> 1 equal          0.000571          0.634 0.0486    
#> 2 proportional   0.000461          0.683 0.00000182
#> 3 min_mse        0.000461          0.683 0.0000292 
#> 4 max_detection  0.000475          0.685 0.00257   
#> 5 min_imbalance  0.000461          0.683 0.00000182
```

`total_mse` and `imbalance` are better when smaller, `detection_prob`
when larger;
[`?surv_compare_allocations`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
gives their formulas. `total_mse` is the variance that `min_mse`
minimizes, for the lineage that `min_mse` uses, here `BA.5`, the most
common lineage in the data other than `"Other"`. `detection_prob` is the
probability that `max_detection` maximizes.

In this example equal allocation is the worst strategy in all three
columns. Proportional allocation, `min_mse` and `min_imbalance` give
allocations that differ by at most two sequences in any region, and
almost the same `total_mse` and `detection_prob`. `max_detection` has
the largest detection probability, 0.685 against 0.683 for proportional
allocation. Compared with proportional allocation it has fewer sequences
in the two regions with the smallest population shares, `Region_B` and
`Region_C`, and more in `Region_A` and `Region_E`; its `total_mse` and
`imbalance` are larger.

### With minimum coverage constraints

``` r

alloc_floor <- surv_optimize_allocation(
  design, "min_mse", total_capacity = 500, min_per_stratum = 50
)
print(alloc_floor)
#> ── Sequencing Allocation ───────────────────────────────────────────────────────
#> Objective: min_mse
#> Total capacity: 500 sequences
#> Strata: 5
#> 
#> # A tibble: 5 × 3
#>   region   n_allocated proportion
#>   <chr>          <int>      <dbl>
#> 1 Region_A         126      0.252
#> 2 Region_B          50      0.1  
#> 3 Region_C          50      0.1  
#> 4 Region_D         160      0.32 
#> 5 Region_E         114      0.228
```

Setting `min_per_stratum = 50` gives every region at least 50 sequences.
`Region_B` and `Region_C`, which get fewer without the minimum, get 50
each, and the other regions give up sequences. The result is the
allocation with the smallest variance among those that give every region
at least 50 sequences.

### Within a budget

Sequencing can cost more in some regions than in others. The cost of one
sequence in each region is a column of the population data, named in
`cost_col`, and `budget` limits the total cost of the allocation. The
costs below are made up for the example, which uses 100 sequences
because the search within a budget takes longer as `total_capacity` and
the number of regions grow. As a rough guide, it takes seconds for about
a hundred sequences and can take minutes for several hundred (see
[`?surv_optimize_allocation`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md)).

``` r

population_cost <- sarscov2_surveillance$population
population_cost$cost <- c(30, 60, 60, 30, 45)
design_cost <- surv_design(
  data = sarscov2_surveillance$sequences,
  strata = ~ region,
  sequencing_rate = sarscov2_surveillance$population[c("region", "seq_rate")],
  population = population_cost,
  source_type = "source_type"
)
alloc_free <- surv_optimize_allocation(design_cost, "min_mse",
                                       total_capacity = 100,
                                       cost_col = "cost")
alloc_free$allocation
#> # A tibble: 5 × 5
#>   region   n_allocated proportion per_sequence_cost allocated_cost
#>   <chr>          <int>      <dbl>             <dbl>          <dbl>
#> 1 Region_A          26       0.26                30            780
#> 2 Region_B           8       0.08                60            480
#> 3 Region_C           9       0.09                60            540
#> 4 Region_D          33       0.33                30            990
#> 5 Region_E          24       0.24                45           1080
alloc_budget <- surv_optimize_allocation(design_cost, "min_mse",
                                         total_capacity = 100,
                                         budget = 3600, cost_col = "cost")
alloc_budget$allocation
#> # A tibble: 5 × 5
#>   region   n_allocated proportion per_sequence_cost allocated_cost
#>   <chr>          <int>      <dbl>             <dbl>          <dbl>
#> 1 Region_A          31       0.31                30            930
#> 2 Region_B           5       0.05                60            300
#> 3 Region_C           6       0.06                60            360
#> 4 Region_D          40       0.4                 30           1200
#> 5 Region_E          18       0.18                45            810
```

Without a budget the costs do not change the allocation, which here
costs 3870. With a budget of 3600, sequences move from the regions with
costs of 60 and 45 to those with a cost of 30, and the allocation costs
3600. It is the allocation with the smallest variance among those of 100
sequences, with at least 2 in each region, that cost at most 3600.

## Choosing an objective

- Use **`min_mse`** when your primary goal is accurate prevalence
  tracking.
- Use **`max_detection`** when the aim is to pick up a variant that is
  still confined to one region. For a variant with the same prevalence
  in every region, the probability of sequencing it depends on the total
  number of sequences only, not on how they are divided.
- Use **`min_imbalance`** when the allocation should follow the
  population shares.

[`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md)
shows the three criteria side by side for each strategy.
