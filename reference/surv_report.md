# Print a summary report of a surveillance design

Prints the size and period of the design, the inequality of the
sequencing rates between strata, the effective sample size, the mean
absolute difference between the weighted and the naive prevalence of a
target lineage, and the weekly probability of detecting a lineage at a
given prevalence, with the number of sequences needed for 95% detection.

## Usage

``` r
surv_report(design, target_lineage = NULL, target_prevalence = 0.01)
```

## Arguments

- design:

  A `surv_design` object.

- target_lineage:

  Character or `NULL`. Lineage to focus on. If `NULL`, uses the most
  common non-"Other" lineage of the design data; the levels of a factor
  lineage column that no sequence has are not candidates. If no sequence
  has a lineage, no lineage is selected: the report then names none and
  gives the difference between the weighted and the naive prevalence as
  not available.

- target_prevalence:

  Numeric. Assumed prevalence for detection calculations. Default 0.01.

## Value

Invisibly returns a named list of computed metrics including n_obs,
n_strata, rate_range, gini, effective_n, detection_prob, and mean_bias.
Despite its name, `mean_bias` is not an estimate of bias: it is the mean
absolute difference between the weighted (Hajek) and the naive
prevalence of the target lineage over the periods that have both, as a
proportion.

## Details

Sequences whose lineage is missing are counted in the numbers of the
whole design: the total number of sequences, the effective sample size
and the detection probability, which
[`surv_detection_probability()`](https://cuiweig.github.io/survinger/reference/surv_detection_probability.md)
computes from every sequence. The mean difference between the weighted
and the naive prevalence leaves them out, as
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
does, with one warning. To leave them out everywhere, remove them with
[`surv_filter()`](https://cuiweig.github.io/survinger/reference/surv_filter.md)
first.

The inequality of the sequencing rates is labeled high when their Gini
coefficient is above 0.4, moderate when it is above 0.2, and low
otherwise. How far the weighted and the naive prevalence differ also
depends on how much the lineage mix differs between strata; the report
gives that difference as well.

## See also

[`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md),
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md),
[`surv_detection_probability()`](https://cuiweig.github.io/survinger/reference/surv_detection_probability.md),
[`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md)

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 10, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
surv_report(d)
#> 
#> ── Surveillance System Report ──────────────────────────────────────────────────
#> 
#> ── Design Structure ──
#> 
#> Total sequences: 759
#> Strata: 3
#> Period: 2024-01-01 to 2024-03-10
#> 
#> ── Sequencing Inequality ──
#> 
#> Rate range: 3.95% to 22.03%
#> Rate ratio: 5.6x
#> Gini coefficient: 0.356
#> ℹ Moderate inequality of sequencing rates (Gini > 0.2).
#> 
#> ── Estimation Impact ──
#> 
#> Effective sample size: 573 (75.4% of total)
#> Mean |weighted - naive| difference: 2.28 percentage points
#> 
#> ── Detection Power ──
#> 
#> Target: detect BA.5 at 1% prevalence
#> Weekly detection probability: 53.4%
#> Sequences needed for 95% detection: 299
```
