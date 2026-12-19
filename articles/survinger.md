# Introduction to survinger

## The problem

In pathogen genomic surveillance, public health agencies sequence a
share of the positive samples and track the frequencies of lineages over
time, to detect new variants and follow their spread.

The share of the cases that is sequenced often differs between regions
and institutions. A well-resourced capital city might sequence 15% of
its positive cases, and a rural area 0.5%. If the share of a variant is
estimated by counting sequences, each region counts in proportion to its
number of sequences rather than its number of cases, so the estimate
follows the regions that sequence most, whatever circulates elsewhere.

Sequences also arrive with a delay: 1–4 weeks can pass between sample
collection and sequence upload, so the counts of the most recent weeks
are incomplete.

**survinger** weights each sequence by the inverse of the sequencing
rate of its stratum, and divides the counts of recent weeks by the
estimated probability that a sequence has been reported.

## What survinger does

The package covers three tasks:

1.  **Resource allocation**: Given a fixed number of sequences, how
    should they be divided among regions and sources, to estimate
    prevalence precisely or to detect a new variant?

2.  **Design-weighted estimation**: Given that sequencing rates differ,
    how should lineage prevalence be estimated?

3.  **Delay-adjusted nowcasting**: Given that recent data are
    incomplete, how many sequences of each recent week are still to be
    reported?

## Quick start

``` r

library(survinger)

# Load example data (simulated, 5 regions, 26 weeks)
data(sarscov2_surveillance)
sim <- sarscov2_surveillance

# Create a surveillance design object
design <- surv_design(
  data = sim$sequences,
  strata = ~ region,
  sequencing_rate = sim$population[c("region", "seq_rate")],
  population = sim$population,
  source_type = "source_type"
)
print(design)
#> ── Genomic Surveillance Design ─────────────────────────────────────────────────
#> Observations: 1,349
#> Strata: 5 (region)
#> Date range: 2024-01-01 to 2024-06-30
#> Lineages: 4
#> Sources: clinical, sentinel, wastewater
#> Weight range: [6.901, 225.741]
```

The design object captures the stratification structure and computes
inverse-probability weights automatically.

## Comparing weighted vs naive estimates

The design-weighted estimate weights each sequence by the inverse of the
sequencing rate of its region, so that each region counts in proportion
to its cases rather than its sequences. The naive estimate is the plain
proportion of the sequences.

``` r

weighted <- surv_lineage_prevalence(design, "BA.2.86", method = "hajek")
naive <- surv_naive_prevalence(design, "BA.2.86")
surv_compare_estimates(weighted, naive)
```

![Weighted vs naive prevalence estimates for
BA.2.86](survinger_files/figure-html/comparison-1.png)

Weighted vs naive prevalence estimates for BA.2.86

The gap between the two lines is the difference that the weights make.
In these simulated data every region has the same lineage mix apart from
random variation, so the gap is not a systematic error of the naive
estimate: it changes sign from week to week, and the naive estimate is
the higher of the two in 14 of the 26 weeks. Weighting corrects a
systematic error when the regions that sequence more have a different
lineage mix, as in
[`vignette("real-world-ecdc")`](https://cuiweig.github.io/survinger/articles/real-world-ecdc.md).

## Optimizing resource allocation

If you have 500 sequencing slots this week, how should you distribute
them?

``` r

alloc <- surv_optimize_allocation(design, "min_mse", total_capacity = 500)
print(alloc)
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
```

Compare with alternative strategies:

``` r

surv_compare_allocations(design, total_capacity = 500)
#> # A tibble: 5 × 4
#>   strategy      total_mse detection_prob  imbalance
#>   <chr>             <dbl>          <dbl>      <dbl>
#> 1 equal          0.000571          0.634 0.0486    
#> 2 proportional   0.000461          0.683 0.00000182
#> 3 min_mse        0.000461          0.683 0.0000292 
#> 4 max_detection  0.000475          0.685 0.00257   
#> 5 min_imbalance  0.000461          0.683 0.00000182
```

## Delay correction

Estimate the reporting delay distribution and nowcast recent counts:

``` r

delay_fit <- surv_estimate_delay(design)
print(delay_fit)
#> ── Reporting Delay Distribution ────────────────────────────────────────────────
#> Distribution: "negbin"
#> Strata: none (pooled)
#> Observations: 1349
#> Mean observed delay: 9.9 days (not corrected for truncation)
#> 
#> # A tibble: 1 × 5
#>   stratum distribution    mu  size converged
#>   <chr>   <chr>        <dbl> <dbl> <lgl>    
#> 1 all     negbin        9.95  3.51 TRUE

nowcast <- surv_nowcast_lineage(design, delay_fit, "BA.2.86")
plot(nowcast)
```

![](survinger_files/figure-html/delay-1.png)

## Combined correction

[`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)
applies the design weights and divides the counts of each week and
stratum by their reporting probability. In these data nearly every
sequence has been reported, so its estimates differ from those of
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
by less than 0.0001;
[`vignette("delay-correction")`](https://cuiweig.github.io/survinger/articles/delay-correction.md)
explains when the correction changes the estimate.

``` r

adjusted <- surv_adjusted_prevalence(design, delay_fit, "BA.2.86")
print(adjusted)
#> ── Design-Weighted Delay-Adjusted Prevalence ───────────────────────────────────
#> Correction: "design:hajek+delay:direct"
#> 
#> # A tibble: 26 × 9
#>    time     lineage n_obs_raw n_obs_adjusted prevalence     se ci_lower ci_upper
#>    <chr>    <chr>       <int>          <dbl>      <dbl>  <dbl>    <dbl>    <dbl>
#>  1 2024-W01 BA.2.86        53             53    0       0             0   0     
#>  2 2024-W02 BA.2.86        68             68    0.00597 0.0178        0   0.0408
#>  3 2024-W03 BA.2.86        40             40    0.143   0.126         0   0.389 
#>  4 2024-W04 BA.2.86        41             41    0       0             0   0     
#>  5 2024-W05 BA.2.86        48             48    0       0             0   0     
#>  6 2024-W06 BA.2.86        52             52    0       0             0   0     
#>  7 2024-W07 BA.2.86        62             62    0.00740 0.0204        0   0.0473
#>  8 2024-W08 BA.2.86        55             55    0.0195  0.0332        0   0.0847
#>  9 2024-W09 BA.2.86        43             43    0.0261  0.0480        0   0.120 
#> 10 2024-W10 BA.2.86        46             46    0.0697  0.0621        0   0.191 
#> # ℹ 16 more rows
#> # ℹ 1 more variable: mean_report_prob <dbl>
```

## Detection power

How likely is the current system to detect a variant at 1% prevalence?

``` r

det <- surv_detection_probability(design, true_prevalence = 0.01)
cat("Weekly detection probability:", round(det$overall, 3), "\n")
#> Weekly detection probability: 0.406
cat("Required sequences for 95% detection:", surv_required_sequences(0.01), "\n")
#> Required sequences for 95% detection: 299
```

## How survinger differs from phylosamp

The [phylosamp](https://CRAN.R-project.org/package=phylosamp) package
provides sample size calculations for variant surveillance — it answers
*“how many sequences do I need in total?”*

survinger starts from a fixed capacity: *“How do I divide it among
strata, and how do I estimate prevalence from sequences sampled at
unequal rates?”*

The two can be used together: phylosamp for the total number of
sequences, survinger for dividing them and for the estimates.

## Next steps

- [`vignette("allocation-optimization")`](https://cuiweig.github.io/survinger/articles/allocation-optimization.md)
  — resource allocation
- [`vignette("delay-correction")`](https://cuiweig.github.io/survinger/articles/delay-correction.md)
  — delay estimation and nowcasting
