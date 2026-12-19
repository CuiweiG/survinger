# Delay-Adjusted Nowcasting

## The right-truncation problem

From sample collection to sequence upload, there is a delay of typically
1–4 weeks. This means that when you look at the latest data, the most
recent weeks are always incomplete — not because fewer people were
infected, but because results have not arrived yet.

If you ignore this and plot raw counts, you see a false decline in the
most recent weeks. This is called **right-truncation bias**.

## Estimating the delay distribution

survinger fits a parametric delay distribution accounting for the fact
that we can only observe delays shorter than the time elapsed since
collection (right-truncation correction).

``` r

library(survinger)
data(sarscov2_surveillance)

design <- surv_design(
  data = sarscov2_surveillance$sequences,
  strata = ~ region,
  sequencing_rate = sarscov2_surveillance$population[c("region", "seq_rate")],
  population = sarscov2_surveillance$population
)

delay_fit <- surv_estimate_delay(design, distribution = "negbin")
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
plot(delay_fit)
```

![](delay-correction_files/figure-html/delay-fit-1.png)

## Reporting probability

Given the fitted delay, we can ask: what fraction of sequences collected
*d* days ago have been reported by now?

``` r

days <- c(7, 14, 21, 28)
probs <- surv_reporting_probability(delay_fit, delta = days)
data.frame(days_ago = days, prob_reported = round(probs, 3))
#>   days_ago prob_reported
#> 1        7         0.404
#> 2       14         0.797
#> 3       21         0.949
#> 4       28         0.989
```

Sequences collected 7 days ago may only be partially reported, while
those from 28 days ago are nearly complete.

## Nowcasting

Nowcasting inflates observed counts by dividing by the reporting
probability, giving a better estimate of the true number:

``` r

nowcast <- surv_nowcast_lineage(design, delay_fit, "BA.2.86")
plot(nowcast)
```

![Observed (gray bars) vs nowcasted (orange line) counts for
BA.2.86](delay-correction_files/figure-html/nowcast-1.png)

Observed (gray bars) vs nowcasted (orange line) counts for BA.2.86

The gray bars show what has been observed; the orange line shows the
delay-corrected estimate. In these example data the last report date is
four weeks after the last collection date, so even the most recent week
is more than 99% reported and the two hardly differ: the nowcast adds
0.23 sequences to the 33 observed in the last week, and less than 0.05
in every earlier week.

## Combined design + delay correction

[`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)
applies the design weights and divides the counts of each week and
stratum by their reporting probability:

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

The `mean_report_prob` column shows how complete each week’s data is. A
low value does not by itself mean that the prevalence estimate has
moved. Prevalence is a proportion, and a reporting probability that is
the same for every stratum of a week divides the numerator and the
denominator alike and cancels. With one delay distribution for all
strata, as fitted above, the strata of a week differ in reporting
probability only through their median collection dates, so the estimate
stays close to the design-weighted estimate of
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md).
Its standard error has its own design term,
`p * (1 - p) * sum(w^2 * n) / sum(w * n)^2`, with sums over the cells of
the week, their weights `w` and their numbers of records `n` (see
[`?surv_adjusted_prevalence`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)).
It can therefore differ from the standard error of
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
even in complete weeks, in either direction. A delay term adds to it in
incomplete weeks.

Delays that differ between strata do not cancel. A stratum that reports
more slowly is under-represented in recent weeks, and the unadjusted
proportion leans toward the strata that report faster. To allow for
this, fit the delay by stratum. The adjusted prevalence and the nowcast
then use, for each record, the delay distribution of its stratum:

``` r

delay_by_region <- surv_estimate_delay(design, strata = ~ region)
adjusted_region <- surv_adjusted_prevalence(design, delay_by_region,
                                            "BA.2.86")
design_only <- surv_lineage_prevalence(design, "BA.2.86")

data.frame(
  week = tail(adjusted$estimates$time, 4),
  design_only = round(tail(design_only$estimates$prevalence, 4), 4),
  pooled_delay = round(tail(adjusted$estimates$prevalence, 4), 4),
  delay_by_region = round(tail(adjusted_region$estimates$prevalence, 4), 4)
)
#>       week design_only pooled_delay delay_by_region
#> 1 2024-W23      0.6771       0.6771          0.6771
#> 2 2024-W24      0.4690       0.4690          0.4690
#> 3 2024-W25      0.3428       0.3427          0.3426
#> 4 2024-W26      0.6313       0.6313          0.6314
```

In these example data the regions have similar delays, and the last
report date is four weeks after the last collection date, so nearly all
sequences of every week are in the data. The three estimates therefore
differ by less than 0.001. For a stratified fit,
[`surv_reporting_probability()`](https://cuiweig.github.io/survinger/reference/surv_reporting_probability.md)
needs its `stratum` argument:

``` r

surv_reporting_probability(delay_by_region, delta = 7, stratum = "Region_C")
#> [1] 0.3159976
```

## Choosing a delay distribution

- **`negbin`** (default): Handles overdispersion well. Recommended for
  most settings.
- **`poisson`**: Use when delays are very regular (rare).
- **`lognormal`**: Use when delays have a heavy right tail.
- **`nonparametric`**: The product-limit estimator for right-truncated
  data, which assumes no distributional form. It estimates the
  distribution of the delay given that the delay is no longer than the
  longest one the data can show, at most `max_delay` days, so its
  reporting probabilities are too high if longer delays occur. Its
  values for long delays rest on the earliest records only. Use it to
  check a parametric fit when the records were collected over a period
  several times longer than the delays.
