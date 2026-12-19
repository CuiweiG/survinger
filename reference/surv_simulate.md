# Simulate genomic surveillance data

Generates synthetic surveillance datasets with realistic features:
multiple regions with unequal sequencing rates, multiple lineages with
time-varying prevalence, configurable reporting delays, and multiple
sample sources.

## Usage

``` r
surv_simulate(
  n_regions = 5L,
  n_weeks = 26L,
  total_positive_per_week = 1000L,
  sequencing_rates = NULL,
  lineage_dynamics = NULL,
  delay_params = list(mu = 10, size = 3),
  sources = c("clinical", "wastewater", "sentinel"),
  source_weights = c(0.7, 0.2, 0.1),
  seed = NULL,
  stratum_effects = NULL,
  as_of = NULL
)
```

## Arguments

- n_regions:

  Integer. Number of geographic regions. Default 5.

- n_weeks:

  Integer. Number of epiweeks. Default 26.

- total_positive_per_week:

  Integer. Mean total positive cases per week across all regions.
  Default 1000.

- sequencing_rates:

  Numeric vector of length `n_regions`. Per-region sequencing
  probability, greater than 0 and at most 1. If `NULL`, generated from a
  Beta distribution with realistic inequality. Default `NULL`.

- lineage_dynamics:

  Named list of functions, each taking a week number and returning a
  positive weight. If `NULL`, uses a default four-lineage scenario.
  Default `NULL`.

- delay_params:

  List with `mu` and `size` for negative binomial reporting delay.
  Default `list(mu = 10, size = 3)`.

- sources:

  Character vector of sample source types. Default
  `c("clinical", "wastewater", "sentinel")`.

- source_weights:

  Numeric vector (same length as `sources`). Default `c(0.7, 0.2, 0.1)`.

- seed:

  Integer or `NULL`. Random seed. Default `NULL`.

- stratum_effects:

  Persistent differences between regions in the lineage mix. `NULL`
  (default) for none; a single non-negative number, the standard
  deviation of effects drawn once per region and lineage from a normal
  distribution; or a numeric matrix with one row per region and one
  column per lineage. See Details.

- as_of:

  Date, or `NULL`. Reporting cut-off: only sequences with a report date
  on or before this date are returned. Default `NULL`, no cut-off.

## Value

A named list with elements:

- sequences:

  Tibble of individual sequence records.

- population:

  Tibble with one row per region. `seq_rate` is
  `n_sequenced / n_positive`, the share of the cases of the region that
  were sequenced. In a region in which no case was sequenced, which low
  rates and few cases make possible, it is the rate of the region in
  `sequencing_rates` instead, so that every rate is greater than 0, as
  [`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md)
  requires. `pop_total` is a double, as it can exceed the largest
  integer.

- truth:

  Tibble of true lineage prevalence by region and week.

- parameters:

  List of all input parameters. `stratum_effects` is the matrix of
  effects that was used, or `NULL`; `n_unreported` is the number of
  sequences left out because of `as_of`.

## Details

In every week the lineage weights are scaled to proportions that are
common to all regions. The prevalences of a region in a week are these
proportions plus independent normal noise with standard deviation 0.02,
drawn anew for each region and week, so that without `stratum_effects`
no region differs from the others systematically.

With `stratum_effects`, the common proportion of lineage `l` is first
multiplied by `exp(e[r, l])` in region `r` and the result is rescaled to
sum to 1; the weekly noise is added afterwards. The effects `e` are the
same in every week. They are differences in the log odds between
lineages, so adding a constant to a row changes nothing. Effects that
are related to the sequencing rates make the unweighted proportion
differ systematically from the proportion among all cases; effects drawn
at random are related to the rates only by chance.

With `as_of`, `sequences` holds the records reported by that date, as a
data extract taken on that day would. Recent weeks are then incomplete
(right truncation). `truth` and `population` are not truncated: they
describe all sequences, including those reported later, so the
sequencing rates in `population` are the final ones.

With the default `stratum_effects` and `as_of`, `sequences`,
`population` and `truth` for a given `seed` are the same as in earlier
versions, except for the `seq_rate` of a region without any sequence,
which was 0; see the `population` element below.

Within a region, every case has the same probability of being sequenced
in every week, and sequences are independent of each other. Without
`as_of`, data simulated here therefore satisfy the assumptions of the
estimators of this package, and agreement with the simulated truth does
not show how the estimators behave when these assumptions fail. With
`as_of`, the share of cases that are present in `sequences` is below the
sequencing rate in `population` in recent weeks. The delay does not
depend on region or lineage, so weighted prevalences are not biased by
the cut-off, but the finite population correction of
`method = "horvitz_thompson"` then uses a rate that is too high.

A rate of 0 in `sequencing_rates` is an error: the region would have no
sequences and a sequencing rate of 0, which
[`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md)
does not accept. When positive rates draw no sequence by chance, which
low rates and few cases make possible, `sequences` has no rows but its
usual columns, and a warning is given. Such a table cannot be passed to
[`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md),
which needs at least one row.

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 8, seed = 42)
head(sim$sequences)
#> # A tibble: 6 × 7
#>   sequence_id region   source_type lineage collection_date report_date epiweek 
#>   <chr>       <chr>    <chr>       <chr>   <date>          <date>      <chr>   
#> 1 seq_1_1_1   Region_A wastewater  BA.5    2024-01-07      2024-01-10  2024-W01
#> 2 seq_1_1_2   Region_A clinical    BA.5    2024-01-05      2024-01-07  2024-W01
#> 3 seq_1_1_3   Region_A clinical    BA.5    2024-01-05      2024-01-12  2024-W01
#> 4 seq_1_1_4   Region_A clinical    BA.5    2024-01-04      2024-01-09  2024-W01
#> 5 seq_1_1_5   Region_A clinical    XBB.1.5 2024-01-02      2024-01-07  2024-W01
#> 6 seq_1_1_6   Region_A wastewater  XBB.1.5 2024-01-04      2024-01-04  2024-W01
sim$population
#> # A tibble: 3 × 5
#>   region   n_positive n_sequenced seq_rate pop_total
#>   <chr>         <int>       <int>    <dbl>     <dbl>
#> 1 Region_A       4784         265   0.0554    350844
#> 2 Region_B       1163         313   0.269      85291
#> 3 Region_C       2112         197   0.0933    154887

# The first lineage is persistently more common in the region with the
# lowest sequencing rate; records are cut off on 2024-02-20.
effects <- matrix(0, nrow = 3, ncol = 4)
effects[3, 1] <- 1
sim2 <- surv_simulate(n_regions = 3, n_weeks = 8,
                      sequencing_rates = c(0.3, 0.1, 0.02),
                      stratum_effects = effects,
                      as_of = as.Date("2024-02-20"), seed = 42)
max(sim2$sequences$report_date)
#> [1] "2024-02-20"
sim2$parameters$n_unreported
#> [1] 455
```
