# Convert a surveillance design to a survey design

Builds a
[`survey::svydesign()`](https://rdrr.io/pkg/survey/man/svydesign.html)
object from a `surv_design`, with the strata and weights that
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
uses, so that the functions of the survey package can be applied to the
same design.

## Usage

``` r
as_svydesign(design, time = "epiweek", lineage = NULL, fpc = FALSE)
```

## Arguments

- design:

  A `surv_design` object.

- time:

  Character or `NULL`. Time aggregation that defines the periods:
  `"epiweek"` (default), `"month"`, `"date"` or a column name, as in
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md).
  With `NULL` the periods are not part of the strata; see Details.

- lineage:

  Character or `NULL`. If given, sequences whose lineage is missing are
  left out, with a warning, as in
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md),
  and the column `surv_target` is added: 1 for a sequence of this
  lineage, 0 for one of another lineage.

- fpc:

  Logical. If `TRUE`, the population size of each stratum, its number of
  sequences divided by its sequencing rate, is passed to survey for a
  finite population correction of `1 - sequencing rate`. Default
  `FALSE`. It is an error when every stratum of the survey design has a
  population of one; see Details.

## Value

A `survey.design2` object as returned by
[`survey::svydesign()`](https://rdrr.io/pkg/survey/man/svydesign.html).
Its data are the sequence records, without those whose time value is
missing unless `time = NULL` and without those whose lineage is missing
if `lineage` is given, with the added columns `surv_weight`,
`surv_rate`, `surv_stratum`, `surv_period` (unless `time = NULL`),
`surv_target` (if `lineage` is given) and `surv_fpc` (if `fpc = TRUE`).

## Details

[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
treats each period as a stratified simple random sample of its own: the
number of sequences in a stratum in a period is taken as fixed, and the
variance is computed within these stratum-by-period cells. With `time`
set, the survey design therefore has one stratum per cell
(`surv_stratum`), and a period is selected with
[`subset()`](https://rdrr.io/r/base/subset.html) or
[`survey::svyby()`](https://rdrr.io/pkg/survey/man/svyby.html) on
`surv_period`.

What carries over:

- the sequence records, one row and one sampling unit per sequence;

- the weights, `1 / sequencing rate` of the stratum (`surv_weight`);

- the strata, as stratum-by-period cells (`surv_stratum`);

- the sequencing rate of the stratum (`surv_rate`);

- with `fpc = TRUE`, the population size of each stratum of the survey
  design (`surv_fpc`): its number of sequences divided by the sequencing
  rate, so that the sampling fraction is the sequencing rate. Sizes are
  passed instead of the rates because survey reads a column without a
  value below 1 as sizes, which would fail when every rate is 1. survey
  cannot take the correction when every population size is 1, that is
  when every stratum of the survey design has one sequence and a
  sequencing rate of 1, and the function stops. Every case is then
  sequenced, so the Horvitz-Thompson standard error is 0; `fpc = FALSE`
  builds the design without the correction.

On this design,
[`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
of `surv_target` in a period gives the estimate and the standard error
of `method = "hajek"` with `fpc = FALSE`, and those of
`method = "horvitz_thompson"` with `fpc = TRUE`.

What does not carry over:

- Population shares. `method = "poststratified"` is not a property of
  the design; apply
  [`survey::postStratify()`](https://rdrr.io/pkg/survey/man/postStratify.html)
  to a period to get it.

- Weights stored with
  [`surv_set_weights()`](https://cuiweig.github.io/survinger/reference/surv_set_weights.md).
  The estimators do not use them, and neither does this function.

- The intervals. `ci_lower` and `ci_upper` of
  [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
  are Wilson intervals on the Kish effective sample size, which no
  method of
  [`survey::svyciprop()`](https://rdrr.io/pkg/survey/man/svyciprop.html)
  reproduces; see
  [`surv_design_ci()`](https://cuiweig.github.io/survinger/reference/surv_design_ci.md).

- The treatment of thin periods. survey stops when a stratum has one
  sampling unit, unless `options(survey.lonely.psu = "certainty")` is
  set, which gives such a cell no variance, as this package does.
  Periods with fewer than `min_obs` sequences are not flagged.

- Clustering, delay fits and the columns of the population table other
  than the sequencing rate. The design has no clusters: sequences from
  one laboratory or outbreak are treated as independent.

With `time = NULL` the strata are those of the `surv_design` and the
periods are domains. Point estimates of a period are the same, but the
standard errors are not those of this package, because the domain
variance treats the number of sequences per period as random.

Missing time values are treated as in
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md).
A sequence whose time value is missing, for example one without a
collection date, cannot be assigned to a period: with `time` set, it is
left out of the survey design, and a warning gives the number of such
sequences. When no sequence has a time value, the design would have no
rows and the function stops. With `time = NULL` every sequence is kept.

Missing lineages are treated as in
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
as well. With `lineage` given, a sequence whose lineage is missing
cannot be counted for or against the lineage: it is left out of the
survey design, and a warning gives the number of such sequences, counted
among those with a time value.
[`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
of `surv_target` in a period then gives the estimate and the standard
error of this package without `na.rm = TRUE`; with `fpc = TRUE`, the
population sizes are computed from the sequences that are kept. When no
sequence is left, the function stops. Without `lineage`, sequences whose
lineage is missing are kept.

## See also

[`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md),
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md),
[`surv_design_ci()`](https://cuiweig.github.io/survinger/reference/surv_design_ci.md)

## Examples

``` r
sim <- surv_simulate(n_regions = 3, n_weeks = 6,
                     total_positive_per_week = 4000, seed = 1)
d <- surv_design(sim$sequences, ~ region,
                 sim$population[c("region", "seq_rate")], sim$population)
if (requireNamespace("survey", quietly = TRUE)) {
  old <- options(survey.lonely.psu = "certainty")
  des <- as_svydesign(d, lineage = "BA.5")
  print(survey::svyby(~surv_target, ~surv_period, des, survey::svymean))
  options(old)
}
#>          surv_period surv_target         se
#> 2024-W01    2024-W01   0.5788492 0.03520705
#> 2024-W02    2024-W02   0.4988461 0.03456811
#> 2024-W03    2024-W03   0.5412251 0.03513878
#> 2024-W04    2024-W04   0.5142350 0.03476673
#> 2024-W05    2024-W05   0.5174972 0.03719451
#> 2024-W06    2024-W06   0.5737022 0.03445592
surv_lineage_prevalence(d, "BA.5")$estimates[c("time", "prevalence", "se")]
#> # A tibble: 6 × 3
#>   time     prevalence     se
#>   <chr>         <dbl>  <dbl>
#> 1 2024-W01      0.579 0.0352
#> 2 2024-W02      0.499 0.0346
#> 3 2024-W03      0.541 0.0351
#> 4 2024-W04      0.514 0.0348
#> 5 2024-W05      0.517 0.0372
#> 6 2024-W06      0.574 0.0345
```
