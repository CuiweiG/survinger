# survinger

*Design-adjusted inference for pathogen lineage surveillance under
unequal sequencing and reporting delays*

## The problem

Genomic surveillance systems sequence unevenly. In the approximate rates
of the ECDC example below, Denmark sequences 12% of its cases and
Romania 0.3%. If you estimate lineage prevalence by counting sequences,
Denmark, with 4% of the cases, gets 17% of the weight, whatever is
circulating in the other countries.

**In an example built from ECDC’s weekly variant counts for five EU
countries, the naive count differs from the design-weighted estimate by
up to 7.9 percentage points** (XBB.1.5-like lineages; 2.4 points on
average over 46 weeks). The example uses the rows that ECDC takes from
GISAID; ECDC’s file also has rows from TESSy, which largely report the
same sequences, so they are left out, and the counts are not capped. The
records are reconstructed from these weekly counts, with collection
dates within the week and reporting delays simulated, and the sequencing
rates are approximate. The example shows how large the correction can
be, not an error measured against known prevalence.

survinger weights each sequence by the inverse of its stratum’s
sequencing rate, using Horvitz-Thompson or Hajek estimators with Wilson
score confidence intervals.

## A simulation with known prevalence

![Mean absolute error of the naive and the design-weighted estimate
against the inequality of the sequencing rates, in simulated
data](reference/figures/fig6_benchmark.png)

In a simulation from `data-raw/make_readme_figures.R` (5 regions over 12
weeks; the prevalence of the lineage falls from 30% in the region that
sequences most to 5% in the one that sequences least; 50 replicates at
each of 6 levels of inequality), the pooled Hajek estimate is on average
0.4–1.2 percentage points from the true prevalence and the naive
estimate 2.0–6.0 points. Both errors grow with the inequality of the
sequencing rates (mean Gini coefficient 0.13 to 0.40). This is a single
scenario, and it checks only the point estimates: the estimators, their
standard errors and their intervals have not yet been validated against
known truth in a systematic simulation study.

## Where the difference comes from

![Proportion of XBB.1.5-like lineages in each country minus the
design-weighted estimate, by week, in the ECDC
example](reference/figures/fig3_bias_heatmap.png)

For each country and week of the ECDC example, the figure shows the
proportion of XBB.1.5-like among the country’s sequences minus the
design-weighted estimate for the five countries; the differences range
from −31 to +46 percentage points. The naive count weights each country
by its share of the sequences instead of its share of the cases. Denmark
has 17% of the sequences but 4% of the cases, and its proportion is
below the weighted estimate in 36 of its 46 weeks, so the naive count
gives too much weight to a country where XBB.1.5-like is less common
than average. The sign and size of the differences change from week to
week, so no single correction factor fixes the naive count. survinger
gives each stratum one sequencing rate, used for every period.

## When weighting changes little

![Naive and design-weighted prevalence of XBB.1.5 by week in the COG-UK
example](reference/figures/figA_necessity.png)

The figure shows a second example, built by `data-raw/process_coguk.R`
from 65,166 COG-UK sequences from the four UK nations in the first half
of 2023, with approximate sequencing rates. The rates differ about
5-fold, but England, Scotland and Wales, with 96% of the cases, sequence
12–15% of them. The naive and design-weighted estimates of XBB.1.5
differ by at most 1.9 percentage points, and in none of the 27 weeks is
only one of them at or above the 20% line. Weighting changes an estimate
only when the shares of the strata in the sequences differ from their
shares of the cases and their lineage mix differs as well.

------------------------------------------------------------------------

## Installation

``` r

# Stable release from CRAN
install.packages("survinger")

# Development version from GitHub
# install.packages("remotes")
# remotes::install_github("CuiweiG/survinger")
```

Releases are published on CRAN: the CRAN badge above shows the current
one, and `NEWS.md` gives the CRAN release date of each released version.
The `main` branch on GitHub is the development version and can be ahead
of CRAN. The GitHub releases page may lag behind CRAN, so it does not
show which release is current.

## Quick example

``` r

library(survinger)

# Simulate surveillance data (or use your own)
sim <- surv_simulate(n_regions = 5, n_weeks = 26, seed = 42)

# Create design from surveillance data
design <- surv_design(
  data = sim$sequences, strata = ~ region,
  sequencing_rate = sim$population[c("region", "seq_rate")],
  population = sim$population
)

# Design-weighted prevalence
surv_lineage_prevalence(design, "BA.2.86")

# Or build the design and estimate in one call:
surv_estimate(
  data = sim$sequences, strata = ~ region,
  sequencing_rate = sim$population[c("region", "seq_rate")],
  population = sim$population, lineage = "BA.2.86"
)

# With delay correction
delay <- surv_estimate_delay(design)
surv_adjusted_prevalence(design, delay, "BA.2.86")

# How should I allocate 500 sequences?
surv_optimize_allocation(design, "min_mse", total_capacity = 500)

# Weekly probability of detecting a lineage at 1% prevalence
surv_detection_probability(design, true_prevalence = 0.01)

# One-page diagnostic
surv_report(design)
```

## Functions

### Design & data

| Function | Purpose |
|----|----|
| [`surv_design()`](https://cuiweig.github.io/survinger/reference/surv_design.md) | Create design with inverse-probability weights |
| [`surv_simulate()`](https://cuiweig.github.io/survinger/reference/surv_simulate.md) | Generate synthetic surveillance data |
| [`surv_filter()`](https://cuiweig.github.io/survinger/reference/surv_filter.md) | Subset a design by filter criteria |
| [`surv_update_rates()`](https://cuiweig.github.io/survinger/reference/surv_update_rates.md) | Update sequencing rates |
| [`surv_set_weights()`](https://cuiweig.github.io/survinger/reference/surv_set_weights.md) | Deprecated, to be removed in 0.2.0: stores weights that no estimate uses (use [`surv_update_rates()`](https://cuiweig.github.io/survinger/reference/surv_update_rates.md)) |

### Prevalence estimation

| Function | Purpose |
|----|----|
| [`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md) | Hajek / HT / post-stratified prevalence |
| [`surv_naive_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_naive_prevalence.md) | Unweighted baseline prevalence |
| [`surv_prevalence_by()`](https://cuiweig.github.io/survinger/reference/surv_prevalence_by.md) | Prevalence by subgroup (region, source, etc.) |
| [`surv_estimate()`](https://cuiweig.github.io/survinger/reference/surv_estimate.md) | Pipe-friendly one-call analysis |

### Delay correction & nowcasting

| Function | Purpose |
|----|----|
| [`surv_estimate_delay()`](https://cuiweig.github.io/survinger/reference/surv_estimate_delay.md) | Right-truncation-corrected delay fitting |
| [`surv_reporting_probability()`](https://cuiweig.github.io/survinger/reference/surv_reporting_probability.md) | Cumulative reporting probability |
| [`surv_nowcast_lineage()`](https://cuiweig.github.io/survinger/reference/surv_nowcast_lineage.md) | Delay-adjusted nowcast |
| [`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md) | Combined design + delay correction |

### Resource allocation

| Function | Purpose |
|----|----|
| [`surv_optimize_allocation()`](https://cuiweig.github.io/survinger/reference/surv_optimize_allocation.md) | Integer allocation for 3 objectives, optionally within a budget |
| [`surv_compare_allocations()`](https://cuiweig.github.io/survinger/reference/surv_compare_allocations.md) | Benchmark all allocation strategies |
| [`surv_required_sequences()`](https://cuiweig.github.io/survinger/reference/surv_required_sequences.md) | Sample size for target detection power |

### Diagnostics & reporting

| Function | Purpose |
|----|----|
| [`surv_detection_probability()`](https://cuiweig.github.io/survinger/reference/surv_detection_probability.md) | Variant detection power |
| [`surv_power_curve()`](https://cuiweig.github.io/survinger/reference/surv_power_curve.md) | Detection probability across prevalence range |
| [`surv_compare_estimates()`](https://cuiweig.github.io/survinger/reference/surv_compare_estimates.md) | Weighted vs naive side-by-side plot |
| [`surv_design_effect()`](https://cuiweig.github.io/survinger/reference/surv_design_effect.md) | Design effect over time |
| [`surv_sensitivity()`](https://cuiweig.github.io/survinger/reference/surv_sensitivity.md) | Sensitivity analysis across all methods |
| [`surv_report()`](https://cuiweig.github.io/survinger/reference/surv_report.md) | Surveillance system diagnostic |
| [`surv_quality()`](https://cuiweig.github.io/survinger/reference/surv_quality.md) | One-row quality metrics |

### Tidyverse integration

| Function | Purpose |
|----|----|
| [`tidy()`](https://generics.r-lib.org/reference/tidy.html) / [`glance()`](https://generics.r-lib.org/reference/glance.html) | Broom-style tidying of prevalence, nowcast, allocation and delay results ([`glance()`](https://generics.r-lib.org/reference/glance.html): prevalence and delay results) |
| [`surv_bind()`](https://cuiweig.github.io/survinger/reference/surv_bind.md) | Combine multiple prevalence estimates |
| [`surv_table()`](https://cuiweig.github.io/survinger/reference/surv_table.md) | Estimates, an allocation or delay parameters as a table, for example for [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html) |
| [`theme_survinger()`](https://cuiweig.github.io/survinger/reference/theme_survinger.md) | A minimal ggplot2 theme with a panel border |

## How it differs from existing tools

Other packages do each part of this better. The table lists the closest
ones.

| Tool | Better than survinger at | Does not do |
|----|----|----|
| survey (with srvyr as a dplyr front end) | Design-based estimation in general: clustered and multistage designs, finite population corrections, linearization or replicate-weight variances, calibration to known totals (`postStratify()`, `rake()`, `calibrate()`), and seven interval methods in `svyciprop()` built on the design-based variance | No surveillance workflow: building weights from sequencing rates, looping over weeks and handling thin weeks are left to the user; no delay correction, allocation, detection calculations or simulator |
| stratallo, optimall, PracTools | Optimum allocation: Neyman-Tschuprow allocation with lower and upper bounds, minimum cost under a variance constraint and multi-domain allocation (stratallo); exact integer Neyman or Wright allocation and multiwave designs (optimall); proportional, Neyman, cost-constrained and variance-constrained allocation for stratified simple random sampling (`strAlloc()` in PracTools) | Generic survey tools: the user supplies stratum sizes and standard deviations; nothing lineage- or detection-specific and no link to sequence records |
| baselinenowcast, `surveillance::nowcast()`, NobBS, epinowcast | Nowcasts with uncertainty, from Bayesian right-truncation models (`surveillance::nowcast()` with `"bayes.trunc"`, NobBS, epinowcast) or from past nowcast errors (baselinenowcast, which needs neither Stan nor JAGS); change points or time-varying delays. NobBS needs JAGS, and epinowcast is distributed through r-universe | Counts only: none weights by sequencing rate or returns lineage proportions |
| phylosamp | Sample size and detection probability with detection biases between variants, for cross-sectional and periodic sampling | No prevalence estimation from sequence records with design weights, no allocation across strata, no delay correction |

survinger combines these steps for one-stage stratified designs with one
known sequencing rate per stratum: the design-weighted weekly prevalence
of a lineage next to the naive proportion, a nowcast that divides counts
by a point estimate of the reporting probability, the allocation of a
fixed number of sequences, and detection probabilities.

## Example data and checks

- **ECDC example**
  ([`vignette("real-world-ecdc")`](https://cuiweig.github.io/survinger/articles/real-world-ecdc.md)):
  115,799 records reconstructed from the weekly variant counts that ECDC
  takes from GISAID for five EU countries in 2023, one record per
  sequence; ECDC’s rows from TESSy, which largely report the same
  sequences, are left out, and the counts are not capped. The
  approximate sequencing rates have a 40-fold range; collection dates
  within the week and reporting delays are simulated.
- **COG-UK example**: 65,166 individual sequences from the four UK
  nations; sequencing rates are approximated from published UKHSA
  figures and reporting delays are simulated. This example is not part
  of the package: it is built by `data-raw/process_coguk.R` in the
  [GitHub repository](https://github.com/CuiweiG/survinger).
- The tests compare the Hajek estimate and standard error with
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  on a stratified design without a finite population correction, and the
  Horvitz-Thompson standard error with
  [`survey::svytotal()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  on one with the correction (`fpc` set to the stratum sizes `N_h`).
- [`as_svydesign()`](https://cuiweig.github.io/survinger/reference/as_svydesign.md)
  converts a design to a
  [`survey::svydesign()`](https://rdrr.io/pkg/survey/man/svydesign.html)
  object with the same weights and one stratum per stratum and period,
  on which
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  returns the Hajek estimate and standard error of every period (and the
  Horvitz-Thompson ones with `fpc = TRUE`). Two conditions apply: a
  period is selected with
  [`survey::svyby()`](https://rdrr.io/pkg/survey/man/svyby.html) or
  [`subset()`](https://rdrr.io/r/base/subset.html) on `surv_period`, and
  `options(survey.lonely.psu = "certainty")` is needed when a stratum
  has a single sequence in a period.
  [`vignette("survey-agreement")`](https://cuiweig.github.io/survinger/articles/survey-agreement.md)
  shows the numbers side by side.
- [`surv_design_ci()`](https://cuiweig.github.io/survinger/reference/surv_design_ci.md)
  computes the logit and Korn-Graubard intervals of
  [`survey::svyciprop()`](https://rdrr.io/pkg/survey/man/svyciprop.html)
  from the design-based standard error, as an alternative to the stored
  Wilson intervals.
- [`surv_simulate()`](https://cuiweig.github.io/survinger/reference/surv_simulate.md)
  can give regions persistent differences in lineage mix
  (`stratum_effects`) and cut the records off at a reporting date
  (`as_of`); the sampling within a region and week still follows the
  assumptions of the estimators, and the cut-off does not depend on
  region or lineage.
- The intervals are Wilson score intervals on the Kish effective sample
  size. For a simple random sample, the coverage of Wilson intervals
  stays close to nominal on average, with dips for proportions very near
  0 or 1 (Brown, Cai and DasGupta 2001); here they do not use the
  design-based standard error and can be too narrow when the lineage is
  concentrated in strata with low sequencing rates.
- The tests fit the negative binomial delay model to one simulated data
  set of 5,000 delays, none of them truncated, and to one of 8,000
  records of which 5,142 are reported by the reference date; in both,
  the estimates are close to the true mean and size.

## Data sources

- **ECDC example**: European Centre for Disease Prevention and Control,
  *Data on SARS-CoV-2 variants in the EU/EEA*,
  <https://www.ecdc.europa.eu/en/publications-data/data-virus-variants-covid-19-eueea>,
  file
  `https://opendata.ecdc.europa.eu/covid19/virusvariant/csv/data.csv`.
  ECDC stopped updating the data set on 1 December 2023, and its last
  week is week 47 of 2023. The copy used, `data-raw/ecdc_raw.rds`, was
  added to the repository in March 2026. ECDC allows the data to be used
  in line with its copyright policy and with GISAID’s data usage policy.
  The rows used are those that ECDC takes from GISAID EpiCoV (Khare et
  al. 2021); we gratefully acknowledge the originating and submitting
  laboratories of these sequence data.
- **COG-UK example**: metadata of the COVID-19 Genomics UK Consortium
  (COG-UK consortium 2020),
  `https://cog-uk.s3.climb.ac.uk/phylogenetics/latest/cog_metadata.csv.gz`.
  The copy used, `data-raw/coguk_raw.rds`, was added to the repository
  in March 2026. The sample dates, Pango lineages, nations and the
  pillar 2 flag come from this file. The reporting delays are simulated.
  The numbers of positive cases per nation, from which the sequencing
  rates are computed, are approximate values written into
  `data-raw/process_coguk.R`, where they are attributed to UKHSA
  dashboards; they were not downloaded.
- **Simulation**: the data of the first figure are simulated by
  [`surv_simulate()`](https://cuiweig.github.io/survinger/reference/surv_simulate.md)
  with fixed seeds in `data-raw/make_readme_figures.R`; no external data
  enter that figure.

## Vignettes

- [`vignette("survinger")`](https://cuiweig.github.io/survinger/articles/survinger.md)
  — Quick start
- [`vignette("allocation-optimization")`](https://cuiweig.github.io/survinger/articles/allocation-optimization.md)
  — Resource allocation
- [`vignette("delay-correction")`](https://cuiweig.github.io/survinger/articles/delay-correction.md)
  — Delay estimation and nowcasting
- [`vignette("real-world-ecdc")`](https://cuiweig.github.io/survinger/articles/real-world-ecdc.md)
  — ECDC case study
- [`vignette("survey-agreement")`](https://cuiweig.github.io/survinger/articles/survey-agreement.md)
  — Agreement with the survey package

## References

- Brown LD, Cai TT, DasGupta A (2001). Interval estimation for a
  binomial proportion. *Statistical Science* 16(2):101-133.
  <doi:10.1214/ss/1009213286>
- COVID-19 Genomics UK (COG-UK) consortium (2020). An integrated
  national scale SARS-CoV-2 genomic surveillance network. *The Lancet
  Microbe* 1(3):e99-e100. <doi:10.1016/S2666-5247(20)30054-9>
- Horvitz DG, Thompson DJ (1952). A generalization of sampling without
  replacement from a finite universe. *Journal of the American
  Statistical Association* 47(260):663-685.
  <doi:10.1080/01621459.1952.10483446>
- Kalbfleisch JD, Lawless JF (1989). Inference based on retrospective
  ascertainment: an analysis of the data on transfusion-related AIDS.
  *Journal of the American Statistical Association* 84(406):360-372.
  <doi:10.1080/01621459.1989.10478780>
- Khare S et al. (2021). GISAID’s role in pandemic response. *China CDC
  Weekly* 3(49):1049-1051. <doi:10.46234/ccdcw2021.255>
- Kish L (1965). *Survey Sampling*. Wiley, New York.
- Korn EL, Graubard BI (1998). Confidence intervals for proportions with
  small expected number of positive counts estimated from survey data.
  *Survey Methodology* 24(2):193-201.
- Lawless JF (1994). Adjustments for reporting delays and the prediction
  of occurred but not reported events. *Canadian Journal of Statistics*
  22(1):15-31. <doi:10.2307/3315826.n1>
- Lumley T (2004). Analysis of complex survey samples. *Journal of
  Statistical Software* 9(8):1-19. <doi:10.18637/jss.v009.i08>
- Särndal CE, Swensson B, Wretman J (1992). *Model Assisted Survey
  Sampling*. Springer, New York. <doi:10.1007/978-1-4612-4378-6>
- Wilson EB (1927). Probable inference, the law of succession, and
  statistical inference. *Journal of the American Statistical
  Association* 22(158):209-212. <doi:10.1080/01621459.1927.10502953>

## Citation

``` bibtex
@Manual{survinger2026,
  title = {survinger: Design-Adjusted Inference for Pathogen Lineage Surveillance},
  author = {Cuiwei Gao},
  year = {2026},
  note = {R package version 0.1.2},
  doi = {10.32614/CRAN.package.survinger},
  url = {https://github.com/CuiweiG/survinger}
}
```

## License

MIT © 2026 Cuiwei Gao
