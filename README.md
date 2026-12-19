# survinger <img src="man/figures/logo.png" align="right" height="139" alt="" />

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/survinger)](https://CRAN.R-project.org/package=survinger)
[![CRAN checks](https://badges.cranchecks.info/worst/survinger.svg)](https://cran.r-project.org/web/checks/check_results_survinger.html)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/survinger)](https://CRAN.R-project.org/package=survinger)
[![R-CMD-check](https://github.com/CuiweiG/survinger/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/CuiweiG/survinger/actions/workflows/R-CMD-check.yml)
[![DOI](https://img.shields.io/badge/DOI-10.32614%2FCRAN.package.survinger-blue.svg)](https://doi.org/10.32614/CRAN.package.survinger)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/license/mit)
<!-- badges: end -->

*Design-adjusted inference for pathogen lineage surveillance under unequal sequencing and reporting delays*

## The problem

Genomic surveillance systems sequence unevenly. In the approximate rates of the ECDC example below, Denmark sequences 12% of its cases and Romania 0.3%. If you estimate lineage prevalence by counting sequences, Denmark, with 4% of the cases, gets 17% of the weight, whatever is circulating in the other countries.

**In an example built from ECDC's weekly variant counts for five EU countries, the naive count differs from the design-weighted estimate by up to 7.9 percentage points** (XBB.1.5-like lineages; 2.4 points on average over 46 weeks). The example uses the rows that ECDC takes from GISAID; ECDC's file also has rows from TESSy, which largely report the same sequences, so they are left out, and the counts are not capped. The records are reconstructed from these weekly counts, with collection dates within the week and reporting delays simulated, and the sequencing rates are approximate. The example shows how large the correction can be, not an error measured against known prevalence.

survinger weights each sequence by the inverse of its stratum's sequencing rate, using Horvitz-Thompson or Hajek estimators with Wilson score confidence intervals.

## A simulation with known prevalence

<p align="center">
<img src="man/figures/fig6_benchmark.png" width="85%" alt="Mean absolute error of the naive and the design-weighted estimate against the inequality of the sequencing rates, in simulated data" />
</p>

In a simulation from `data-raw/make_readme_figures.R` (5 regions over 12 weeks; the prevalence of the lineage falls from 30% in the region that sequences most to 5% in the one that sequences least; 50 replicates at each of 6 levels of inequality), the pooled Hajek estimate is on average 0.4–1.2 percentage points from the true prevalence and the naive estimate 2.0–6.0 points. Both errors grow with the inequality of the sequencing rates (mean Gini coefficient 0.13 to 0.40). This is a single scenario, and it checks only the point estimates: the estimators, their standard errors and their intervals have not yet been validated against known truth in a systematic simulation study.

## Where the difference comes from

<p align="center">
<img src="man/figures/fig3_bias_heatmap.png" width="100%" alt="Proportion of XBB.1.5-like lineages in each country minus the design-weighted estimate, by week, in the ECDC example" />
</p>

For each country and week of the ECDC example, the figure shows the proportion of XBB.1.5-like among the country's sequences minus the design-weighted estimate for the five countries; the differences range from −31 to +46 percentage points. The naive count weights each country by its share of the sequences instead of its share of the cases. Denmark has 17% of the sequences but 4% of the cases, and its proportion is below the weighted estimate in 36 of its 46 weeks, so the naive count gives too much weight to a country where XBB.1.5-like is less common than average. The sign and size of the differences change from week to week, so no single correction factor fixes the naive count. survinger gives each stratum one sequencing rate, used for every period.

## When weighting changes little

<p align="center">
<img src="man/figures/figA_necessity.png" width="90%" alt="Naive and design-weighted prevalence of XBB.1.5 by week in the COG-UK example" />
</p>

The figure shows a second example, built by `data-raw/process_coguk.R` from 65,166 COG-UK sequences from the four UK nations in the first half of 2023, with approximate sequencing rates. The rates differ about 5-fold, but England, Scotland and Wales, with 96% of the cases, sequence 12–15% of them. The naive and design-weighted estimates of XBB.1.5 differ by at most 1.9 percentage points, and in none of the 27 weeks is only one of them at or above the 20% line. Weighting changes an estimate only when the shares of the strata in the sequences differ from their shares of the cases and their lineage mix differs as well.

---

## Installation

```r
# Stable release from CRAN
install.packages("survinger")

# Development version from GitHub
# install.packages("remotes")
# remotes::install_github("CuiweiG/survinger")
```

Releases are published on CRAN: the CRAN badge above shows the current one, and `NEWS.md` gives the CRAN release date of each released version. The `main` branch on GitHub is the development version and can be ahead of CRAN. The GitHub releases page may lag behind CRAN, so it does not show which release is current.

## Quick example

```r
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
|----------|---------|
| `surv_design()` | Create design with inverse-probability weights |
| `surv_simulate()` | Generate synthetic surveillance data |
| `surv_filter()` | Subset a design by filter criteria |
| `surv_update_rates()` | Update sequencing rates |
| `surv_set_weights()` | Deprecated, to be removed in 0.2.0: stores weights that no estimate uses (use `surv_update_rates()`) |

### Prevalence estimation

| Function | Purpose |
|----------|---------|
| `surv_lineage_prevalence()` | Hajek / HT / post-stratified prevalence |
| `surv_naive_prevalence()` | Unweighted baseline prevalence |
| `surv_prevalence_by()` | Prevalence by subgroup (region, source, etc.) |
| `surv_estimate()` | Pipe-friendly one-call analysis |

### Delay correction & nowcasting

| Function | Purpose |
|----------|---------|
| `surv_estimate_delay()` | Right-truncation-corrected delay fitting |
| `surv_reporting_probability()` | Cumulative reporting probability |
| `surv_nowcast_lineage()` | Delay-adjusted nowcast |
| `surv_adjusted_prevalence()` | Combined design + delay correction |

### Resource allocation

| Function | Purpose |
|----------|---------|
| `surv_optimize_allocation()` | Integer allocation for 3 objectives, optionally within a budget |
| `surv_compare_allocations()` | Benchmark all allocation strategies |
| `surv_required_sequences()` | Sample size for target detection power |

### Diagnostics & reporting

| Function | Purpose |
|----------|---------|
| `surv_detection_probability()` | Variant detection power |
| `surv_power_curve()` | Detection probability across prevalence range |
| `surv_compare_estimates()` | Weighted vs naive side-by-side plot |
| `surv_design_effect()` | Design effect over time |
| `surv_sensitivity()` | Sensitivity analysis across all methods |
| `surv_report()` | Surveillance system diagnostic |
| `surv_quality()` | One-row quality metrics |

### Tidyverse integration

| Function | Purpose |
|----------|---------|
| `tidy()` / `glance()` | Broom-style tidying of prevalence, nowcast, allocation and delay results (`glance()`: prevalence and delay results) |
| `surv_bind()` | Combine multiple prevalence estimates |
| `surv_table()` | Estimates, an allocation or delay parameters as a table, for example for `knitr::kable()` |
| `theme_survinger()` | A minimal ggplot2 theme with a panel border |

## How it differs from existing tools

Other packages do each part of this better. The table lists the closest ones.

| Tool | Better than survinger at | Does not do |
|---|---|---|
| survey (with srvyr as a dplyr front end) | Design-based estimation in general: clustered and multistage designs, finite population corrections, linearization or replicate-weight variances, calibration to known totals (`postStratify()`, `rake()`, `calibrate()`), and seven interval methods in `svyciprop()` built on the design-based variance | No surveillance workflow: building weights from sequencing rates, looping over weeks and handling thin weeks are left to the user; no delay correction, allocation, detection calculations or simulator |
| stratallo, optimall, PracTools | Optimum allocation: Neyman-Tschuprow allocation with lower and upper bounds, minimum cost under a variance constraint and multi-domain allocation (stratallo); exact integer Neyman or Wright allocation and multiwave designs (optimall); proportional, Neyman, cost-constrained and variance-constrained allocation for stratified simple random sampling (`strAlloc()` in PracTools) | Generic survey tools: the user supplies stratum sizes and standard deviations; nothing lineage- or detection-specific and no link to sequence records |
| baselinenowcast, `surveillance::nowcast()`, NobBS, epinowcast | Nowcasts with uncertainty, from Bayesian right-truncation models (`surveillance::nowcast()` with `"bayes.trunc"`, NobBS, epinowcast) or from past nowcast errors (baselinenowcast, which needs neither Stan nor JAGS); change points or time-varying delays. NobBS needs JAGS, and epinowcast is distributed through r-universe | Counts only: none weights by sequencing rate or returns lineage proportions |
| phylosamp | Sample size and detection probability with detection biases between variants, for cross-sectional and periodic sampling | No prevalence estimation from sequence records with design weights, no allocation across strata, no delay correction |

survinger combines these steps for one-stage stratified designs with one known sequencing rate per stratum: the design-weighted weekly prevalence of a lineage next to the naive proportion, a nowcast that divides counts by a point estimate of the reporting probability, the allocation of a fixed number of sequences, and detection probabilities.

## Example data and checks

- **ECDC example** (`vignette("real-world-ecdc")`): 115,799 records reconstructed from the weekly variant counts that ECDC takes from GISAID for five EU countries in 2023, one record per sequence; ECDC's rows from TESSy, which largely report the same sequences, are left out, and the counts are not capped. The approximate sequencing rates have a 40-fold range; collection dates within the week and reporting delays are simulated.
- **COG-UK example**: 65,166 individual sequences from the four UK nations; sequencing rates are approximated from published UKHSA figures and reporting delays are simulated. This example is not part of the package: it is built by `data-raw/process_coguk.R` in the [GitHub repository](https://github.com/CuiweiG/survinger).
- The tests compare the Hajek estimate and standard error with `survey::svymean()` on a stratified design without a finite population correction, and the Horvitz-Thompson standard error with `survey::svytotal()` on one with the correction (`fpc` set to the stratum sizes `N_h`).
- `as_svydesign()` converts a design to a `survey::svydesign()` object with the same weights and one stratum per stratum and period, on which `survey::svymean()` returns the Hajek estimate and standard error of every period (and the Horvitz-Thompson ones with `fpc = TRUE`). Two conditions apply: a period is selected with `survey::svyby()` or `subset()` on `surv_period`, and `options(survey.lonely.psu = "certainty")` is needed when a stratum has a single sequence in a period. `vignette("survey-agreement")` shows the numbers side by side.
- `surv_design_ci()` computes the logit and Korn-Graubard intervals of `survey::svyciprop()` from the design-based standard error, as an alternative to the stored Wilson intervals.
- `surv_simulate()` can give regions persistent differences in lineage mix (`stratum_effects`) and cut the records off at a reporting date (`as_of`); the sampling within a region and week still follows the assumptions of the estimators, and the cut-off does not depend on region or lineage.
- The intervals are Wilson score intervals on the Kish effective sample size. For a simple random sample, the coverage of Wilson intervals stays close to nominal on average, with dips for proportions very near 0 or 1 (Brown, Cai and DasGupta 2001); here they do not use the design-based standard error and can be too narrow when the lineage is concentrated in strata with low sequencing rates.
- The tests fit the negative binomial delay model to one simulated data set of 5,000 delays, none of them truncated, and to one of 8,000 records of which 5,142 are reported by the reference date; in both, the estimates are close to the true mean and size.

## Vignettes

- `vignette("survinger")` — Quick start
- `vignette("allocation-optimization")` — Resource allocation
- `vignette("delay-correction")` — Delay estimation and nowcasting
- `vignette("real-world-ecdc")` — ECDC case study
- `vignette("survey-agreement")` — Agreement with the survey package

## Citation

```bibtex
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
