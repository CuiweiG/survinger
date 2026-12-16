<h1 align="center">survinger</h1>
<p align="center"><em>Design-adjusted inference for pathogen lineage surveillance<br>under unequal sequencing and reporting delays</em></p>

<p align="center">
<a href="https://CRAN.R-project.org/package=survinger"><img src="https://www.r-pkg.org/badges/version/survinger" alt="CRAN status" /></a>
<a href="https://cran.r-project.org/web/checks/check_results_survinger.html"><img src="https://badges.cranchecks.info/worst/survinger.svg" alt="CRAN checks" /></a>
<a href="https://CRAN.R-project.org/package=survinger"><img src="https://cranlogs.r-pkg.org/badges/grand-total/survinger" alt="CRAN downloads" /></a>
<a href="https://github.com/CuiweiG/survinger/actions/workflows/R-CMD-check.yml"><img src="https://github.com/CuiweiG/survinger/actions/workflows/R-CMD-check.yml/badge.svg" alt="R-CMD-check" /></a>
<a href="https://doi.org/10.32614/CRAN.package.survinger"><img src="https://img.shields.io/badge/DOI-10.32614%2FCRAN.package.survinger-blue.svg" alt="DOI" /></a>
<a href="https://opensource.org/license/mit"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="MIT" /></a>
</p>

---

## The problem

Genomic surveillance systems sequence unevenly. Denmark sequences 12% of cases; Romania sequences 0.3%. If you estimate lineage prevalence by counting sequences, the result is dominated by Denmark — regardless of what is actually circulating across Europe.

**In an example built from ECDC's weekly variant counts for five EU countries, the naive count differs from the design-weighted estimate by up to 14 percentage points** (XBB.1.5-like lineages; 3.8 points on average over 46 weeks). The records are reconstructed from ECDC's aggregate counts, with collection dates within the week and reporting delays simulated, and the sequencing rates are approximate. The example shows how large the correction can be, not an error measured against known prevalence.

<p align="center">
<img src="man/figures/figA_necessity.png" width="90%" />
</p>

The figure shows this ECDC example. Its labels predate the current wording: the data it calls "real data" are reconstructed from ECDC's weekly counts, and the shaded area it calls "estimation error" and "bias" is the difference between the naive and the design-weighted estimates, not an error against known prevalence. survinger weights each sequence by the inverse of its stratum's sequencing rate, using Horvitz-Thompson or Hajek estimators with Wilson score confidence intervals.

## The bias is structured, not random

<p align="center">
<img src="man/figures/fig3_bias_heatmap.png" width="90%" />
</p>

Each country's bias depends on its sequencing rate *and* its local prevalence, and both change over time. Poland (under-sequenced, high prevalence) is systematically underweighted by naive methods. A single correction factor cannot fix this — you need per-stratum, per-period weights.

## The correction works

<p align="center">
<img src="man/figures/fig6_benchmark.png" width="85%" />
</p>

In controlled simulation (50 replicates × 6 inequality levels), the Hajek estimator maintains 0.6–2.5 pp absolute bias while the naive estimator reaches 3.2–8.7 pp. The advantage holds across all levels of sequencing inequality.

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

# Corrected prevalence (one line)
surv_lineage_prevalence(design, "BA.2.86")

# Or even simpler — single pipe-friendly call:
surv_estimate(
  data = sim$sequences, strata = ~ region,
  sequencing_rate = sim$population[c("region", "seq_rate")],
  population = sim$population, lineage = "BA.2.86"
)

# Full pipeline with delay correction
delay <- surv_estimate_delay(design)
surv_adjusted_prevalence(design, delay, "BA.2.86")

# How should I allocate 500 sequences?
surv_optimize_allocation(design, "min_mse", total_capacity = 500)

# Is my system powerful enough?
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
| `surv_set_weights()` | Store custom weights (estimates do not use them in this version) |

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
| `tidy()` / `glance()` | Broom-style tidying for all result objects |
| `surv_bind()` | Combine multiple prevalence estimates |
| `surv_table()` | Publication-ready formatted table |
| `theme_survinger()` | Publication-quality ggplot2 theme |

## How it differs from existing tools

| | phylosamp | survey | epinowcast | **survinger** |
|---|---|---|---|---|
| Question | How many? | General surveys | Bayesian nowcast | **Allocate + correct + nowcast** |
| Genomic-specific | ✓ | ✗ | Partial | **✓** |
| Allocation | ✗ | ✗ | ✗ | **✓ (3 objectives)** |
| Delay correction | ✗ | ✗ | ✓ | **✓** |
| Requires Stan | ✗ | ✗ | ✓ | **✗** |
| CRAN-friendly | ✓ | ✓ | ✗ | **✓** |

## Example data and checks

- **ECDC example** (`vignette("real-world-ecdc")`): 99,093 records reconstructed from ECDC's weekly variant counts for five EU countries, with a 40-fold range in the approximate sequencing rates; collection dates within the week and reporting delays are simulated.
- **COG-UK example**: 65,166 individual sequences from the four UK nations; sequencing rates are approximated from published UKHSA figures and reporting delays are simulated. This example is not part of the package: it is built by `data-raw/process_coguk.R` in the [GitHub repository](https://github.com/CuiweiG/survinger).
- The tests compare the Hajek estimate and standard error with `survey::svymean()` on a stratified design without a finite population correction, and the Horvitz-Thompson standard error with `survey::svytotal()` on one with the correction (`fpc` set to the stratum sizes `N_h`).
- `as_svydesign()` converts a design to a `survey::svydesign()` object with the same weights and one stratum per stratum and period, on which `survey::svymean()` returns the Hajek estimate and standard error of every period (and the Horvitz-Thompson ones with `fpc = TRUE`). Two conditions apply: a period is selected with `survey::svyby()` or `subset()` on `surv_period`, and `options(survey.lonely.psu = "certainty")` is needed when a stratum has a single sequence in a period. `vignette("survey-agreement")` shows the numbers side by side.
- `surv_design_ci()` computes the logit and Korn-Graubard intervals of `survey::svyciprop()` from the design-based standard error, as an alternative to the stored Wilson intervals.
- `surv_simulate()` can give regions persistent differences in lineage mix (`stratum_effects`) and cut the records off at a reporting date (`as_of`); the sampling within a region and week still follows the assumptions of the estimators, and the cut-off does not depend on region or lineage.
- The intervals are Wilson score intervals on the Kish effective sample size. For a simple random sample, Wilson intervals keep close to nominal coverage near 0 and 1 (Brown, Cai and DasGupta 2001); here they do not use the design-based standard error and can be too narrow when the lineage is concentrated in strata with low sequencing rates. In simulation, the delay model recovers its parameters at n = 5,000.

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
  note = {R package version 0.1.1.1},
  doi = {10.32614/CRAN.package.survinger},
  url = {https://github.com/CuiweiG/survinger}
}
```

## License

MIT © 2026 Cuiwei Gao
