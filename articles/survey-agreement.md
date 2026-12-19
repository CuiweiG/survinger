# Agreement with the survey package

The weighted estimators of survinger are standard design-based
estimators for a stratified sample. The reference implementation of
these estimators in R is the survey package. This vignette converts a
`surv_design` to a
[`survey::svydesign()`](https://rdrr.io/pkg/survey/man/svydesign.html)
object with
[`as_svydesign()`](https://cuiweig.github.io/survinger/reference/as_svydesign.md)
and compares the numbers of the two packages on simulated data. It needs
the survey package; without it the code below is shown but not run.

The comparison shows that the two packages compute the same thing. It
does not show that either is right for a given surveillance system: the
data are simulated under the assumptions of the estimators (known
sequencing rates that are constant over time, simple random sampling
within a region and week, independent sequences).

## Data

Three regions sequence 30%, 10% and 2% of their cases. `stratum_effects`
makes the lineage BA.5 persistently more common in the region with the
lowest rate, so that the unweighted proportion is biased.

``` r

library(survinger)

effects <- matrix(0, nrow = 3, ncol = 4)
effects[3, 1] <- 1
sim <- surv_simulate(
  n_regions = 3, n_weeks = 6, total_positive_per_week = 4000,
  sequencing_rates = c(0.3, 0.1, 0.02), stratum_effects = effects,
  seed = 20
)
design <- surv_design(
  sim$sequences, ~ region,
  sim$population[c("region", "seq_rate")], sim$population
)
table(sim$sequences$region, sim$sequences$epiweek)
#>           
#>            2024-W01 2024-W02 2024-W03 2024-W04 2024-W05 2024-W06
#>   Region_A      383      437      426      465      425      412
#>   Region_B       32       36       28       32       40       38
#>   Region_C       52       44       51       41       44       58
```

## The survey design

[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
treats each week as a stratified sample of its own.
[`as_svydesign()`](https://cuiweig.github.io/survinger/reference/as_svydesign.md)
therefore makes one stratum per region and week, and keeps the week in
the column `surv_period`.

``` r

des <- as_svydesign(design, lineage = "BA.5")
des
#> Stratified Independent Sampling design (with replacement)
#> survey::svydesign(ids = ~1, strata = ~surv_stratum, weights = ~surv_weight, 
#>     data = out)
head(des$variables[c("region", "epiweek", "surv_stratum", "surv_weight",
                     "surv_target")], 3)
#>     region  epiweek        surv_stratum surv_weight surv_target
#> 1 Region_A 2024-W01 Region_A | 2024-W01    3.344192           0
#> 2 Region_A 2024-W01 Region_A | 2024-W01    3.344192           0
#> 3 Region_A 2024-W01 Region_A | 2024-W01    3.344192           0
```

survey stops when a stratum has a single sampling unit. survinger gives
such a cell no variance, which is the `"certainty"` option of survey:

``` r

old <- options(survey.lonely.psu = "certainty")
```

## Hajek estimate and standard error

``` r

ours <- surv_lineage_prevalence(design, "BA.5")$estimates
ref <- survey::svyby(~surv_target, ~surv_period, des, survey::svymean)
data.frame(
  week = ours$time,
  survinger = ours$prevalence, survey = ref$surv_target,
  se_survinger = ours$se, se_survey = ref$se
)
#>       week survinger    survey se_survinger  se_survey
#> 1 2024-W01 0.7271229 0.7271229   0.03213504 0.03213504
#> 2 2024-W02 0.6363294 0.6363294   0.03755994 0.03755994
#> 3 2024-W03 0.6814692 0.6814692   0.03535489 0.03535489
#> 4 2024-W04 0.6106134 0.6106134   0.03945096 0.03945096
#> 5 2024-W05 0.6714549 0.6714549   0.03325289 0.03325289
#> 6 2024-W06 0.6191067 0.6191067   0.03835235 0.03835235
max(abs(ours$prevalence - ref$surv_target))
#> [1] 1.110223e-16
max(abs(ours$se - ref$se))
#> [1] 2.775558e-17
```

## Horvitz-Thompson: the finite population correction

`method = "horvitz_thompson"` has the same point estimate and applies
the finite population correction `1 - sequencing rate` in each stratum.
`as_svydesign(fpc = TRUE)` passes the matching population sizes to
survey: the number of sequences of a region and week divided by the
sequencing rate (column `surv_fpc`), so that the sampling fraction is
the rate.

``` r

ours_ht <- surv_lineage_prevalence(design, "BA.5",
                                   method = "horvitz_thompson")$estimates
des_fpc <- as_svydesign(design, lineage = "BA.5", fpc = TRUE)
ref_ht <- survey::svyby(~surv_target, ~surv_period, des_fpc,
                        survey::svymean)
max(abs(ours_ht$se - ref_ht$se))
#> [1] 2.081668e-17
range(ours_ht$se / ours$se)
#> [1] 0.9766710 0.9822987
```

## Post-stratified estimate

Post-stratification is not part of the design object. In survey it is
`postStratify()`, applied to the week, with the same population sizes.

``` r

ours_ps <- surv_lineage_prevalence(design, "BA.5",
                                   method = "poststratified")$estimates
pop <- data.frame(region = sim$population$region,
                  Freq = sim$population$pop_total)
week <- ours_ps$time[3]
ps <- survey::postStratify(subset(des, surv_period == week), ~region, pop)
ref_ps <- survey::svymean(~surv_target, ps)
c(survinger = ours_ps$prevalence[3], survey = unname(coef(ref_ps)))
#> survinger    survey 
#> 0.6736609 0.6736609
c(survinger = ours_ps$se[3], survey = unname(survey::SE(ref_ps)))
#>  survinger     survey 
#> 0.03453699 0.03453699
```

## Intervals

This is where the packages differ. The intervals stored by
[`surv_lineage_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_lineage_prevalence.md)
are Wilson intervals on the Kish effective sample size; they do not use
the standard error.
[`survey::svyciprop()`](https://rdrr.io/pkg/survey/man/svyciprop.html)
builds its intervals from the design-based variance.
[`surv_design_ci()`](https://cuiweig.github.io/survinger/reference/surv_design_ci.md)
computes two of the `svyciprop()` intervals from the stored estimate and
standard error.

``` r

prev <- surv_lineage_prevalence(design, "BA.5")
logit <- surv_design_ci(prev, method = "logit")
beta <- surv_design_ci(prev, method = "beta")
svy_ci <- function(week, method) {
  ci <- survey::svyciprop(~I(surv_target == 1),
                          subset(des, surv_period == week), method = method)
  as.numeric(attr(ci, "ci"))
}
ref_logit <- t(sapply(logit$time, svy_ci, method = "xlogit"))
ref_beta <- t(sapply(beta$time, svy_ci, method = "beta"))
max(abs(cbind(logit$ci_lower, logit$ci_upper) - ref_logit))
#> [1] 1.110223e-16
max(abs(cbind(beta$ci_lower, beta$ci_upper) - ref_beta))
#> [1] 2.220446e-16
```

The stored Wilson intervals next to the design-based logit intervals:

``` r

data.frame(
  week = prev$estimates$time,
  wilson_lower = prev$estimates$ci_lower,
  wilson_upper = prev$estimates$ci_upper,
  logit_lower = logit$ci_lower, logit_upper = logit$ci_upper,
  kish_n = prev$estimates$effective_n,
  design_n = with(prev$estimates, prevalence * (1 - prevalence) / se^2)
)
#>       week wilson_lower wilson_upper logit_lower logit_upper   kish_n design_n
#> 1 2024-W01    0.6467049    0.7950375   0.6596671   0.7855550 135.7166 192.1397
#> 2 2024-W02    0.5556116    0.7100373   0.5598622   0.7064766 145.5766 164.0364
#> 3 2024-W03    0.6009205    0.7524574   0.6083861   0.7465944 141.9895 173.6596
#> 4 2024-W04    0.5303536    0.6852961   0.5309474   0.6847817 148.5377 152.7679
#> 5 2024-W05    0.5915250    0.7425514   0.6031546   0.7331999 145.2837 199.5046
#> 6 2024-W06    0.5392029    0.6930427   0.5414614   0.6911049 149.4937 160.3190
```

`kish_n` depends on the weights only. `design_n`, the sample size
implied by the design-based variance, also depends on the prevalence
within each stratum. Here the strata differ in prevalence and BA.5 is
further from one half in the stratum with the largest weights (about 0.7
to 0.8, against 0.5 to 0.6 in the other two), so `design_n` is the
larger of the two in every week and the Wilson intervals are wider than
the logit intervals. The opposite happens when the prevalence is near
one half in the strata with the largest weights and far from it overall;
the Wilson interval is then too narrow. Neither interval accounts for a
stratum that has a single sequence in a week, or for clustering of
sequences.

## Weeks as domains

A survey statistician would often keep one stratum per region and treat
the weeks as domains. `as_svydesign(time = NULL)` gives this design. The
point estimates are the same; the standard errors are not, because the
domain variance treats the number of sequences per week as random.

``` r

des_dom <- as_svydesign(design, time = NULL, lineage = "BA.5")
dom <- survey::svyby(~surv_target, ~epiweek, des_dom, survey::svymean)
max(abs(ours$prevalence - dom$surv_target))
#> [1] 1.110223e-16
data.frame(week = ours$time, se_survinger = ours$se, se_domain = dom$se)
#>       week se_survinger  se_domain
#> 1 2024-W01   0.03213504 0.03328138
#> 2 2024-W02   0.03755994 0.03812089
#> 3 2024-W03   0.03535489 0.03610856
#> 4 2024-W04   0.03945096 0.03924451
#> 5 2024-W05   0.03325289 0.03496535
#> 6 2024-W06   0.03835235 0.03851986
```

## The simulated truth

The target is the proportion of BA.5 among all cases of a week, which
the simulator records. With the persistent effect, the unweighted
proportion is too low in every week.

``` r

truth <- sim$truth[sim$truth$lineage == "BA.5", ]
target <- sapply(split(truth, truth$epiweek), function(d) {
  sum(d$true_prevalence * d$n_positive) / sum(d$n_positive)
})
naive <- surv_naive_prevalence(design, "BA.5")$estimates
data.frame(week = ours$time, truth = as.numeric(target),
           naive = naive$prevalence, hajek = ours$prevalence)
#>       week     truth     naive     hajek
#> 1 2024-W01 0.6895244 0.5717345 0.7271229
#> 2 2024-W02 0.6576445 0.5860735 0.6363294
#> 3 2024-W03 0.6935266 0.5821782 0.6814692
#> 4 2024-W04 0.6923605 0.5539033 0.6106134
#> 5 2024-W05 0.6600780 0.5540275 0.6714549
#> 6 2024-W06 0.6527659 0.5472441 0.6191067
```

Six weeks of one simulated data set are an illustration, not a study of
bias or interval coverage.

## What to use when

With the design in survey, everything survey offers is available:
replicate weights, calibration and raking, regression models, and the
other interval methods of `svyciprop()`. If the sequences are clustered,
for example by laboratory, or the sequencing rates change from week to
week, build the design in survey directly with the cluster identifiers
and week-specific weights;
[`as_svydesign()`](https://cuiweig.github.io/survinger/reference/as_svydesign.md)
does not add them.
