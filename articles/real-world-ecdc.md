# Case Study: European COVID-19 Variant Counts from ECDC

## Motivation

The examples in other vignettes use simulated data. This one starts from
the weekly variant counts published by the European Centre for Disease
Prevention and Control (ECDC). The individual records are
**reconstructed from those aggregate counts**: collection dates within
each week and reporting delays are simulated, and the sequencing rates
are approximate. The case study therefore shows how much design
weighting changes the estimates. It cannot show how close either
estimate is to the true prevalence, which is not known.

## Data source

We use the ECDC’s open COVID-19 variant surveillance dataset, which
reports weekly variant detections by EU/EEA country. The data is
publicly available at
<https://opendata.ecdc.europa.eu/covid19/virusvariant/>. The example
uses the rows that ECDC takes from GISAID. ECDC’s file also has rows
from TESSy, which largely report the same sequences, so they are left
out. Each weekly count of a variant in a country becomes that many
records, without a cap, which gives 115,799 records for 2023.

The approximate sequencing rates of the five countries differ widely:

| Country | Approx. sequencing rate | Category  |
|---------|-------------------------|-----------|
| Denmark | ~12%                    | Very high |
| Germany | ~4%                     | High      |
| France  | ~2.5%                   | Medium    |
| Poland  | ~0.8%                   | Low       |
| Romania | ~0.3%                   | Very low  |

Because of this 40-fold range, a count of sequences gives Denmark far
more weight than its share of the cases: Denmark has 17% of the
reconstructed records but 4% of the cases implied by the approximate
rates, and Romania 2% of the records but 15% of the cases.

## Setting up the design

The object `ecdc_surveillance` is not shipped with the package. It is
built by `data-raw/process_ecdc.R` in the GitHub repository
(<https://github.com/CuiweiG/survinger>), which saves it to
`data-raw/ecdc_surveillance.rds`; the code below needs it.

``` r

library(survinger)

# ecdc_surveillance is pre-processed from ECDC open data
# See data-raw/process_ecdc.R for the reproducible processing script
design <- surv_design(
  data = ecdc_surveillance$sequences,
  strata = ~ region,
  sequencing_rate = ecdc_surveillance$population[c("region", "seq_rate")],
  population = ecdc_surveillance$population
)
```

## Sequencing inequality

Denmark sequences a share of its cases about 40 times larger than
Romania does; across the five approximate rates the **Gini coefficient
is 0.54**.

## Weighted and naive estimates

``` r

weighted <- surv_lineage_prevalence(design, "XBB.1.5-like")
naive <- surv_naive_prevalence(design, "XBB.1.5-like")
difference <- naive$estimates$prevalence - weighted$estimates$prevalence
```

In this example the naive estimate differs from the design-weighted
estimate by **2.4 percentage points** on average for the XBB.1.5-like
lineages over 46 weeks, and by up to 7.9 points in a single week. It is
the lower of the two in 30 of the 46 weeks: Denmark and Germany have
larger shares of the records than of the cases, and less XBB.1.5-like
than the weighted estimate in most weeks. A difference of that size can
move an estimate across a prevalence threshold used for decisions.

## Allocation of 1,000 sequences

For these data,
`surv_optimize_allocation(design, "min_mse", total_capacity = 1000)`
gives 415 sequences to France, 276 to Germany, 151 to Romania, 123 to
Poland and 35 to Denmark. This is the integer allocation, with at least
2 sequences per country, that has the smallest variance of the
stratified estimate of the share of XBB.1.5-like, the most frequent
lineage other than “Other”. The shares of the countries are taken from
`n_positive`, and the share of XBB.1.5-like in each country from all its
records.

## Delay correction and nowcasting

``` r

delay <- surv_estimate_delay(design)
nowcast <- surv_nowcast_lineage(design, delay, "XBB.1.5-like")
adjusted <- surv_adjusted_prevalence(design, delay, "XBB.1.5-like")
```

The reporting delays of the reconstructed records were drawn from a
negative binomial distribution with mean 12 days and size 3
(`data-raw/process_ecdc.R`);
[`surv_estimate_delay()`](https://cuiweig.github.io/survinger/reference/surv_estimate_delay.md)
fits a negative binomial with mean 12.0 days and size 2.99. The records
are not cut off at a reporting date: every simulated report is in the
data. The reference date of the fit is the last report date, 2024-01-05,
which is 49 days after the median collection date of the last week
(2023-W46), so the reporting probability is above 0.999 in every week.
The nowcast therefore adds less than 0.1% to the observed number of
XBB.1.5-like sequences in any week.

## Combined correction

For the same reason, the estimates of
[`surv_adjusted_prevalence()`](https://cuiweig.github.io/survinger/reference/surv_adjusted_prevalence.md)
differ from the Hajek estimates by less than 0.001 percentage points in
every week. The delay correction changes the estimates only when the
most recent records are still incomplete, which is not the case here.

## Key takeaways

1.  **Sequencing rates differ widely** (about 40-fold in the approximate
    rates used here, Gini = 0.54).
2.  **Naive counts lean toward the countries that sequence most** (2.4
    pp average difference from the weighted estimate).
3.  **Design weighting removes that dependence** using
    inverse-probability weights.
4.  **Delay correction changes nothing here**: every simulated report is
    in the data, so the reporting probability of every week is above
    0.999.
5.  **One design object serves every step**: the same `design` is passed
    to the prevalence, allocation, delay and nowcasting functions above.

## Reproducibility

The full processing script is `data-raw/process_ecdc.R` in the GitHub
repository (<https://github.com/CuiweiG/survinger>); it is not part of
the package. Raw data from ECDC can be re-downloaded at any time.
