## Submission

This is an update of survinger from 0.1.1.1 to 0.1.2. Version 0.1.1.1
was accepted earlier today, and I am sorry to follow it so soon. After
submitting it I found problems that change results or the numbers that
the documentation reports:

* Sequencing rates of 0 or below were set to 0.001 and rates above 1 to
  1, with a warning, so such strata got weights that did not follow from
  the data. A rate must now be greater than 0 and at most 1.
* A factor level NA in the lineage column, as made by `addNA()`, was
  counted in the denominators of the estimates. It is now treated as a
  missing lineage.
* The ECDC example in the README and in a vignette counted most
  sequences twice, from both GISAID and TESSy. It now uses the GISAID
  rows only, and its numbers are recomputed.

The update also deprecates `surv_set_weights()` and the `bootstrap_n`
argument of `surv_adjusted_prevalence()`, which had no effect on the
estimates, and the Description now says "right-truncated" instead of
"right-censored" reporting data and that the standard errors treat the
fitted delay distribution as known. NEWS.md lists all changes.

## Test environments

* local Windows 11, R 4.5.3, with all suggested packages
* local Windows 11, R 4.6.1, without the suggested package survey, so
  the tests that compare with it were skipped
* win-builder, R-devel (2026-12-17 r91109 ucrt)

## R CMD check results

`R CMD check --as-cran` with the PDF manual gave 0 errors, 0 warnings
and 0 notes on both local installs; win-builder reported Status: OK.
Because 0.1.1.1 was accepted today, the incoming checks on CRAN may note
the days since the last update.

## Reverse dependencies

There are no reverse dependencies on CRAN or Bioconductor.
