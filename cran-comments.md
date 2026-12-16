## Submission

This is an update of survinger from 0.1.1 to 0.1.1.1.

The stratified Horvitz-Thompson variance divided by n_h - 1 twice, so
the standard error of the Horvitz-Thompson estimate in
`surv_lineage_prevalence()` was too small in 0.1.0 and 0.1.1; point
estimates and Wilson intervals were not affected. The update also fixes
`surv_optimize_allocation()`, which could allocate more than
`total_capacity`, the nonparametric delay fit and the post-stratified
estimator, and adds `as_svydesign()` for use with the survey package.
NEWS.md lists all changes.

## Test environments

* local Windows 11, R 4.5.3, with all suggested packages
* local Windows 11, R 4.6.1, without the suggested package survey, so
  the tests that compare with it were skipped
* win-builder, R-devel (2026-12-17 r91109 ucrt)

## R CMD check results

`R CMD check --as-cran` with the PDF manual gave 0 errors, 0 warnings
and 0 notes on both local installs; win-builder reported Status: OK.

## Reverse dependencies

There are no reverse dependencies on CRAN or Bioconductor.
