# Warn that the target lineage is not in the design data

The warning lists up to ten lineages of the data and suggests the
closest one. It is not given when no sequence has a lineage, as there is
none to suggest; the estimators then warn about the missing lineages.

## Usage

``` r
.check_lineage_found(design, lineage)
```

## Arguments

- design:

  A `surv_design` object.

- lineage:

  Name of the target lineage.

## Value

`NULL`, invisibly. Called for the warning, of class
`survinger_lineage_not_found`.
