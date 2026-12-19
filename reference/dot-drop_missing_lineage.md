# Leave out sequences without a lineage

A sequence whose lineage is missing cannot be counted for or against a
lineage.

## Usage

``` r
.drop_missing_lineage(dat, lin_col, warn = TRUE)
```

## Arguments

- dat:

  Data frame.

- lin_col:

  Name of the lineage column in dat.

- warn:

  Logical. Warn with the number of sequences left out.

## Value

dat without the rows whose lineage is missing.
