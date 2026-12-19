# Leave out records without a time value

A record whose time value is missing cannot be assigned to a period.

## Usage

``` r
.drop_missing_time(dat, time_col, warn = TRUE)
```

## Arguments

- dat:

  Data frame.

- time_col:

  Name of the time column in dat.

- warn:

  Logical. Warn with the number of records left out.

## Value

dat without the rows whose time value is missing.
