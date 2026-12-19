# Treat a factor level `NA` as a missing lineage

[`addNA()`](https://rdrr.io/r/base/factor.html) makes `NA` a level of a
factor, and [`is.na()`](https://rdrr.io/r/base/NA.html) is then `FALSE`
for the sequences of that level. The level is dropped, so that these
sequences are `NA`, as the functions that leave out missing lineages
expect. The other levels, used or not, are kept in their order.

## Usage

``` r
.drop_na_level(x)
```

## Arguments

- x:

  The lineage column.

## Value

`x`, without a level `NA` if it is a factor.
