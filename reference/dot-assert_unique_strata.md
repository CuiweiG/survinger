# Stop if a stratum has more than one entry

Stop if a stratum has more than one entry

## Usage

``` r
.assert_unique_strata(keys, arg_name, what = "row")
```

## Arguments

- keys:

  Labels of the strata of the rows of a table, or the names of a vector
  of rates, from
  [`.make_strata_key()`](https://cuiweig.github.io/survinger/reference/dot-make_strata_key.md).

- arg_name:

  Name of the argument for the error message.

- what:

  What an entry is, for the error message.

## Value

Invisible TRUE if every label occurs once.
