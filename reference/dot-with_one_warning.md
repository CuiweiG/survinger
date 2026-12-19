# Give one warning for each kind of record left out

Functions that call several estimators would repeat the warnings of
[`.drop_missing_time()`](https://cuiweig.github.io/survinger/reference/dot-drop_missing_time.md),
[`.drop_missing_lineage()`](https://cuiweig.github.io/survinger/reference/dot-drop_missing_lineage.md)
and
[`.check_lineage_found()`](https://cuiweig.github.io/survinger/reference/dot-check_lineage_found.md).
The warnings raised by `expr` are replaced by one of each kind: those
about lineages here, those about time values by
[`.with_one_time_warning()`](https://cuiweig.github.io/survinger/reference/dot-with_one_time_warning.md).
Of the warnings that the target lineage is not in the data, the first is
given where it arises and the others are dropped.

## Usage

``` r
.with_one_warning(expr, combine = max)
```

## Arguments

- expr:

  Expression to evaluate.

- combine:

  Function that reduces the numbers of records of the warnings of one
  kind to one number, as in
  [`.with_one_time_warning()`](https://cuiweig.github.io/survinger/reference/dot-with_one_time_warning.md).

## Value

The value of `expr`.
