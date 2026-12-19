# Give one warning for the records without a time value

Functions that call several estimators would repeat the warning of
[`.drop_missing_time()`](https://cuiweig.github.io/survinger/reference/dot-drop_missing_time.md).
The warnings raised by `expr` are replaced by one.

## Usage

``` r
.with_one_time_warning(expr, combine = max)
```

## Arguments

- expr:

  Expression to evaluate.

- combine:

  Function that reduces the numbers of records of the warnings to one
  number: `max` when the calls use the same records, `sum` when they use
  separate ones.

## Value

The value of `expr`.
