# Check that sequencing rates are in (0, 1\]

A sequencing rate is the share of the cases of a stratum that are
sequenced, so it must be greater than 0 and at most 1. A rate above 1 by
no more than `1e-8`, as floating-point arithmetic can give, is set to 1.
Any other rate stops the call with an error that names the strata; when
a rate is 0, or `NaN` as from 0 / 0, the error also says what to do with
a stratum without sequences.

## Usage

``` r
.validate_seq_rates(rates, strata)
```

## Arguments

- rates:

  Numeric vector of sequencing rates.

- strata:

  Labels of the strata of `rates`, from
  [`.make_strata_key()`](https://cuiweig.github.io/survinger/reference/dot-make_strata_key.md).

## Value

`rates`, with the rates just above 1 set to 1.
