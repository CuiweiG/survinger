# Map stratum-level weights to individual observations

A data column named `stratum_id`, `seq_rate` or `weight` is replaced by
the value of the design: joined as it is, a data column `seq_rate` would
be renamed and leave the sequencing rate without a column.

## Usage

``` r
.map_weights_to_obs(design)
```

## Arguments

- design:

  A surv_design object.

## Value

Tibble with all data columns plus stratum_id, seq_rate, weight.
