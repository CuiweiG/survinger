# Plot methods for survinger objects

Visualize surveillance design, allocation, prevalence estimates, delay
distributions, nowcasts, and adjusted estimates.

## Usage

``` r
# S3 method for class 'surv_design'
plot(x, ...)

# S3 method for class 'surv_allocation'
plot(x, ...)

# S3 method for class 'surv_prevalence'
plot(x, ...)

# S3 method for class 'surv_delay_fit'
plot(x, ...)

# S3 method for class 'surv_nowcast'
plot(x, ...)

# S3 method for class 'surv_adjusted'
plot(x, ...)
```

## Arguments

- x:

  A survinger object.

- ...:

  Additional arguments (currently unused).

## Value

A ggplot2 object.

## Details

For a `surv_delay_fit`, the plot shows the fitted probability of each
delay from 0 to the `max_delay` of the fit, in one panel per stratum if
the fit is stratified.
