# A minimal ggplot2 theme with a panel border

Based on
[`ggplot2::theme_minimal()`](https://ggplot2.tidyverse.org/reference/ggtheme.html),
with light major grid lines, no minor grid lines, a dark panel border
and the legend at the bottom.

## Usage

``` r
theme_survinger(base_size = 11, base_family = "")
```

## Arguments

- base_size:

  Base font size. Default 11.

- base_family:

  Font family. Default `""`.

## Value

A ggplot2 theme object.

## See also

[`surv_compare_estimates()`](https://cuiweig.github.io/survinger/reference/surv_compare_estimates.md)

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg)) + geom_point() + theme_survinger()

```
