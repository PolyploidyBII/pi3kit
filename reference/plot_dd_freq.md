# Barplot of features with differential detection

Barplot of features with differential detection

## Usage

``` r
plot_dd_freq(dd_stats)
```

## Arguments

- dd_stats:

  Output of
  [`test_detection()`](https://polyploidybii.github.io/pi3kit/reference/test_detection.md),
  optionally with a `dataset` column.

## Value

A `ggplot` object.

## Examples

``` r
se <- sim_se(prop_na = 0.2)
dd <- test_detection(se, pairwise_contrasts(levels(se$group), ref = "D1"),
    min_n = 2)
plot_dd_freq(dd)
```
