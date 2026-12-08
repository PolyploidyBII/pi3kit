# Check heterogeneity of variances across ploidy levels and groups

Estimates REML sample weights with one variance parameter per ploidy
level and per group, and computes feature-wise log2 ratios of pooled
within-group variances between two ploidy levels. Weights far from 1 and
variance ratios far from 0 suggest that group-level weights should be
used (see
[`compare_weights()`](https://polyploidybii.github.io/pi3kit/reference/compare_weights.md)
for a formal comparison).

## Usage

``` r
check_weights(
  se,
  assay = 1,
  group_col = "group",
  ploidy_col = "ploidy",
  test = NULL,
  ref = NULL
)
```

## Arguments

- se:

  A `SummarizedExperiment` object with log-scale abundances.

- assay:

  Assay name or index.

- group_col, ploidy_col:

  Names of the colData columns with groups and ploidy levels.

- test, ref:

  Ploidy levels for variance ratios (`test` / `ref`). Default: last and
  first levels.

## Value

A list with elements `weights_ploidy` and `weights_group` (mean sample
weights per ploidy level and group), and `log2_var_ratio` (feature-wise
log2 variance ratios).

## Examples

``` r
se <- sim_se()
chk <- check_weights(se)
chk$weights_group
#>        D1        D2        T1        T2 
#> 1.4209731 1.3527215 0.3770464 1.3797836 
median(chk$log2_var_ratio, na.rm = TRUE)
#> [1] 1.228979
```
