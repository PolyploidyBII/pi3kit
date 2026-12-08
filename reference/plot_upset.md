# UpSet plot of differentially abundant features across contrasts

UpSet plot of differentially abundant features across contrasts

## Usage

``` r
plot_upset(
  da_stats,
  title = NULL,
  criterion = "regulation",
  directional = TRUE,
  max_combs = 40,
  fontsize = 10
)
```

## Arguments

- da_stats:

  Tidy DA statistics (see
  [`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)
  and
  [`fit_deseq2()`](https://polyploidybii.github.io/pi3kit/reference/fit_deseq2.md)),
  optionally with a `dataset` column (facet rows).

- title:

  Plot title.

- criterion:

  Column used to define DA features: `"regulation"` (adjusted P-value
  only) or `"regulation_fc"` (adjusted P-value + fold change).

- directional:

  Logical. If `TRUE`, sets are contrasts x directions.

- max_combs:

  Maximum number of intersections.

- fontsize:

  Base font size.

## Value

A `ggplot` object, or `NULL` if fewer than two non-empty sets.

## Examples

``` r
if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
    requireNamespace("ggplotify", quietly = TRUE)) {
    se <- sim_se()
    res <- fit_limma(se, pairwise_contrasts(levels(se$group), ref = "D1"))
    plot_upset(res)
}
#> Warning: Partial NA coefficients for 13 probe(s)
```
