# Heatmap of log2 fold changes across contrasts

Shows the `max_features` DA features with the smallest adjusted P-values
(in any contrast).

## Usage

``` r
plot_lfc_heatmap(da_stats, title = NULL, max_features = 100, show_names = NULL)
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

- max_features:

  Maximum number of features.

- show_names:

  Logical indicating whether to show feature names. Default: only if
  there are \<= 50 features.

## Value

A `ggplot` object, or `NULL` if fewer than two DA features.

## Examples

``` r
if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
    requireNamespace("ggplotify", quietly = TRUE)) {
    se <- sim_se()
    res <- fit_limma(se, pairwise_contrasts(levels(se$group), ref = "D1"))
    plot_lfc_heatmap(res)
}
#> Warning: Partial NA coefficients for 13 probe(s)
```
