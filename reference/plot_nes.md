# Heatmap of NES for significant terms across contrasts

Shows the `top_n` terms significant in the largest number of contrasts
(ties broken by the smallest P-value), ordered by mean NES. Cells are
colored by NES, and adjusted P-values are indicated with symbols (\* \<
0.05, \*\* \< 0.01, \*\*\* \< 0.001). Gray cells indicate terms that
were not tested in a contrast.

## Usage

``` r
plot_nes(gsea, alpha = 0.05, top_n = 30, title = NULL, width = 70)
```

## Arguments

- gsea:

  GSEA results (see
  [`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md)),
  optionally with a `dataset` column (facets).

- alpha:

  Cut-off for adjusted P-values used to select terms.

- top_n:

  Maximum number of terms.

- title:

  Plot title.

- width:

  Maximum width of term labels.

## Value

A `ggplot` object, or `NULL` if no term is significant.

## Examples

``` r
gsea <- data.frame(term = c("t1", "t1", "t2", "t2"),
    name = c("Term 1", "Term 1", "Term 2", "Term 2"),
    contrast = c("A", "B", "A", "B"), NES = c(2, 1.5, -1.8, -0.5),
    pval = c(0.0001, 0.01, 0.001, 0.5), padj = c(0.001, 0.04, 0.01, 0.6))
plot_nes(gsea)
```
