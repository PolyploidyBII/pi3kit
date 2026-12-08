# PCA plots for pairs of principal components

PCA plots for pairs of principal components

## Usage

``` r
plot_pca(
  se,
  assay = 1,
  color_by = "ploidy",
  shape_by = NULL,
  pcs = list(c(1, 2), c(1, 3), c(2, 3)),
  ntop = NULL,
  scale = FALSE,
  colors = NULL,
  title = NULL
)
```

## Arguments

- se:

  A `SummarizedExperiment` object with log-scale (or
  variance-stabilized) values, e.g., the output of
  [`DESeq2::vst()`](https://rdrr.io/pkg/DESeq2/man/vst.html). Features
  with missing values are removed.

- assay:

  Assay name or index.

- color_by, shape_by:

  Names of colData columns used for point colors and shapes (`shape_by`
  is optional).

- pcs:

  List of pairs of PCs to plot.

- ntop:

  Optional number (if \> 1) or proportion (if \<= 1) of features with
  the highest variances to use (e.g., 0.1 for the top 10% most variable
  genes in RNA-seq data). Default: all features.

- scale:

  Logical indicating whether to scale features.

- colors:

  Optional named vector of colors for `color_by` levels.

- title:

  Optional plot title.

## Value

A `patchwork` object with one panel per pair of PCs.

## Examples

``` r
se <- sim_se(prop_na = 0)
plot_pca(se, color_by = "ploidy", shape_by = "group")
#> 5 features with missing values were removed. Consider imputing missing values for PCA.
```
