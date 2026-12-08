# Heatmap of sample-sample correlations

Pearson correlations between samples are computed on feature-centered
values, and samples are clustered hierarchically (average linkage, with
1 - r as distance).

## Usage

``` r
plot_sample_cor(
  se,
  assay = 1,
  annotation_cols = "ploidy",
  colors = NULL,
  title = NULL,
  fontsize = 6
)
```

## Arguments

- se:

  A `SummarizedExperiment` object without missing values.

- assay:

  Assay name or index.

- annotation_cols:

  colData columns shown as column annotations.

- colors:

  Optional named list of named color vectors for annotations (see
  [`ComplexHeatmap::HeatmapAnnotation()`](https://rdrr.io/pkg/ComplexHeatmap/man/HeatmapAnnotation.html)).

- title:

  Optional plot title.

- fontsize:

  Font size of sample names.

## Value

A `ggplot` object (heatmap converted with ggplotify).

## Examples

``` r
if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
    requireNamespace("ggplotify", quietly = TRUE)) {
    plot_sample_cor(sim_se(prop_na = 0))
}
#> 5 features with missing values were removed. Consider imputing missing values for PCA.
```
