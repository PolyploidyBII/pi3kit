# Relative log abundance (RLE) plots

Boxplots of log-scale values per sample, with features centered by their
median across samples (RLE; `center = TRUE`) or not (raw distributions).
Well-normalized data have RLE medians close to 0 and similar spreads.

## Usage

``` r
plot_rle(
  se,
  assay = 1,
  fill_by = "ploidy",
  center = TRUE,
  colors = NULL,
  title = NULL
)
```

## Arguments

- se:

  A `SummarizedExperiment` object with log-scale values.

- assay:

  Assay name or index.

- fill_by:

  Name of a colData column used for box colors.

- center:

  Logical indicating whether to center features by their medians.

- colors:

  Optional named vector of colors for `fill_by` levels.

- title:

  Optional plot title.

## Value

A `ggplot` object.

## Examples

``` r
plot_rle(sim_se())
```
