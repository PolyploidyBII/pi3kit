# Volcano plots

Volcano plots

## Usage

``` r
plot_volcano(
  da_stats,
  lfc = log2(1.5),
  title = "Feature-wise differential abundance"
)
```

## Arguments

- da_stats:

  Tidy DA statistics (see
  [`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)
  and
  [`fit_deseq2()`](https://polyploidybii.github.io/pi3kit/reference/fit_deseq2.md)),
  optionally with a `dataset` column (facet rows).

- lfc:

  Fold change cut-off shown as dashed lines.

- title:

  Plot title.

## Value

A `ggplot` object faceted by data set and contrast.

## Examples

``` r
se <- sim_se()
res <- fit_limma(se, c(All = "(T1 + T2) / 2 - (D1 + D2) / 2"))
#> Warning: Partial NA coefficients for 13 probe(s)
plot_volcano(res)
```
