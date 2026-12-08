# Barplot of the number of up- and down-regulated features

Each direction has two bars: all features with adjusted P-values below
the cut-off ('P only'), and those that also pass the fold change cut-off
('P + FC', a subset of 'P only').

## Usage

``` r
plot_da_freq(da_stats, title = "Frequency of DA features across contrasts")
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

## Value

A `ggplot` object.

## Examples

``` r
se <- sim_se()
res <- fit_limma(se, pairwise_contrasts(levels(se$group), ref = "D1"))
#> Warning: Partial NA coefficients for 13 probe(s)
plot_da_freq(res)
```
