# Pairwise contrasts between groups

Pairwise contrasts between groups

## Usage

``` r
pairwise_contrasts(levels, ref = NULL, labels = NULL, sep = " vs ")
```

## Arguments

- levels:

  Character vector of group levels.

- ref:

  Optional reference level(s). If given, each other level is compared to
  each reference; otherwise, all pairs are compared (later levels vs
  earlier levels).

- labels:

  Optional named character vector of short labels for group levels
  (e.g., `c(Tetraploid_1 = "T1")`), used in contrast names.

- sep:

  Separator between groups in contrast names.

## Value

A named character vector of contrast expressions (see the `contrasts`
argument of
[`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)).

## Examples

``` r
pairwise_contrasts(c("D1", "D2", "T1", "T2"), ref = c("D1", "D2"))
#>      T1 vs D1      T2 vs D1      T1 vs D2      T2 vs D2 
#> "`T1` - `D1`" "`T2` - `D1`" "`T1` - `D2`" "`T2` - `D2`" 
pairwise_contrasts(c("2x", "4x", "6x"))
#>      4x vs 2x      6x vs 2x      6x vs 4x 
#> "`4x` - `2x`" "`6x` - `2x`" "`6x` - `4x`" 
```
