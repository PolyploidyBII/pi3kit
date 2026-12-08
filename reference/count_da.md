# Count differentially abundant features per criterion

'P only' counts all features with adjusted P-values below the cut-off,
and 'P + FC' counts those that also pass the fold change cut-off, so
'P + FC' is always a subset of 'P only'.

## Usage

``` r
count_da(da_stats, by = c("dataset", "contrast"))
```

## Arguments

- da_stats:

  A data frame of DA statistics, e.g., the output of
  [`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)
  or
  [`fit_deseq2()`](https://polyploidybii.github.io/pi3kit/reference/fit_deseq2.md)
  (columns `regulation` and `regulation_fc` are required).

- by:

  Grouping columns. Columns not present in `da_stats` are ignored.

## Value

A data frame with one row per group, with columns:

- The `by` columns present in `da_stats` (same types as in `da_stats`).

- `n_tested` (integer): number of features tested.

- `Up (P only)`, `Down (P only)` (integer): number of features with
  `regulation` 'Up' or 'Down' (adjusted P-value below the cut-off).

- `Up (P + FC)`, `Down (P + FC)` (integer): number of features with
  `regulation_fc` 'Up' or 'Down' (adjusted P-value and fold change
  cut-offs).

## Examples

``` r
se <- sim_se()
res <- fit_limma(se, pairwise_contrasts(levels(se$group), ref = "D1"))
#> Warning: Partial NA coefficients for 13 probe(s)
count_da(res)
#>   contrast n_tested Up (P only) Up (P + FC) Down (P only) Down (P + FC)
#> 1 D2 vs D1      289           0           0             0             0
#> 2 T1 vs D1      289          32          32            23            23
#> 3 T2 vs D1      291          33          33            26            26
```
