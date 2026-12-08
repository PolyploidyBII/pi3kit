# Remove redundant enriched terms

Within each group (e.g., data set and contrast), terms are sorted by
P-value, and a term is removed if its feature set has Jaccard similarity
at least `threshold` with a more significant term that was kept.

## Usage

``` r
reduce_redundancy(
  res,
  t2g,
  threshold = 0.7,
  group_vars = c("set", "dataset", "contrast", "direction")
)
```

## Arguments

- res:

  A data frame of enrichment results with columns `term` and `pval` (see
  [`run_ora()`](https://polyploidybii.github.io/pi3kit/reference/run_ora.md)
  and
  [`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md)).

- t2g:

  Data frame with term-to-feature mappings (columns: term, feature).

- threshold:

  Jaccard similarity threshold.

- group_vars:

  Columns defining groups of results (columns not present in `res` are
  ignored).

## Value

`res` (as a data frame, with the same columns) without redundant terms,
sorted by P-value within groups.

## Examples

``` r
t2g <- data.frame(term = rep(c("T1", "T2", "T3"), each = 4),
    feature = c("a", "b", "c", "d", "a", "b", "c", "e", "x", "y", "z", "w"))
res <- data.frame(dataset = "x", contrast = "A",
    term = c("T1", "T2", "T3"), pval = c(0.001, 0.01, 0.02))
reduce_redundancy(res, t2g, threshold = 0.5)
#>   dataset contrast term  pval
#> 1       x        A   T1 0.001
#> 2       x        A   T3 0.020
```
