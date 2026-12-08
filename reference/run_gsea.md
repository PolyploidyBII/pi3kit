# Rank-based enrichment analysis (GSEA)

Runs
[`clusterProfiler::GSEA()`](https://rdrr.io/pkg/clusterProfiler/man/GSEA.html)
(fgsea method) on features ranked by a statistic (e.g., moderated t or
Wald statistics), for each contrast.

## Usage

``` r
run_gsea(
  x,
  t2g,
  t2n = NULL,
  by = "contrast",
  stat_col = "stat",
  min_size = 5,
  max_size = 500,
  seed = 123
)
```

## Arguments

- x:

  Either a tidy data frame of DE/DA statistics (as returned by
  [`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)
  or
  [`fit_deseq2()`](https://polyploidybii.github.io/pi3kit/reference/fit_deseq2.md)),
  or a named list of named numeric vectors (ranking statistics, named by
  feature ID). Data frames are split by the `by` columns, and must have
  unique features within each group.

- t2g:

  Data frame with term-to-feature mappings (columns: term, feature).

- t2n:

  Optional data frame with term-to-name mappings (columns: term, name).

- by:

  (Data frames only) Names of the columns defining groups of results,
  e.g., `"contrast"`, or `c("dataset", "contrast")` for combined results
  from multiple data sets. Use `NULL` for a single group.

- stat_col:

  (Data frames only) Name of the column with ranking statistics.

- min_size, max_size:

  Minimum and maximum term sizes.

- seed:

  Random seed (for reproducible permutation P-values).

## Value

A data frame with one row per ranked list and tested term (no P-value
cut-off), with columns:

- If `x` is a data frame: the `by` columns (same types as in `x`). If
  `x` is a list: `set` (character; list names).

- `term` (character): term ID.

- `name` (character): term name (from `t2n`; the term ID if `t2n` is
  `NULL`).

- `size` (integer): number of ranked features annotated to the term.

- `NES` (numeric): normalized enrichment score (positive: enriched at
  the top of the ranking, i.e., high statistics).

- `pval` (numeric): permutation P-value.

- `padj` (numeric): Benjamini-Hochberg adjusted P-value (within ranked
  list).

- `core_features` (character): leading-edge features, separated by '/'.

## Examples

``` r
set.seed(1)
x <- stats::setNames(rnorm(200), paste0("g", 1:200))
x[1:20] <- x[1:20] + 3
t2g <- data.frame(term = rep(c("T1", "T2"), each = 20),
    feature = paste0("g", c(1:20, 101:120)))

# From a table of DE statistics
stats <- data.frame(feature = names(x), contrast = "A", stat = x)
run_gsea(stats, t2g = t2g)
#>   contrast term name size       NES         pval         padj
#> 1        A   T1   T1   20 2.3842906 1.744829e-16 3.489658e-16
#> 2        A   T2   T2   20 0.5053561 9.870588e-01 9.870588e-01
#>                                                        core_features
#> 1 g4/g11/g15/g18/g19/g8/g20/g9/g7/g12/g5/g2/g17/g16/g10/g13/g1/g6/g3
#> 2                                           g106/g110/g113/g108/g107

# From a list of ranked statistics
run_gsea(list(A = x), t2g = t2g)
#>   set term name size       NES         pval         padj
#> 1   A   T1   T1   20 2.3842906 1.744829e-16 3.489658e-16
#> 2   A   T2   T2   20 0.5053561 9.870588e-01 9.870588e-01
#>                                                        core_features
#> 1 g4/g11/g15/g18/g19/g8/g20/g9/g7/g12/g5/g2/g17/g16/g10/g13/g1/g6/g3
#> 2                                           g106/g110/g113/g108/g107
```
