# Overrepresentation analysis

Runs
[`clusterProfiler::enricher()`](https://rdrr.io/pkg/clusterProfiler/man/enricher.html)
for sets of features, e.g., up- and down-regulated features in each
contrast.

## Usage

``` r
run_ora(
  x,
  t2g,
  t2n = NULL,
  universe = NULL,
  by = "contrast",
  direction_col = "regulation",
  min_size = 5,
  max_size = 500
)
```

## Arguments

- x:

  Either a tidy data frame of DE/DA statistics (as returned by
  [`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)
  or
  [`fit_deseq2()`](https://polyploidybii.github.io/pi3kit/reference/fit_deseq2.md)),
  or a named list of character vectors (feature IDs). For data frames,
  features are split by the `by` columns and by direction
  (`direction_col`), and 'Unchanged' features are not used as sets.

- t2g:

  Data frame with term-to-feature mappings (columns: term, feature).

- t2n:

  Optional data frame with term-to-name mappings (columns: term, name).

- universe:

  Background features. If `NULL` (default; only for data frames), all
  features in each group of `by` (i.e., all tested features) are used.
  Otherwise, a character vector (used for all sets) or, if `x` is a
  list, a list of character vectors with the same names as `x`.

- by:

  (Data frames only) Names of the columns defining groups of results,
  e.g., `"contrast"`, or `c("dataset", "contrast")` for combined results
  from multiple data sets. Use `NULL` for a single group.

- direction_col:

  (Data frames only) Name of the column with directions ('Up', 'Down',
  or 'Unchanged'), e.g., `"regulation"` or `"regulation_fc"`.

- min_size, max_size:

  Minimum and maximum term sizes.

## Value

A data frame with one row per set and tested term (no P-value cut-off),
with columns:

- If `x` is a data frame: the `by` columns (same types as in `x`) and
  `direction` (character; 'Up' or 'Down'). If `x` is a list: `set`
  (character; list names).

- `term` (character): term ID.

- `name` (character): term name (from `t2n`; the term ID if `t2n` is
  `NULL`).

- `GeneRatio` (character): number of features in the set annotated to
  the term / number of features in the set annotated to any term (e.g.,
  '15/120').

- `BgRatio` (character): same as `GeneRatio`, for the universe.

- `pval` (numeric): P-value of the hypergeometric test.

- `padj` (numeric): Benjamini-Hochberg adjusted P-value (within set).

- `features` (character): features in the set annotated to the term,
  separated by '/'.

- `n` (integer): number of features in `features`.

## Examples

``` r
t2g <- data.frame(term = rep(c("T1", "T2"), each = 10),
    feature = c(letters[1:10], letters[11:20]))

# From a list of sets
sets <- list(Up = letters[1:8], Down = letters[11:13])
run_ora(sets, t2g = t2g, universe = letters, min_size = 2)
#>    set term name GeneRatio BgRatio         pval         padj        features n
#> 1   Up   T1   T1       8/8   10/20 0.0003572279 0.0003572279 a/b/c/d/e/f/g/h 8
#> 2 Down   T2   T2       3/3   10/20 0.1052631579 0.1052631579           k/l/m 3

# From a table of DE statistics
stats <- data.frame(feature = letters, contrast = "A",
    regulation = rep(c("Up", "Unchanged"), c(8, 18)))
run_ora(stats, t2g = t2g, min_size = 2)
#>   contrast direction term name GeneRatio BgRatio         pval         padj
#> 1        A        Up   T1   T1       8/8   10/20 0.0003572279 0.0003572279
#>          features n
#> 1 a/b/c/d/e/f/g/h 8
```
