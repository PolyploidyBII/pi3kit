# Self-contained gene/metabolite set tests with limma::fry

Tests whether features in each set change together, using the same
design, contrasts, and sample weights as
[`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md).
Only features without missing values are used.

## Usage

``` r
fry_sets(
  se,
  contrasts,
  t2g,
  t2n = NULL,
  assay = 1,
  group_col = "group",
  weights = "group",
  block_cols = NULL,
  min_size = 3,
  max_size = 500,
  trend = TRUE,
  robust = TRUE
)
```

## Arguments

- se:

  A `SummarizedExperiment` object with log-scale abundances.

- contrasts:

  Named character vector of contrasts: linear combinations of group
  levels (e.g., `"Tetraploid_1 - Diploid"`, or
  `"(Tetraploid_1 + Tetraploid_2) / 2 - Diploid"`), named by contrast
  labels (e.g., `"T1 vs D"`). Group names that are not syntactic (e.g.,
  `"2x_2C"`) can be used as they are, or quoted with backticks. See
  [`pairwise_contrasts()`](https://polyploidybii.github.io/pi3kit/reference/pairwise_contrasts.md)
  and
  [`ploidy_contrast()`](https://polyploidybii.github.io/pi3kit/reference/ploidy_contrast.md).

- t2g:

  Data frame with term-to-feature mappings (columns: term, feature).

- t2n:

  Optional data frame with term-to-name mappings (columns: term, name).

- assay:

  Assay name or index.

- group_col:

  Name of the colData column with groups.

- weights:

  Weighting strategy for limma sample weights (estimated with
  [`limma::arrayWeights()`](https://rdrr.io/pkg/limma/man/arrayWeights.html)):
  `"none"` (all weights = 1), `"sample"` (one variance parameter per
  sample), or the name of a colData column (one variance parameter per
  level of that variable, e.g., `"group"` or `"ploidy"`). Alternatively,
  a numeric vector of sample weights.

- block_cols:

  Optional colData columns with fixed blocking effects.

- min_size, max_size:

  Minimum and maximum set sizes (after intersecting with features
  without missing values).

- trend, robust:

  Passed to
  [`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html).

## Value

A data frame with one row per term and contrast, sorted by contrast and
P-value, with columns:

- `term` (character): term ID.

- `contrast` (factor): contrast name, with levels in the order of
  `contrasts`.

- `size` (integer): number of features in the set (after removing
  features with missing values).

- `direction` (character): 'Up' or 'Down', the net direction of change
  of the set.

- `pval` (numeric): P-value of the
  [`limma::fry()`](https://rdrr.io/pkg/limma/man/roast.html) test.

- `padj` (numeric): Benjamini-Hochberg adjusted P-value (within
  contrast).

- `name` (character): term name (only if `t2n` is given).

## Examples

``` r
se <- sim_se(prop_na = 0)
t2g <- data.frame(term = rep(c("DA", "random"), each = 20),
    feature = rownames(se)[c(1:20, 201:220)])
fry_sets(se, c(All = "(T1 + T2) / 2 - (D1 + D2) / 2"), t2g = t2g)
#>   contrast   term size direction      pval       padj
#> 1      All     DA   19        Up 0.0308154 0.06163081
#> 2      All random   20        Up 0.9753012 0.97530125
```
