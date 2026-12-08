# Fit weighted limma models and extract tidy statistics

Models include one mean per group (`~ 0 + group`), optional fixed
blocking effects, sample weights (see `weights`), and, optionally, a
random block effect estimated with
[`limma::duplicateCorrelation()`](https://rdrr.io/pkg/limma/man/dupcor.html)
(e.g., fractions from the same plant). Prior variances are
intensity-dependent (`trend = TRUE`) and robust by default. Missing
values are not imputed.

## Usage

``` r
fit_limma(
  se,
  contrasts,
  assay = 1,
  group_col = "group",
  weights = "group",
  block_cols = NULL,
  dup_block = NULL,
  min_obs = NULL,
  trend = TRUE,
  robust = TRUE,
  lfc = log2(1.5),
  alpha = 0.05,
  adjust = "BH"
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

- dup_block:

  Optional colData column with blocks for
  [`limma::duplicateCorrelation()`](https://rdrr.io/pkg/limma/man/dupcor.html).

- min_obs:

  Minimum number of observations per group for a feature to be tested in
  a contrast. If `NULL`, all features with estimable contrasts are
  tested.

- trend, robust:

  Passed to
  [`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html).

- lfc, alpha:

  Log2 fold change and adjusted P-value cut-offs used to classify
  features (see Value).

- adjust:

  Multiple testing correction method (see
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)).

## Value

A data frame with one row per tested feature and contrast, with columns:

- `feature` (character): feature ID (row names of `se`).

- `contrast` (factor): contrast name, with levels in the order of
  `contrasts`.

- `logFC` (numeric): log2 fold change.

- `AveExpr` (numeric): average log-abundance across all samples.

- `stat` (numeric): moderated t statistic.

- `pval` (numeric): P-value.

- `padj` (numeric): P-value adjusted with `adjust` within each contrast.

- `regulation` (character): 'Up', 'Down', or 'Unchanged', based on
  `padj` \< `alpha` only.

- `regulation_fc` (character): 'Up', 'Down', or 'Unchanged', based on
  `padj` \< `alpha` and \|`logFC`\| \>= `lfc`.

- `da_class` (factor): combined class: 'Up (P + FC)', 'Up (P; small
  FC)', 'Down (P; small FC)', 'Down (P + FC)', or 'Unchanged'.

## Details

For each contrast, only features with \>= `min_obs` observed values in
every group with nonzero weight are tested (if `min_obs` is not `NULL`),
and P-values are adjusted for multiple testing among tested features
(features without observed values are removed). Features that cannot be
tested can be analyzed with
[`test_detection()`](https://polyploidybii.github.io/pi3kit/reference/test_detection.md).

## Examples

``` r
se <- sim_se()
cons <- c(pairwise_contrasts(levels(se$group), ref = "D1"),
    ploidy_contrast(se, test = "4x", ref = "2x"))
res <- fit_limma(se, cons, weights = "group")
#> Warning: Partial NA coefficients for 13 probe(s)
head(res)
#>   feature contrast       logFC  AveExpr       stat      pval      padj
#> 1   F0001 D2 vs D1 -0.33306876 19.73823 -1.2194195 0.2228567 0.9938704
#> 2   F0002 D2 vs D1 -0.18880211 20.39157 -0.7673968 0.4429537 0.9938704
#> 3   F0003 D2 vs D1 -0.11383745 23.90164 -0.4459607 0.6556833 0.9938704
#> 4   F0004 D2 vs D1  0.13093336 19.65703  0.5379087 0.5907116 0.9938704
#> 5   F0005 D2 vs D1 -0.04283925 19.82113 -0.1755422 0.8606748 0.9938704
#> 6   F0006 D2 vs D1  0.23173843 22.66836  0.9120236 0.3619417 0.9938704
#>   regulation regulation_fc  da_class
#> 1  Unchanged     Unchanged Unchanged
#> 2  Unchanged     Unchanged Unchanged
#> 3  Unchanged     Unchanged Unchanged
#> 4  Unchanged     Unchanged Unchanged
#> 5  Unchanged     Unchanged Unchanged
#> 6  Unchanged     Unchanged Unchanged
count_da(res)
#>   contrast n_tested Up (P only) Up (P + FC) Down (P only) Down (P + FC)
#> 1 D2 vs D1      289           0           0             0             0
#> 2 T1 vs D1      289          32          32            23            23
#> 3 T2 vs D1      291          33          33            26            26
#> 4      All      284          31          31            24            24
```
