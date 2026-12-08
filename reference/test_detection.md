# Test for differences in detection frequency

Features detected in some samples only (e.g., proteins detected in
tetraploids only) cannot be tested for differential abundance, so they
are tested for differential detection instead. For each contrast:

- If the contrast compares one group with another (e.g., T1 vs D1),
  features are classified as 'Gained' if they are detected in \>=
  `min_n` replicates of the test group and in none of the reference
  group, and as 'Lost' in the opposite case. With few replicates, no
  exact test can reach significance after multiple testing correction,
  so this is a descriptive rule.

- If the contrast involves more than one group on either side (e.g., all
  tetraploids vs all diploids), Fisher's exact test (detection x side)
  is used or, if `strata` is given, an exact Cochran-Mantel-Haenszel
  test stratified by `strata` (e.g., lineages, when each lineage has its
  own diploid and tetraploid groups). P-values are adjusted with
  `adjust`, and features with adjusted P-values \< `alpha` are
  classified as 'Gained' or 'Lost'.

## Usage

``` r
test_detection(
  se,
  contrasts,
  assay = 1,
  group_col = "group",
  min_n = 3,
  strata = NULL,
  alpha = 0.05,
  adjust = "BH"
)
```

## Arguments

- se:

  A `SummarizedExperiment` object, with `NA` for missing values.

- contrasts:

  Named character vector of contrasts (see
  [`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)).

- assay:

  Assay name or index.

- group_col:

  Name of the colData column with groups.

- min_n:

  Minimum number of detections for the on/off rule.

- strata:

  Optional name of a colData column with strata for
  Cochran-Mantel-Haenszel tests.

- alpha:

  Cut-off for adjusted P-values.

- adjust:

  Multiple testing correction method.

## Value

A data frame with one row per feature and contrast (only features with
at least one missing value), with columns:

- `feature` (character): feature ID.

- `contrast` (factor): contrast name, with levels in the order of
  `contrasts`.

- `n_det_test`, `n_det_ref` (numeric): number of samples in which the
  feature was detected in the test and reference groups.

- `n_test`, `n_ref` (integer): number of samples in the test and
  reference groups.

- `pval` (numeric): P-value of Fisher's exact test or exact CMH test
  (`NA` for one-vs-one contrasts, which use the on/off rule).

- `padj` (numeric): adjusted P-value (`NA` for one-vs-one contrasts).

- `detection` (character): 'Gained', 'Lost', or 'Unchanged' in the test
  group(s) relative to the reference group(s).

## Examples

``` r
se <- sim_se(prop_na = 0.2)
cons <- c(pairwise_contrasts(levels(se$group), ref = "D1"),
    ploidy_contrast(se, test = "4x", ref = "2x"))
dd <- test_detection(se, cons, min_n = 2)
table(dd$contrast, dd$detection)
#>           
#>            Gained Lost Unchanged
#>   D2 vs D1      5    8       160
#>   T1 vs D1     12    8       153
#>   T2 vs D1     10    5       158
#>   All           0    0       173
```
