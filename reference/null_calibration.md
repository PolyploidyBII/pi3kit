# Calibration of P-values under the null hypothesis

Each group is split into all possible pairs of halves of its replicates
(e.g., for 3 replicates: 1 vs 2-3, 2 vs 1-3, and 3 vs 1-2); the two
halves are coded as separate groups ('A' and 'B'), and A vs B is tested
(null contrasts, since replicates come from the same group). With a
well-specified model, the proportion of P \< `alpha` (false positive
rate, FPR) should be close to `alpha` in every group.

## Usage

``` r
null_calibration(
  se,
  assay = 1,
  weights = NULL,
  group_col = "group",
  block_cols = NULL,
  alpha = 0.05,
  trend = TRUE,
  robust = TRUE,
  fun = NULL
)
```

## Arguments

- se:

  A `SummarizedExperiment` object with log-scale abundances.

- assay:

  Assay name or index.

- weights:

  Numeric vector of sample weights used by the default limma models
  (ignored if `fun` is given). Default: no weights.

- group_col:

  Name of the colData column with groups.

- block_cols:

  Optional blocking variables (fixed effects).

- alpha:

  Nominal significance level.

- trend, robust:

  Passed to
  [`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html).

- fun:

  Optional function taking a `SummarizedExperiment` object with a factor
  `.null_group` in its colData and returning P-values for A vs B (to
  calibrate other models, e.g., msqrob2).

## Value

A data frame with one row per group and replicate split, with columns:

- `group` (character): group.

- `split` (integer): split index.

- `n_tested` (integer): number of features with P-values.

- `fpr` (numeric): proportion of P-values \< `alpha` (false positive
  rate).

## Examples

``` r
se <- sim_se()
cal <- null_calibration(se)
tapply(cal$fpr, cal$group, mean)
#>          D1          D2          T1          T2 
#> 0.007263944 0.006003861 0.260670760 0.008454201 
```
