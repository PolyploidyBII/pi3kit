# Compare limma weighting strategies

Strategies are compared with model fit and calibration of P-values under
the null hypothesis (see
[`null_calibration()`](https://polyploidybii.github.io/pi3kit/reference/null_calibration.md)).
Model fit is the REML log-likelihood of feature-wise weighted linear
models (y ~ N(Xb, s2 / w), using observed values only, with s2 profiled
out), summed across features. Since weights are shared across features,
AIC and BIC penalize each strategy for its number of variance parameters
(BIC uses the number of features as sample size).

## Usage

``` r
compare_weights(
  se,
  strategies = c("none", "ploidy", "group", "sample"),
  assay = 1,
  group_col = "group",
  block_cols = NULL,
  alpha = 0.05
)
```

## Arguments

- se:

  A `SummarizedExperiment` object with log-scale abundances.

- strategies:

  Weighting strategies (see the `weights` argument of
  [`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)).

- assay:

  Assay name or index.

- group_col:

  Name of the colData column with groups.

- block_cols:

  Optional blocking variables (fixed effects).

- alpha:

  Nominal significance level for calibration.

## Value

A list with elements:

- `summary`: a data frame with one row per strategy, with columns:

  - `strategy` (factor): weighting strategy, with levels in the order of
    `strategies`.

  - `loglik` (numeric): REML log-likelihood summed across features.

  - `n_par` (numeric): number of variance parameters of the weights.

  - `AIC`, `BIC` (numeric): Akaike and Bayesian information criteria.

  - `dBIC` (numeric): BIC difference to the best (lowest BIC) strategy.

  - `fpr_min`, `fpr_max` (numeric): minimum and maximum false positive
    rates across groups, under the null (see
    [`null_calibration()`](https://polyploidybii.github.io/pi3kit/reference/null_calibration.md)).

  - `calibration_error` (numeric): mean \|FPR - `alpha`\| across groups.

- `calibration`: a data frame with the output of
  [`null_calibration()`](https://polyploidybii.github.io/pi3kit/reference/null_calibration.md)
  for each strategy, plus column `strategy` (character).

- `weights`: a named list of numeric vectors (sample weights per
  strategy).

## Examples

``` r
se <- sim_se()
cw <- compare_weights(se, strategies = c("none", "ploidy", "group"))
cw$summary
#>   strategy    loglik n_par      AIC      BIC     dBIC     fpr_min    fpr_max
#> 1     none -1447.233     0 2894.465 2894.465 325.4979 0.006003861 0.26067076
#> 2   ploidy -1377.204     1 2756.408 2760.112 191.1443 0.002419851 0.15191094
#> 3    group -1275.928     3 2557.856 2568.967   0.0000 0.038638940 0.06733429
#>   calibration_error
#> 1       0.084737188
#> 2       0.041263343
#> 3       0.009677707
```
