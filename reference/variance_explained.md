# Proportion of variance explained by sample variables

PVCA-like variance partitioning: the proportion of total variance
explained by each variable is the sum over the first PCs (explaining at
least `min_cumvar` of the variance) of the PC variance times the
proportion of variance of the PC explained by the variable (from
sequential sums of squares, in the order given in `vars`).

## Usage

``` r
variance_explained(
  se,
  assay = 1,
  vars = c("ploidy", "group", "rep_block"),
  min_cumvar = 0.8,
  adjust = TRUE
)
```

## Arguments

- se:

  A `SummarizedExperiment` object without missing values (e.g., imputed
  data).

- assay:

  Assay name or index.

- vars:

  Model terms (colData columns or interactions such as `"ploidy:line"`).

- min_cumvar:

  Minimum cumulative proportion of variance of the PCs used.

- adjust:

  Logical indicating whether to use omega^2 (`TRUE`) or eta^2 (`FALSE`).

## Value

A data frame with one row per variable, with columns:

- `variable` (character): model term (as in `vars`), plus 'Residuals'.

- `prop` (numeric): proportion of total variance explained (omega^2 or
  eta^2, weighted by PC variances; between 0 and 1).

## Details

Raw proportions of sums of squares (eta^2) increase with the number of
degrees of freedom of each term, even without true effects. With
`adjust = TRUE` (default), proportions are corrected for degrees of
freedom (omega^2, computed with
[`effectsize::omega_squared()`](https://easystats.github.io/effectsize/reference/eta_squared.html);
negative values are set to 0), so that they are comparable across
variables.

## Examples

``` r
se <- sim_se(prop_na = 0)
variance_explained(se, vars = c("ploidy", "group", "rep_block"))
#> 5 features with missing values were removed. Consider imputing missing values for PCA.
#>    variable         prop
#> 1    ploidy 6.026485e-01
#> 2     group 8.421813e-02
#> 3 rep_block 5.603744e-05
#> 4 Residuals 3.130773e-01
```
