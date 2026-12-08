# Terms consistently enriched across contrasts of the same set

Finds terms significant with the same sign of NES in at least `min_n`
contrasts of the same set (e.g., in \>= 3 tetraploid lines relative to
the same diploid line).

## Usage

``` r
shared_terms(
  gsea,
  contrast_sets,
  min_n = 3,
  alpha = 0.05,
  id_cols = c("dataset", "term", "name")
)
```

## Arguments

- gsea:

  A data frame of GSEA results (see
  [`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md)).

- contrast_sets:

  Named character vector mapping contrasts to sets (see
  [`shared_across_contrasts()`](https://polyploidybii.github.io/pi3kit/reference/shared_across_contrasts.md)).

- min_n:

  Minimum number of contrasts in a set.

- alpha:

  Cut-off for adjusted P-values.

- id_cols:

  Columns identifying terms (and data sets).

## Value

A data frame with one row per term and direction (only terms passing
`min_n` in at least one set), sorted by decreasing number of contrasts
and absolute mean NES, with columns:

- The `id_cols` present in `gsea` (character).

- `direction` (character): 'Up' (NES \> 0) or 'Down' (NES \< 0).

- `n_<set>` (integer; one column per set): number of contrasts of the
  set in which the term is significant.

- `n_contrasts` (integer): total number of contrasts in which the term
  is significant.

- `contrasts` (character): contrasts in which the term is significant,
  separated by ', '.

- `sets` (character): sets in which the term passes `min_n`, separated
  by ', '.

- `mean_NES` (numeric): mean NES across significant contrasts.

## Examples

``` r
gsea <- data.frame(
    dataset = "x", term = "t1", name = "Term 1",
    contrast = c("T1 vs D1", "T2 vs D1"), NES = c(2, 1.8),
    padj = c(0.01, 0.02)
)
shared_terms(gsea, c("T1 vs D1" = "D1", "T2 vs D1" = "D1"), min_n = 2)
#>   dataset term   name direction n_D1 n_contrasts          contrasts sets
#> 1       x   t1 Term 1        Up    2           2 T1 vs D1, T2 vs D1   D1
#>   mean_NES
#> 1      1.9
```
