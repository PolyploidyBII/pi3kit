# Table of NES values per contrast for the top enriched terms

Each cell shows the NES and a symbol for adjusted P-values (\* \< 0.05,
\*\* \< 0.01, \*\*\* \< 0.001). Terms are ranked by their largest
absolute NES among significant contrasts.

## Usage

``` r
nes_table(gsea, contrasts = NULL, top_n = 50, alpha = 0.05)
```

## Arguments

- gsea:

  GSEA results for a single data set and database (see
  [`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md)).

- contrasts:

  Optional contrast names (columns), in order.

- top_n:

  Maximum number of terms.

- alpha:

  Cut-off for adjusted P-values.

## Value

A data frame with one row per term (sorted by decreasing absolute NES),
with columns:

- `term` (character): term name (column `name` of `gsea`).

- One column per contrast (character), named after the contrast, with
  NES values (2 decimals) followed by significance symbols, or '-' if
  the term was not tested in the contrast.

## Examples

``` r
gsea <- data.frame(term = c("t1", "t1", "t2"), name = c("A", "A", "B"),
    contrast = c("c1", "c2", "c1"), NES = c(2, 1.5, -1.8),
    padj = c(0.001, 0.2, 0.01))
nes_table(gsea)
#>   term     c1   c2
#> 1    A 2.00** 1.50
#> 2    B -1.80*    -
```
