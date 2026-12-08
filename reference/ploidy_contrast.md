# Define a contrast between ploidy levels, averaged over groups

Creates a contrast comparing the average of all groups with a given
ploidy level (e.g., all tetraploid lines) with the average of all groups
with another ploidy level (e.g., all diploid lines).

## Usage

``` r
ploidy_contrast(
  se,
  test,
  ref,
  group_col = "group",
  ploidy_col = "ploidy",
  name = "All"
)
```

## Arguments

- se:

  A `SummarizedExperiment` object.

- test, ref:

  Ploidy levels to compare (`test` - `ref`).

- group_col, ploidy_col:

  Names of the colData columns with groups and ploidy levels. Groups
  must be nested in ploidy levels.

- name:

  Name of the contrast.

## Value

A named character vector of length 1 (see the `contrasts` argument of
[`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)).

## Examples

``` r
se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(x = matrix(rnorm(40), ncol = 10)),
    colData = data.frame(
        group = rep(c("D1", "D2", "T1", "T2", "T3"), each = 2),
        ploidy = rep(c("2x", "4x"), c(4, 6))
    )
)
ploidy_contrast(se, test = "4x", ref = "2x")
#>                                            All 
#> "(`T1` + `T2` + `T3`) / 3 - (`D1` + `D2`) / 2" 
```
