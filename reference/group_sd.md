# Within-group standard deviations

Within-group standard deviations

## Usage

``` r
group_sd(se, assay = 1, group_col = "group")
```

## Arguments

- se:

  A `SummarizedExperiment` object with log-scale values.

- assay:

  Assay name or index.

- group_col:

  Name of the colData column with groups.

## Value

A data frame with one row per feature and group (groups with missing SDs
are removed), with columns:

- `feature` (character): feature ID.

- `group` (character): group.

- `sd` (numeric): within-group standard deviation of log2 values
  (approximately the coefficient of variation on the original scale).

## Examples

``` r
se <- sim_se()
gsd <- group_sd(se)
tapply(gsd$sd, gsd$group, median)
#>        D1        D2        T1        T2 
#> 0.2505326 0.2546063 0.4910344 0.2430318 
```
