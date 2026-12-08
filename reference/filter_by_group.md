# Filter features by the number of observations per group

Keeps features with \>= `min_n` non-missing values in at least one
group. Zeros should be converted to `NA` beforehand (e.g., with
[`QFeatures::zeroIsNA()`](https://rformassspectrometry.github.io/QFeatures/reference/QFeatures-missing-data.html)).

## Usage

``` r
filter_by_group(
  object,
  min_n = 3,
  group_col = "group",
  assay = 1,
  i = NULL,
  name = NULL
)
```

## Arguments

- object:

  A `SummarizedExperiment` or `QFeatures` object.

- min_n:

  Minimum number of non-missing values.

- group_col:

  Name of the colData column with groups.

- assay:

  Assay name or index (for `SummarizedExperiment` objects).

- i, name:

  For `QFeatures` objects: the set to filter, and the name of the new
  (filtered) set, which is linked to `i`.

## Value

An object of the same class as `object`: a filtered
`SummarizedExperiment`, or a `QFeatures` object with an additional set.

## Examples

``` r
data(ms_ath)
qf <- QFeatures::zeroIsNA(ms_ath, i = "protein")
qf <- filter_by_group(qf, min_n = 2, i = "protein",
    name = "protein_filtered")
qf
#> An instance of class QFeatures (type: bulk) with 4 sets:
#> 
#>  [1] protein: SummarizedExperiment with 3243 rows and 12 columns 
#>  [2] metab_pos: SummarizedExperiment with 10463 rows and 12 columns 
#>  [3] metab_neg: SummarizedExperiment with 7567 rows and 12 columns 
#>  [4] protein_filtered: SummarizedExperiment with 3171 rows and 12 columns 
```
