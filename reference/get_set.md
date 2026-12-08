# Extract a set from a QFeatures object, with sample metadata

A quiet wrapper around
[`MultiAssayExperiment::getWithColData()`](https://github.com/waldronlab/MultiAssayExperiment/reference/MultiAssayExperiment-helpers.html),
which returns a set of a `QFeatures` object as a `SummarizedExperiment`
with the colData of the `QFeatures` object (as required by most pi3kit
functions).

## Usage

``` r
get_set(qf, i)
```

## Arguments

- qf:

  A `QFeatures` object.

- i:

  Name or index of the set.

## Value

A `SummarizedExperiment` object.

## Examples

``` r
data(ms_ath)
get_set(ms_ath, "protein")
#> class: SummarizedExperiment 
#> dim: 3243 12 
#> metadata(0):
#> assays(1): intensity
#> rownames(3243): A0A178U6D3;A0A7G2FK87;Q9FG81
#>   A0A178U6W6;A0A178U930;F4KDK1;Q8RXT0 ... Q9ZWA8 Q9ZWT2
#> rowData names(5): protein_names genes agi symbol description
#> colnames(12): D_01 D_02 ... T3_14 T3_15
#> colData names(5): sample_id ploidy line group rep_block
```
