# Filter genes with low counts

Keeps genes with counts \>= `min_count` in at least `min_prop` of the
samples (or in at least `min_samples` samples).

## Usage

``` r
filter_low_counts(
  se,
  min_count = 1,
  min_prop = 0.5,
  min_samples = NULL,
  assay = "counts"
)
```

## Arguments

- se:

  A `SummarizedExperiment` object with a count assay.

- min_count:

  Minimum count.

- min_prop:

  Minimum proportion of samples with counts \>= `min_count`. Ignored if
  `min_samples` is given.

- min_samples:

  Optional minimum number of samples.

- assay:

  Assay name or index.

## Value

A filtered `SummarizedExperiment` object.

## Examples

``` r
data(rnaseq_ath)
dim(filter_low_counts(rnaseq_ath, min_count = 1, min_prop = 0.5))
#> [1] 19888    25
```
