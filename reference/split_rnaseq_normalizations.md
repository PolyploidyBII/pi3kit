# Create library size- and spike-in-normalized RNA-seq data sets

In PI3 RNA-seq analyses, data are analyzed in two separate
`SummarizedExperiment` objects: one normalized by library size, and one
normalized by cell number (using spike-in controls). They are kept as
separate objects (and not as assays of the same object) because
spike-ins do not always work for all samples, so the spike-in data set
usually has fewer samples.

## Usage

``` r
split_rnaseq_normalizations(
  se,
  spikein_col = "spike_in",
  spikein_pattern = "^ERCC",
  libsize_method = "ratio",
  ...
)
```

## Arguments

- se:

  A `SummarizedExperiment` object with raw counts, including spike-in
  features.

- spikein_col:

  Name of a logical colData column indicating samples with reliable
  spike-ins. If `NULL`, all samples are used.

- spikein_pattern:

  Regular expression matching spike-in feature IDs.

- libsize_method:

  Method for library size normalization (`"ratio"` or `"deconvolution"`;
  see
  [`add_size_factors()`](https://polyploidybii.github.io/pi3kit/reference/add_size_factors.md)).

- ...:

  Additional arguments passed to
  [`add_size_factors()`](https://polyploidybii.github.io/pi3kit/reference/add_size_factors.md).

## Value

A `SimpleList` with elements `libsize` and `spikein`
(`SummarizedExperiment` objects with size factors and without spike-in
features).

## Examples

``` r
data(rnaseq_ath)
se_list <- split_rnaseq_normalizations(rnaseq_ath)
se_list
#> List of length 2
#> names(2): libsize spikein
```
