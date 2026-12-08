# Add size factors to a SummarizedExperiment object

Size factors are stored in the colData column `sizeFactor`, which is
used by DESeq2 (see
[`fit_deseq2()`](https://polyploidybii.github.io/pi3kit/reference/fit_deseq2.md)).

## Usage

``` r
add_size_factors(
  se,
  method = c("ratio", "spikein", "deconvolution"),
  spikein_pattern = "^ERCC",
  remove_spikeins = TRUE,
  clusters = NULL,
  assay = "counts"
)
```

## Arguments

- se:

  A `SummarizedExperiment` object with a count assay.

- method:

  Size factor estimation method (see Details).

- spikein_pattern:

  Regular expression matching spike-in feature IDs.

- remove_spikeins:

  Logical indicating whether to remove spike-in features from the
  returned object.

- clusters:

  For `method = "deconvolution"`: optional vector of sample clusters
  (e.g., groups).

- assay:

  Name or index of the count assay.

## Value

A `SummarizedExperiment` object with size factors in the colData column
`sizeFactor`.

## Details

Methods:

- ratio:

  DESeq2's median-of-ratios method, using non-spike-in features
  (normalization by library size).

- spikein:

  Median-of-ratios using spike-in features only (normalization by cell
  number/volume). Since polyploid cells usually have more transcripts
  per cell, this method keeps differences in transcriptome size, which
  library-size normalization removes.

- deconvolution:

  Pooling and deconvolution
  ([`scuttle::pooledSizeFactors()`](https://rdrr.io/pkg/scuttle/man/computePooledFactors.html)),
  with optional `clusters`.

## Examples

``` r
data(rnaseq_ath)
se <- rnaseq_ath[, rnaseq_ath$spike_in]
se <- add_size_factors(se, method = "spikein")
head(se$sizeFactor)
#> C2x_rep1 C2x_rep2 C2x_rep3 C2x_rep5 C4x_rep1 C4x_rep2 
#> 1.162437 1.521699 2.119623 2.951471 1.569345 1.159682 
```
