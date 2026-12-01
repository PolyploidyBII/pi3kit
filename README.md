
# pi3kit <img src="man/figures/logo.png" align="right" height="139" alt="pi3kit logo" />

**pi3kit** is a workflow package that serves as the analysis toolkit of
the PI3 consortium (Polyploidy Integration & Innovation Institute),
whose main goal is to study the molecular consequences of polyploidy
across scales (transcriptomics, proteomics, metabolomics) and species.
The package includes functions that are reused across PI3 projects,
following Bioconductor guidelines and data structures
([SummarizedExperiment](https://bioconductor.org/packages/SummarizedExperiment),
[QFeatures](https://bioconductor.org/packages/QFeatures)).

## Installation

pi3kit is an internal package, available from GitHub:

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("PolyploidyBII/pi3kit")
```

## Functionalities

- **Import** of MS data (DIA-NN, MS-DIAL, Compound Discoverer, SCIEX OS,
  Proteome Discoverer) into `SummarizedExperiment`/`QFeatures` objects.
- **Filtering and normalization**: group-wise filtering of missing
  values, reference-based median normalization (log-scale PQN), and
  library size vs spike-in (cell number) normalization of RNA-seq data.
- **Exploratory analyses**: PCA, variance partitioning, sample
  correlations, RLE plots.
- **limma sample weights**: checks of variance heterogeneity across
  ploidy levels and groups, and comparisons of weighting strategies by
  model fit and calibration of P-values under the null.
- **Differential abundance/expression** with limma and DESeq2, with a
  common tidy output, and **differential detection** tests.
- **Enrichment** (ORA, GSEA, fry), **metabolomics** helpers (from
  features to compounds), and **plots**.

Functional annotation for PI3 model species is available in the
companion data package [pi3db](https://github.com/PolyploidyBII/pi3db).
