# Example RNA-seq data: transcriptome of A. thaliana polyploids

Gene-level counts (3' tag RNA-seq; salmon quantification summarized to
genes with tximeta) of *Arabidopsis thaliana* from two genotypes (C and
E) at different ploidy levels, including ERCC spike-in controls. The
colData column `spike_in` indicates samples with reliable spike-ins.

## Usage

``` r
data(rnaseq_ath)
```

## Format

A `SummarizedExperiment` object with assay `counts` (genes and ERCC
spike-ins x samples) and colData columns genotype, ploidy,
genotype_ploidy, and spike_in.

## Source

PI3 consortium (TranscriptomicsTraining project; Zenodo record
22938731). See
`system.file("scripts", "make-data.R", package = "pi3kit")`.

## Examples

``` r
data(rnaseq_ath)
rnaseq_ath
#> class: SummarizedExperiment 
#> dim: 24808 25 
#> metadata(0):
#> assays(1): counts
#> rownames(24808): AT1G01010 AT1G01020 ... ERCC-00170 ERCC-00171
#> rowData names(0):
#> colnames(25): C2x_rep1 C2x_rep2 ... E4x_rep4 E4x_rep5
#> colData names(4): genotype ploidy genotype_ploidy spike_in
```
