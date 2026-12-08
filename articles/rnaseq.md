# RNA-seq analyses with pi3kit

## Introduction

This vignette shows the PI3 workflow for RNA-seq data analysis. Starting
with matrices of raw read counts per gene, we will demonstrate how to
perform normalization by transcriptome size (using size factors computed
from library sizes), and by cell volume (with size factors from spike-in
controls), exploratory analyses, differential expression with
*[DESeq2](https://bioconductor.org/packages/3.22/DESeq2)*, and
functional enrichment.

``` r

library(pi3kit)
library(DESeq2)
library(ggplot2)
```

## Getting to know the example data

The `rnaseq_ath` data set contains gene-level counts (3’ tag RNA-seq,
quantified with *salmon* and summarized to genes with
*[tximeta](https://bioconductor.org/packages/3.22/tximeta)*) of two *A.
thaliana* genotypes (C and E) at different ploidy levels, including ERCC
spike-in controls.

``` r

# Load the example data set (SummarizedExperiment)
data(rnaseq_ath)

# Take a look the object's dimensions and sample metadata
rnaseq_ath
#> class: SummarizedExperiment 
#> dim: 24808 25 
#> metadata(0):
#> assays(1): counts
#> rownames(24808): AT1G01010 AT1G01020 ... ERCC-00170 ERCC-00171
#> rowData names(0):
#> colnames(25): C2x_rep1 C2x_rep2 ... E4x_rep4 E4x_rep5
#> colData names(4): genotype ploidy genotype_ploidy spike_in
colData(rnaseq_ath)
#> DataFrame with 25 rows and 4 columns
#>          genotype   ploidy genotype_ploidy  spike_in
#>          <factor> <factor>        <factor> <logical>
#> C2x_rep1        C       2x             C2x      TRUE
#> C2x_rep2        C       2x             C2x      TRUE
#> C2x_rep3        C       2x             C2x      TRUE
#> C2x_rep4        C       2x             C2x     FALSE
#> C2x_rep5        C       2x             C2x      TRUE
#> ...           ...      ...             ...       ...
#> E4x_rep1        E       4x             E4x      TRUE
#> E4x_rep2        E       4x             E4x      TRUE
#> E4x_rep3        E       4x             E4x      TRUE
#> E4x_rep4        E       4x             E4x      TRUE
#> E4x_rep5        E       4x             E4x     FALSE
```

As you can see in the show method of the `SummarizedExperiment` class,
the example data contains a gene expression count matrix with \>24,000
genes and 25 samples. The `spike_in` column indicates samples with
reliable spike-ins.

## Normalization: library size and cell volume

Polyploid cells usually have more transcripts per cell. Normalization by
library size (e.g., DESeq2’s median-of-ratios method) assumes that all
samples have the same total amount of RNA, so it removes these
differences, and fold changes describe changes in the *composition* of
transcriptomes. Normalization with spike-in controls, added in
proportion to the number of cells, keeps differences in transcriptome
size, and fold changes describe changes *per cell*.

In PI3, data are analyzed with both approaches, in two separate
`SummarizedExperiment` objects (spike-ins do not always work for all
samples, so the spike-in data set usually has fewer samples). When
normalizing data by library size, size factors are estimated using
DESeq2’s median of ratios method; by cell volume, size factors are
estimated from the abundances of spike-in controls. In both cases, the
estimated size factors are added to the colData variable `sizeFactor`.

The function
[`split_rnaseq_normalizations()`](https://polyploidybii.github.io/pi3kit/reference/split_rnaseq_normalizations.md)
creates two `SummarizedExperiment` with data normalized by the two
aforementioned approaches. Features describing spike-in controls are
identified based on patterns in their IDs (typically IDs starting with
‘ERCC’, as is the case here).

``` r

# Create two `SummarizedExperiment` objects with data normalized with each method
se_list <- split_rnaseq_normalizations(
    rnaseq_ath, spikein_col = "spike_in", spikein_pattern = "^ERCC"
)
se_list
#> List of length 2
#> names(2): libsize spikein

# Check the colData of each object
lapply(se_list, colData)
#> $libsize
#> DataFrame with 25 rows and 5 columns
#>          genotype   ploidy genotype_ploidy  spike_in sizeFactor
#>          <factor> <factor>        <factor> <logical>  <numeric>
#> C2x_rep1        C       2x             C2x      TRUE   0.953897
#> C2x_rep2        C       2x             C2x      TRUE   1.167323
#> C2x_rep3        C       2x             C2x      TRUE   0.903449
#> C2x_rep4        C       2x             C2x     FALSE   0.305004
#> C2x_rep5        C       2x             C2x      TRUE   0.839966
#> ...           ...      ...             ...       ...        ...
#> E4x_rep1        E       4x             E4x      TRUE   1.306069
#> E4x_rep2        E       4x             E4x      TRUE   1.031768
#> E4x_rep3        E       4x             E4x      TRUE   1.065446
#> E4x_rep4        E       4x             E4x      TRUE   0.980296
#> E4x_rep5        E       4x             E4x     FALSE   1.109954
#> 
#> $spikein
#> DataFrame with 21 rows and 5 columns
#>          genotype   ploidy genotype_ploidy  spike_in sizeFactor
#>          <factor> <factor>        <factor> <logical>  <numeric>
#> C2x_rep1        C       2x             C2x      TRUE    1.16244
#> C2x_rep2        C       2x             C2x      TRUE    1.52170
#> C2x_rep3        C       2x             C2x      TRUE    2.11962
#> C2x_rep5        C       2x             C2x      TRUE    2.95147
#> C4x_rep1        C       4x             C4x      TRUE    1.56935
#> ...           ...      ...             ...       ...        ...
#> E2x_rep5        E       2x             E2x      TRUE   1.225778
#> E4x_rep1        E       4x             E4x      TRUE   0.731247
#> E4x_rep2        E       4x             E4x      TRUE   0.759366
#> E4x_rep3        E       4x             E4x      TRUE   0.671350
#> E4x_rep4        E       4x             E4x      TRUE   1.036524
```

Optionally, we can visualize what the estimated size factors look like
for each normalization approach.

``` r

# Create a long data frame with size factors per sample x ploidy x technique
sf <- do.call(rbind, lapply(names(se_list), function(x) {
    data.frame(
        normalization = x, sample = colnames(se_list[[x]]),
        ploidy = se_list[[x]]$ploidy,
        sizeFactor = se_list[[x]]$sizeFactor
    )
}))
head(sf)
#>          normalization   sample ploidy sizeFactor
#> C2x_rep1       libsize C2x_rep1     2x  0.9538973
#> C2x_rep2       libsize C2x_rep2     2x  1.1673234
#> C2x_rep3       libsize C2x_rep3     2x  0.9034488
#> C2x_rep4       libsize C2x_rep4     2x  0.3050038
#> C2x_rep5       libsize C2x_rep5     2x  0.8399660
#> C4x_rep1       libsize C4x_rep1     4x  1.1532295

# Visualize distributions
ggplot(sf, aes(x = ploidy, y = sizeFactor)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.1) +
    facet_wrap(~ normalization, scales = "free_y") +
    theme_classic()
```

![](rnaseq_files/figure-html/size_factors-1.png)

We can then use the function
[`filter_low_counts()`](https://polyploidybii.github.io/pi3kit/reference/filter_low_counts.md)
to remove genes with low counts in both objects (here, genes with counts
\<1 in more than half of the samples):

``` r

# Filter out genes with less than 1 count in more than 50% of the samples
se_list <- lapply(se_list, filter_low_counts, min_count = 1, min_prop = 0.5)

se_list
#> $libsize
#> class: SummarizedExperiment 
#> dim: 19804 25 
#> metadata(0):
#> assays(1): counts
#> rownames(19804): AT1G01010 AT1G01020 ... ATMG01380 ATMG01390
#> rowData names(0):
#> colnames(25): C2x_rep1 C2x_rep2 ... E4x_rep4 E4x_rep5
#> colData names(5): genotype ploidy genotype_ploidy spike_in sizeFactor
#> 
#> $spikein
#> class: SummarizedExperiment 
#> dim: 19821 21 
#> metadata(0):
#> assays(1): counts
#> rownames(19821): AT1G01010 AT1G01020 ... ATMG01380 ATMG01390
#> rowData names(0):
#> colnames(21): C2x_rep1 C2x_rep2 ... E4x_rep3 E4x_rep4
#> colData names(5): genotype ploidy genotype_ploidy spike_in sizeFactor
```

Filtering resulted in the removal of \>4,000 genes.

## Exploratory analyses

PCA is performed on variance-stabilized data, using the 10% most
variable genes.

``` r

vsd <- lapply(se_list, function(x) {
    vst(DESeqDataSet(x, design = ~ genotype_ploidy), blind = TRUE)
})

plot_pca(vsd$libsize, color_by = "ploidy", shape_by = "genotype",
         ntop = 0.1, title = "Library size")
```

![](rnaseq_files/figure-html/pca-1.png)

``` r


plot_pca(vsd$spikein, color_by = "ploidy", shape_by = "genotype",
         ntop = 0.1, title = "Spike-in")
```

![](rnaseq_files/figure-html/pca-2.png)

## Differential expression

Contrasts can be defined in two ways: (i) by specifying levels of a
`colData` variable to be compared (syntax: `test - ref`), or (ii) by
using the function
[`ploidy_contrast()`](https://polyploidybii.github.io/pi3kit/reference/ploidy_contrast.md)
to compare all higher-ploidy samples with all lower-ploidy samples by
pooling across genotypes.

Let’s start with the easiest approach, comparing levels of the
`genotype_ploidy` variable:

``` r

# Check available `colData` variables
colData(se_list$libsize)
#> DataFrame with 25 rows and 5 columns
#>          genotype   ploidy genotype_ploidy  spike_in sizeFactor
#>          <factor> <factor>        <factor> <logical>  <numeric>
#> C2x_rep1        C       2x             C2x      TRUE   0.953897
#> C2x_rep2        C       2x             C2x      TRUE   1.167323
#> C2x_rep3        C       2x             C2x      TRUE   0.903449
#> C2x_rep4        C       2x             C2x     FALSE   0.305004
#> C2x_rep5        C       2x             C2x      TRUE   0.839966
#> ...           ...      ...             ...       ...        ...
#> E4x_rep1        E       4x             E4x      TRUE   1.306069
#> E4x_rep2        E       4x             E4x      TRUE   1.031768
#> E4x_rep3        E       4x             E4x      TRUE   1.065446
#> E4x_rep4        E       4x             E4x      TRUE   0.980296
#> E4x_rep5        E       4x             E4x     FALSE   1.109954

# Defining test and reference levels based on `genotype_ploidy`
cons1 <- c(
    "C4x vs C2x" = "C4x - C2x",
    "C8x vs C2x" = "C8x - C2x",
    "E4x vs E2x" = "E4x - E2x"
)
cons1
#>  C4x vs C2x  C8x vs C2x  E4x vs E2x 
#> "C4x - C2x" "C8x - C2x" "E4x - E2x"
```

Now, what if we wanted to compare all tetraploids against all diploids,
regardless of their genotypes? In that case, we could in principle do
the same we’ve done above, but comparing levels of the `ploidy`
variable. However, since we’d be using two different colData variables
(i.e., `genotype_ploidy` and `ploidy`), we’d have to fit DE tests
separately, which is not so convenient. If we want to use the same
variable (`genotype_ploidy`) for both types of comparisons, we can use
[`ploidy_contrast()`](https://polyploidybii.github.io/pi3kit/reference/ploidy_contrast.md)
to pool across genotypes as follows:

``` r

# Get contrast between ploidy levels, averaged over groups; 4x vs 2x
cons2 <- ploidy_contrast(
    se_list$libsize, 
    test = "4x", ref = "2x",
    group_col = "genotype_ploidy", 
    ploidy_col = "ploidy",
    name = "4x vs 2x"
)

cons2
#>                                    4x vs 2x 
#> "(`C4x` + `E4x`) / 2 - (`C2x` + `E2x`) / 2"
```

What
[`ploidy_contrast()`](https://polyploidybii.github.io/pi3kit/reference/ploidy_contrast.md)
does is translate your design choice into a syntax the model can
understand. If you’re well-versed with linear models and can do it
yourself, you don’t need this function. Let’s keep the two sets of
contrasts into a single object.

``` r

cons <- c(cons1, cons2)
cons
#>                                  C4x vs C2x 
#>                                 "C4x - C2x" 
#>                                  C8x vs C2x 
#>                                 "C8x - C2x" 
#>                                  E4x vs E2x 
#>                                 "E4x - E2x" 
#>                                    4x vs 2x 
#> "(`C4x` + `E4x`) / 2 - (`C2x` + `E2x`) / 2"
```

Once we have the contrasts, we can use
[`fit_deseq2()`](https://polyploidybii.github.io/pi3kit/reference/fit_deseq2.md)
to fit DESeq2 models with one mean per group, using the size factors
stored in each object for normalization, and obtain a tidy data frame
with gene-wise DE statistics:

``` r

# Fit DE tests with DESeq2
de_stats <- lapply(
    se_list, fit_deseq2, contrasts = cons, group_col = "genotype_ploidy"
)
lapply(de_stats, head)
#> $libsize
#>     feature   contrast       logFC  AveExpr       stat       pval      padj
#> 1 AT1G01010 C4x vs C2x -0.12995168 4.637845 -0.3108355 0.75592567 0.9399183
#> 2 AT1G01020 C4x vs C2x  0.62484822 4.875300  1.7570404 0.07891092 0.4601244
#> 3 AT1G01030 C4x vs C2x  0.26803030 3.155878  0.5627495 0.57360549 0.8741298
#> 4 AT1G01040 C4x vs C2x  0.01716095 7.088823  0.1014546 0.91918963 0.9814620
#> 5 AT1G01050 C4x vs C2x  0.11037167 9.268965  0.7455962 0.45591137 0.8231922
#> 6 AT1G01060 C4x vs C2x  2.09574427 2.267533  1.8420384 0.06546954 0.4269883
#>     baseMean regulation regulation_fc  da_class
#> 1  23.896050  Unchanged     Unchanged Unchanged
#> 2  28.350229  Unchanged     Unchanged Unchanged
#> 3   7.912798  Unchanged     Unchanged Unchanged
#> 4 135.128300  Unchanged     Unchanged Unchanged
#> 5 615.930931  Unchanged     Unchanged Unchanged
#> 6   3.814992  Unchanged     Unchanged Unchanged
#> 
#> $spikein
#>     feature   contrast     logFC  AveExpr     stat        pval       padj
#> 1 AT1G01010 C4x vs C2x 0.9410825 5.117681 1.479363 0.139043439 0.17222227
#> 2 AT1G01020 C4x vs C2x 1.6924619 5.206729 2.585346 0.009728129 0.03681609
#> 3 AT1G01030 C4x vs C2x 1.3861089 3.380886 2.031926 0.042161140 0.07135688
#> 4 AT1G01040 C4x vs C2x 1.2306469 7.391373 2.476885 0.013253443 0.04069216
#> 5 AT1G01050 C4x vs C2x 1.1121799 9.570829 2.485427 0.012939611 0.04048221
#> 6 AT1G01060 C4x vs C2x 3.7176412 2.647297 2.792211 0.005234919         NA
#>     baseMean regulation regulation_fc    da_class
#> 1  33.719669  Unchanged     Unchanged   Unchanged
#> 2  35.930199         Up            Up Up (P + FC)
#> 3   9.417129  Unchanged     Unchanged   Unchanged
#> 4 166.890043         Up            Up Up (P + FC)
#> 5 759.512967         Up            Up Up (P + FC)
#> 6   5.264923  Unchanged     Unchanged   Unchanged

# Combine lists into a single data frame
de_stats <- do.call(rbind, lapply(names(de_stats), function(x) {
    cbind(dataset = x, de_stats[[x]])
}))
head(de_stats)
#>   dataset   feature   contrast       logFC  AveExpr       stat       pval
#> 1 libsize AT1G01010 C4x vs C2x -0.12995168 4.637845 -0.3108355 0.75592567
#> 2 libsize AT1G01020 C4x vs C2x  0.62484822 4.875300  1.7570404 0.07891092
#> 3 libsize AT1G01030 C4x vs C2x  0.26803030 3.155878  0.5627495 0.57360549
#> 4 libsize AT1G01040 C4x vs C2x  0.01716095 7.088823  0.1014546 0.91918963
#> 5 libsize AT1G01050 C4x vs C2x  0.11037167 9.268965  0.7455962 0.45591137
#> 6 libsize AT1G01060 C4x vs C2x  2.09574427 2.267533  1.8420384 0.06546954
#>        padj   baseMean regulation regulation_fc  da_class
#> 1 0.9399183  23.896050  Unchanged     Unchanged Unchanged
#> 2 0.4601244  28.350229  Unchanged     Unchanged Unchanged
#> 3 0.8741298   7.912798  Unchanged     Unchanged Unchanged
#> 4 0.9814620 135.128300  Unchanged     Unchanged Unchanged
#> 5 0.8231922 615.930931  Unchanged     Unchanged Unchanged
#> 6 0.4269883   3.814992  Unchanged     Unchanged Unchanged
```

Once we have this data frame of gene-wise test stats and DE status, we
can count the number of DE genes per contrast with
[`count_da()`](https://polyploidybii.github.io/pi3kit/reference/count_da.md).

``` r

# Count number of DE genes per dataset and contrast
count_da(de_stats, by = c("dataset", "contrast"))
#>   dataset   contrast n_tested Up (P only) Up (P + FC) Down (P only)
#> 1 libsize C4x vs C2x    19757         247         238           231
#> 2 libsize C8x vs C2x    19757         125         118           215
#> 3 libsize E4x vs E2x    19757          25          25             5
#> 4 libsize   4x vs 2x    19757         199         179            82
#> 5 spikein C4x vs C2x    19751        7385        7385             9
#> 6 spikein C8x vs C2x    19751       16365       16365             7
#> 7 spikein E4x vs E2x    19751          39          39             3
#> 8 spikein   4x vs 2x    19751       13230       13230             6
#>   Down (P + FC)
#> 1           223
#> 2           184
#> 3             5
#> 4            63
#> 5             9
#> 6             7
#> 7             3
#> 8             6
```

We can also visualize DE genes in volcano plots and frequency barplots.

``` r

# Volcano plot
plot_volcano(de_stats, title = "Differential expression")
```

![](rnaseq_files/figure-html/de_plots-1.png)

``` r


# Barplot of DEG frequencies
plot_da_freq(de_stats)
```

![](rnaseq_files/figure-html/de_plots-2.png)

Genes that are differentially expressed in multiple contrasts can be
explored with UpSet plots:

``` r

plot_upset(
    de_stats[de_stats$dataset == "libsize", ],
    title = "Library size"
)
```

![](rnaseq_files/figure-html/upset-1.png)

## Functional enrichment

Functional enrichment can be tested with two approaches:

1.  **Overrepresentation analysis (ORA)**: tests whether a set of genes
    (e.g., up-regulated genes in contrast C4x vs C2x) is significantly
    overrepresented in genes from a particular pathway/biological
    process. Available in
    [`run_ora()`](https://polyploidybii.github.io/pi3kit/reference/run_ora.md).

2.  **Rank-based enrichment (or gene set enrichment analysis, GSEA)**:
    tests whether genes from a particular pathway/process are
    significantly concentrated at the top or bottom of a ranked list
    (typically ranked by test statistic). Available in
    [`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md).

Here, we will demonstrate how to perform GSEA with genes ranked by Wald
statistics, and using MapMan bins (in example data `ath_mapman`) as
functional annotation. Functional annotation must be passed as a set of
two data frames typically called `term-to-gene` (i.e.,
terms/pathways/processes in column 1, gene ID in column 2), and
`term-to-name` (i.e., terms/pathways/processes in column 1, pathway
names in column 2). Let’s have a look at an example.

``` r

# Load the example data with functional annotations
data(ath_mapman)
names(ath_mapman)
#> [1] "t2g" "t2n"
lapply(ath_mapman, head)
#> $t2g
#>       term      gene
#> 1       15 AT1G01030
#> 2     15.5 AT1G01030
#> 3   15.5.5 AT1G01030
#> 4 15.5.5.3 AT1G01030
#> 5       16 AT1G01040
#> 6     16.9 AT1G01040
#> 
#> $t2n
#>       term
#> 1       15
#> 2     15.5
#> 3   15.5.5
#> 4 15.5.5.3
#> 5       16
#> 6     16.9
#>                                                                                                                 name
#> 1                                                                                                   RNA biosynthesis
#> 2                                                                        RNA biosynthesis.transcriptional regulation
#> 3                                   RNA biosynthesis.transcriptional regulation.B3  transcription factor superfamily
#> 4 RNA biosynthesis.transcriptional regulation.B3  transcription factor superfamily.transcription factor (RAV/NGATHA)
#> 5                                                                                                     RNA processing
#> 6                                                                                      RNA processing.mRNA silencing
```

Next, let’s get rank-based enrichment stats with
[`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md)
for contrast ‘4x vs 2x’ (only one contrast for demonstration purposes).
[`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md)
takes the table of DE statistics, ranks genes by Wald statistics (column
`stat`), and runs GSEA for each group defined by the `by` columns. Here,
since we have results for two data sets, groups are defined by data set
and contrast.

``` r

# Extract contrast of interest
pooled <- de_stats[de_stats$contrast == "4x vs 2x", ]

# Run GSEA
gsea <- run_gsea(
    pooled, t2g = ath_mapman$t2g, t2n = ath_mapman$t2n,
    by = c("dataset", "contrast"), 
    min_size = 10, max_size = 500
)
head(gsea)
#>   dataset contrast   term
#> 1 libsize 4x vs 2x      1
#> 2 libsize 4x vs 2x    1.1
#> 3 libsize 4x vs 2x  1.1.1
#> 4 libsize 4x vs 2x   17.1
#> 5 libsize 4x vs 2x     22
#> 6 libsize 4x vs 2x 19.2.5
#>                                                             name size       NES
#> 1                                                 Photosynthesis  316 -3.709363
#> 2                            Photosynthesis.photophosphorylation  235 -3.766129
#> 3             Photosynthesis.photophosphorylation.photosystem II  111 -3.360621
#> 4                       Protein biosynthesis.ribosome biogenesis  330  2.489399
#> 5                                            Vesicle trafficking  483  2.307284
#> 6 Protein homeostasis.ubiquitin-proteasome system.26S proteasome   54  2.929579
#>           pval         padj
#> 1 1.078601e-69 8.822958e-67
#> 2 2.594718e-62 1.061239e-59
#> 3 5.756611e-29 1.569636e-26
#> 4 5.218663e-22 1.067216e-19
#> 5 1.691858e-21 2.767880e-19
#> 6 2.725337e-17 3.715543e-15
#>                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         core_features
#> 1                                                                                                                                                                                                                                                                                                                                                                                                                                                         AT3G04550/AT1G67090/AT4G37200/AT5G07020/AT1G32470/AT4G28025/AT3G26740/AT5G52110/AT5G51110/AT1G79870/AT4G14890/AT4G17600/AT2G47910/AT4G37925/AT5G58260/AT3G04790/AT2G42600/AT1G19150/AT5G01920/AT1G49380/AT5G38430/AT2G35370/AT1G59840/ATCG00270/AT1G70760/AT3G15095/AT1G42970/AT5G44650/ATCG00360/AT5G38420/ATCG01100/AT1G71500/AT2G35130/AT2G34860/AT5G43330/AT5G36120/AT3G14415/AT2G21330/AT3G55330/AT4G09350/AT3G14940/AT3G60750/AT4G19100/AT2G06520/AT5G20935/AT4G37930/AT3G16140/AT5G45040/AT3G01440/AT4G34190/AT5G52440/AT5G63060/AT1G45474/AT5G66190/AT1G68830/AT3G17930/AT1G29930/AT2G01590/AT1G11860/ATCG01070/AT1G14150/AT4G31040/AT1G08380/AT1G16720/AT3G12345/AT3G55800/AT3G47650/AT2G20890/AT5G66570/AT1G79040/ATCG01050/ATCG01090/AT4G23890/AT3G01500/AT3G61470/AT5G36790/AT1G73060/AT1G67740/AT2G21385/AT5G67030/AT1G80380/AT1G03130/AT2G05620/AT1G55670/AT5G28500/AT2G39730/AT3G15360/AT3G27690/AT4G04330/AT4G02530/AT1G52220/AT3G55250/AT5G43750/AT1G75690/AT1G32060/AT2G35120/AT5G52780/AT1G55370/AT2G05100/AT4G34830/AT5G52100/AT1G54780/AT5G12130/AT5G47110/AT1G29910/AT2G13360/AT5G39210/AT1G18730/AT5G23120/ATCG00480/AT2G20260/AT1G22700/AT1G15980/AT1G74730/ATCG00220/AT4G22890/ATCG00280/AT1G06680/AT4G38970/AT4G05180/AT2G34430/AT5G01530/AT1G52230/AT5G38410/ATCG00490/AT4G10340/AT1G54500/ATCG00530/ATCG01080/AT1G60950/AT4G31560/AT4G03280/AT3G16250/AT1G15820/ATCG00150/AT4G32260/AT3G50820/ATCG00720/AT3G54050/AT3G26710/AT1G29920/AT1G34000/AT1G32080/AT1G20340/AT5G21430/AT5G54270/ATCG00070/AT3G21055/AT3G48420/ATCG01040/AT1G61520/AT4G28750/AT4G01150/ATCG01060/AT5G08050/ATCG00700/AT3G52720/ATCG00520/AT1G56500/AT1G70410/AT1G55480/ATCG00300/AT2G34420/ATCG00080/AT2G30570/AT4G35250/AT5G02120/AT3G26650/AT4G12800/AT1G12900/AT1G30380/AT3G54890/ATCG00350/AT2G05070/AT5G64040/AT1G51400/ATCG00730/ATCG00550/AT4G21280/AT3G08940/AT1G08550/AT3G47470/ATCG00440/AT1G20020/ATCG00590/AT3G01480/AT4G04640/AT2G04039/AT2G46820/ATCG00580/AT1G31330/ATCG00510/ATCG01110/AT4G09650/ATCG00340/ATCG00680/ATCG00690/ATCG00710/ATCG00140/AT4G02770/ATCG00570/ATCG00540/ATCG00130/AT2G26500/ATCG00560/ATCG00470/ATCG01010/AT2G39470/AT4G21445/ATCG00020/ATCG00630/ATCG00120/ATCG00420/ATCG00430
#> 2                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             AT1G19150/AT5G01920/AT1G49380/AT1G59840/ATCG00270/AT1G70760/AT3G15095/AT5G44650/ATCG00360/ATCG01100/AT1G71500/AT2G35130/AT2G34860/AT5G36120/AT3G55330/AT4G09350/AT4G19100/AT2G06520/AT5G20935/AT3G16140/AT5G45040/AT3G01440/AT4G34190/AT5G52440/AT5G63060/AT1G45474/AT5G66190/AT1G68830/AT3G17930/AT1G29930/AT2G01590/ATCG01070/AT1G14150/AT4G31040/AT1G08380/AT1G16720/AT3G12345/AT2G20890/AT5G66570/AT1G79040/ATCG01050/ATCG01090/AT4G23890/AT3G61470/AT1G73060/AT1G67740/AT2G21385/AT5G67030/AT1G03130/AT2G05620/AT1G55670/AT3G15360/AT3G27690/AT4G02530/AT1G52220/AT3G55250/AT5G43750/AT1G75690/AT5G52780/AT1G55370/AT2G05100/AT5G52100/AT1G54780/AT5G12130/AT5G47110/AT1G29910/AT5G39210/AT1G18730/AT5G23120/ATCG00480/AT2G20260/AT1G22700/AT1G15980/AT1G74730/ATCG00220/AT4G22890/ATCG00280/AT1G06680/AT4G05180/AT2G34430/AT5G01530/AT1G52230/AT4G10340/AT1G54500/ATCG00530/ATCG01080/AT1G60950/AT4G31560/AT4G03280/AT3G16250/AT1G15820/ATCG00150/AT4G32260/AT3G50820/ATCG00720/AT3G26710/AT1G29920/AT1G34000/AT1G20340/AT5G21430/AT5G54270/ATCG00070/AT3G21055/ATCG01040/AT1G61520/AT4G28750/AT4G01150/ATCG01060/AT5G08050/ATCG00700/ATCG00520/AT1G56500/AT1G55480/ATCG00300/AT2G34420/ATCG00080/AT2G30570/AT4G35250/AT5G02120/AT4G12800/AT1G30380/AT3G54890/ATCG00350/AT2G05070/AT5G64040/AT1G51400/ATCG00730/ATCG00550/AT4G21280/AT3G08940/AT1G08550/AT3G47470/ATCG00440/AT1G20020/ATCG00590/AT3G01480/AT4G04640/AT2G04039/AT2G46820/ATCG00580/AT1G31330/ATCG00510/ATCG01110/AT4G09650/ATCG00340/ATCG00680/ATCG00690/ATCG00710/ATCG00140/AT4G02770/ATCG00570/ATCG00540/ATCG00130/AT2G26500/ATCG00560/ATCG00470/ATCG01010/AT2G39470/AT4G21445/ATCG00020/ATCG00630/ATCG00120/ATCG00420/ATCG00430
#> 3                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 AT3G15095/AT1G71500/AT3G55330/AT4G19100/AT2G06520/AT4G34190/AT5G52440/AT5G63060/AT1G68830/AT1G29930/AT4G31040/AT1G16720/AT3G12345/AT2G20890/AT5G66570/AT1G79040/AT1G73060/AT1G67740/AT5G67030/AT3G15360/AT3G27690/AT4G02530/AT1G52220/AT1G75690/AT5G52780/AT2G05100/AT1G54780/AT5G12130/AT5G47110/AT1G29910/AT5G23120/AT1G74730/ATCG00220/ATCG00280/AT1G06680/AT4G05180/AT2G34430/AT5G01530/AT4G10340/AT1G54500/ATCG00530/AT1G15820/AT3G50820/AT1G29920/AT1G34000/AT5G54270/ATCG00070/AT3G21055/AT4G01150/AT5G08050/ATCG00700/AT1G56500/AT1G55480/ATCG00300/AT2G34420/ATCG00080/AT2G30570/AT4G35250/AT5G02120/AT2G05070/AT1G51400/ATCG00550/AT4G21280/AT3G08940/AT1G08550/AT3G01480/AT2G46820/ATCG00580/ATCG00680/ATCG00690/ATCG00710/ATCG00570/ATCG00560/ATCG00020
#> 4 AT5G15550/AT1G58380/AT3G02190/AT1G63780/AT1G02870/AT5G15750/AT1G58684/AT5G48680/AT1G66580/AT1G29320/AT1G08410/AT5G20160/AT1G59359/AT1G52930/AT2G17250/AT1G33140/AT1G31660/AT1G67120/AT3G03920/AT5G06360/AT2G36930/AT1G27470/AT3G21540/AT5G04600/AT3G23620/AT4G02400/AT3G10530/AT3G04230/AT5G55920/AT3G52580/AT3G11940/AT1G33120/AT5G57280/AT1G15440/AT5G02450/AT4G34670/AT1G07770/AT1G74060/AT5G61770/AT2G17360/AT1G72320/AT5G16750/AT5G14520/AT3G06530/AT1G14320/AT1G18540/AT5G27120/AT5G11010/AT1G26880/AT1G09590/AT1G04480/AT3G60360/AT5G14050/AT4G09800/AT1G70180/AT1G09690/AT3G57150/AT3G46040/AT3G09680/AT3G28500/AT3G16810/AT3G55280/AT3G49180/AT1G67430/AT2G47110/AT5G35530/AT4G04940/AT1G43170/AT3G53740/AT2G27720/AT3G13230/AT1G72370/AT2G46230/AT1G15930/AT4G02230/AT3G12860/AT5G52470/AT2G40360/AT2G33370/AT5G27850/AT1G69620/AT1G48830/AT4G39200/AT4G29410/AT1G15250/AT1G18080/AT1G72440/AT2G27710/AT2G44120/AT4G16720/AT2G42740/AT4G27090/AT5G47700/AT2G36160/AT2G20490/AT1G56110/AT4G00100/AT1G69070/AT1G52300/AT5G41520/AT3G61110/AT2G47420/AT3G02560/AT3G18740/AT3G04840/AT3G55510/AT2G18220/AT4G28450/AT1G25260/AT3G14600/AT1G22780/AT2G36170/AT5G58420/AT2G24500/AT1G08360/AT1G77940/AT5G10360/AT2G41840/AT4G31700/AT3G55620/AT5G18380/AT1G17690/AT3G57490/AT2G47990/AT3G62870/AT5G20600/AT3G04920/AT3G52590/AT2G34480/AT3G13580/AT3G56340/AT5G67510/AT5G03850/AT3G09200/AT3G53870/AT4G25630/AT5G47930/AT4G31985/AT1G02780/AT2G37990/AT1G52980/AT2G18020/AT1G79150/AT2G04390/AT3G11250/AT3G10610/AT3G07170/AT1G50920/AT5G27700/AT3G24830/AT5G02870/AT5G15200/AT5G62300/AT3G28900/AT5G52650/AT1G57660/AT1G74050/AT3G58700/AT1G01100/AT1G58983/AT1G27400/AT1G23290/AT3G09500/AT5G23900/AT3G62250/AT5G38720/AT3G16080/AT2G44860/AT3G59540/AT2G37270/AT3G02080/AT2G19730/AT3G60770/AT2G37190/AT5G39740/AT2G47610/AT5G20290/AT3G07110/AT5G12220/AT2G01250/AT5G48760/AT3G56020/AT3G48930/AT5G60340/AT2G19740/AT3G53890/AT1G80750/AT2G21440/AT3G45030/AT3G06700/AT2G40205/AT4G18100/AT3G55750/AT3G49910/AT5G23740/AT3G09630/AT5G09510/AT1G03530/AT3G60245/AT3G06680/AT3G49010/AT3G09720/AT1G41880/AT5G56670/AT5G64140/AT2G21580/AT5G16130/AT5G66540/AT2G40510/AT1G04270/AT2G31610/AT4G12600/AT3G11510/AT3G22230/AT1G63980/AT4G10450/AT4G34555/AT1G63810/AT2G39460/AT3G04400/AT1G29970/AT4G14320/AT2G05220/AT2G03820/AT5G59850/AT1G48920/AT1G57860/AT1G48630/AT5G07090/AT5G28060/AT5G02610/AT3G07050/AT3G44010/AT4G15000/AT2G43460/AT2G25210/AT2G01640/AT5G45775/AT3G05590/AT1G34030/AT4G17390/AT2G40430/AT2G09990/AT3G11964/AT5G61170/AT1G29965/AT5G46430/AT4G05410/AT4G18730/AT3G05560/AT5G22440/AT5G04800/AT3G47370/AT4G29390/AT3G23390/AT5G57290/AT3G51800/AT4G30800
#> 5                                                                                                                         AT1G29330/AT5G64870/AT3G22290/AT3G24350/AT4G16144/AT1G51740/AT1G11890/AT1G13340/AT4G30260/AT1G20110/AT2G28650/AT3G11130/AT5G05987/AT1G15130/AT4G24840/AT5G11040/AT4G09560/AT2G33110/AT1G14010/AT4G23460/AT5G16300/AT1G30900/AT2G40380/AT1G21900/AT2G44610/AT2G34840/AT4G18430/AT5G46750/AT1G06210/AT4G39220/AT1G34220/AT5G59730/AT1G31780/AT3G60860/AT2G20120/AT3G10380/AT1G10290/AT3G07680/AT5G53570/AT4G29950/AT1G10630/AT5G25260/AT4G29440/AT3G05280/AT1G36050/AT1G26690/AT1G48790/AT1G79990/AT5G13260/AT2G07360/AT1G23900/AT3G44340/AT4G19003/AT3G59920/AT1G71270/AT2G01600/AT5G47480/AT2G19950/AT4G32640/AT5G05010/AT3G08530/AT2G37550/AT3G53710/AT1G72470/AT1G21170/AT5G47200/AT2G21390/AT3G56190/AT1G51160/AT2G23310/AT4G31490/AT1G13980/AT1G06400/AT1G21380/AT5G22780/AT5G50380/AT1G57620/AT1G14910/AT1G76850/AT1G18200/AT5G50550/AT5G11490/AT5G45130/AT4G32760/AT1G80500/AT2G17790/AT1G31730/AT3G11397/AT1G30630/AT1G05520/AT5G51430/AT1G04750/AT5G16880/AT1G05020/AT1G24460/AT2G01470/AT1G80910/AT5G57460/AT3G12070/AT3G09740/AT4G21560/AT4G34450/AT4G26750/AT2G18840/AT2G33120/AT1G10730/AT2G15310/AT4G00800/AT4G25070/AT1G77140/AT1G43890/AT1G61250/AT2G06530/AT1G62020/AT3G15980/AT1G56330/AT5G24710/AT1G69460/AT3G63460/AT2G47170/AT1G08400/AT5G66160/AT1G09180/AT2G47960/AT5G43670/AT3G62290/AT4G02195/AT5G13860/AT1G79910/AT4G32160/AT1G73430/AT1G15370/AT3G20290/AT2G14740/AT5G63640/AT1G59610/AT3G53120/AT3G18480/AT3G16270/AT5G61210/AT1G02130/AT4G09720/AT3G56450/AT1G76970/AT5G05760/AT3G51890/AT2G28390/AT5G54780/AT5G52580/AT1G67930/AT4G02030/AT3G22845/AT4G04910/AT1G28490/AT2G20930/AT1G23490/AT3G06540/AT4G32285/AT5G04920/AT2G36680/AT4G39890/AT3G47810/AT1G43130/AT4G14160/AT3G51050/AT4G32150/AT5G54310/AT1G71820/AT4G24550/AT2G25430/AT3G09910/AT1G25420/AT4G29160/AT4G18800/AT5G61010/AT5G12210/AT5G58030/AT4G11380/AT3G24890/AT1G03550/AT1G50950/AT3G50590/AT1G04260/AT1G22200/AT3G17900/AT2G30050/AT1G20760/AT3G17440/AT1G32050/AT1G52315/AT3G23660/AT1G60780/AT3G05000/AT5G59840/AT3G14090/AT5G45750/AT3G15060/AT5G65950/AT3G52850/AT1G71980/AT2G20760/AT4G24490/AT3G47700/AT5G01640/AT3G07100/AT2G05170/AT3G48860/AT4G38200/AT1G01960/AT5G22950/AT3G10640/AT3G54840/AT4G08520/AT5G54750/AT2G44100/AT3G03120/AT4G34660/AT1G16020/AT1G60070/AT4G27540/AT1G21630/AT4G27690/AT5G58060/AT4G17160/AT2G27900/AT1G75310/AT1G49040/AT5G16280/AT5G60860/AT5G11980/AT4G12770/AT4G39820/AT3G25040/AT1G16920/AT3G49350/AT3G27530/AT5G52270/AT2G38360/AT3G18820/AT3G02460/AT5G53530/AT4G19490/AT5G65270/AT4G17730/AT4G20110/AT1G16240
#> 6                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           AT4G19006/AT1G64520/AT1G29150/AT3G60820/AT2G20580/AT5G42790/AT1G13060/AT5G35590/AT5G66140/AT1G79210/AT4G14800/AT1G53750/AT3G11270/AT1G16470/AT3G26340/AT3G05530/AT5G20000/AT1G56450/AT5G23540/AT2G05840/AT4G31300/AT5G58290/AT3G51260/AT5G45620/AT1G20200/AT1G53850/AT1G21720/AT1G09100/AT5G40580/AT5G43010/AT1G77440/AT5G09900/AT2G26590/AT4G28470/AT5G05780/AT2G27020/AT2G32730/AT1G75990/AT3G14290/AT1G45000/AT3G27430/AT5G64760/AT4G29040/AT5G19990/AT4G24820/AT1G04810/AT4G38630/AT3G22110/AT3G22630

# (optional) Remove redundancy based on Jaccard similarity between gene sets
gsea_nr <- reduce_redundancy(gsea, ath_mapman$t2g, threshold = 0.7)
head(gsea_nr)
#>   dataset contrast   term
#> 1 libsize 4x vs 2x      1
#> 2 libsize 4x vs 2x  1.1.1
#> 3 libsize 4x vs 2x   17.1
#> 4 libsize 4x vs 2x     22
#> 5 libsize 4x vs 2x 19.2.5
#> 6 libsize 4x vs 2x  1.1.4
#>                                                             name size       NES
#> 1                                                 Photosynthesis  316 -3.709363
#> 2             Photosynthesis.photophosphorylation.photosystem II  111 -3.360621
#> 3                       Protein biosynthesis.ribosome biogenesis  330  2.489399
#> 4                                            Vesicle trafficking  483  2.307284
#> 5 Protein homeostasis.ubiquitin-proteasome system.26S proteasome   54  2.929579
#> 6              Photosynthesis.photophosphorylation.photosystem I   31 -2.918011
#>           pval         padj
#> 1 1.078601e-69 8.822958e-67
#> 2 5.756611e-29 1.569636e-26
#> 3 5.218663e-22 1.067216e-19
#> 4 1.691858e-21 2.767880e-19
#> 5 2.725337e-17 3.715543e-15
#> 6 7.129509e-14 8.331340e-12
#>                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         core_features
#> 1                                                                                                                                                                                                                                                                                                                                                                                                                                                         AT3G04550/AT1G67090/AT4G37200/AT5G07020/AT1G32470/AT4G28025/AT3G26740/AT5G52110/AT5G51110/AT1G79870/AT4G14890/AT4G17600/AT2G47910/AT4G37925/AT5G58260/AT3G04790/AT2G42600/AT1G19150/AT5G01920/AT1G49380/AT5G38430/AT2G35370/AT1G59840/ATCG00270/AT1G70760/AT3G15095/AT1G42970/AT5G44650/ATCG00360/AT5G38420/ATCG01100/AT1G71500/AT2G35130/AT2G34860/AT5G43330/AT5G36120/AT3G14415/AT2G21330/AT3G55330/AT4G09350/AT3G14940/AT3G60750/AT4G19100/AT2G06520/AT5G20935/AT4G37930/AT3G16140/AT5G45040/AT3G01440/AT4G34190/AT5G52440/AT5G63060/AT1G45474/AT5G66190/AT1G68830/AT3G17930/AT1G29930/AT2G01590/AT1G11860/ATCG01070/AT1G14150/AT4G31040/AT1G08380/AT1G16720/AT3G12345/AT3G55800/AT3G47650/AT2G20890/AT5G66570/AT1G79040/ATCG01050/ATCG01090/AT4G23890/AT3G01500/AT3G61470/AT5G36790/AT1G73060/AT1G67740/AT2G21385/AT5G67030/AT1G80380/AT1G03130/AT2G05620/AT1G55670/AT5G28500/AT2G39730/AT3G15360/AT3G27690/AT4G04330/AT4G02530/AT1G52220/AT3G55250/AT5G43750/AT1G75690/AT1G32060/AT2G35120/AT5G52780/AT1G55370/AT2G05100/AT4G34830/AT5G52100/AT1G54780/AT5G12130/AT5G47110/AT1G29910/AT2G13360/AT5G39210/AT1G18730/AT5G23120/ATCG00480/AT2G20260/AT1G22700/AT1G15980/AT1G74730/ATCG00220/AT4G22890/ATCG00280/AT1G06680/AT4G38970/AT4G05180/AT2G34430/AT5G01530/AT1G52230/AT5G38410/ATCG00490/AT4G10340/AT1G54500/ATCG00530/ATCG01080/AT1G60950/AT4G31560/AT4G03280/AT3G16250/AT1G15820/ATCG00150/AT4G32260/AT3G50820/ATCG00720/AT3G54050/AT3G26710/AT1G29920/AT1G34000/AT1G32080/AT1G20340/AT5G21430/AT5G54270/ATCG00070/AT3G21055/AT3G48420/ATCG01040/AT1G61520/AT4G28750/AT4G01150/ATCG01060/AT5G08050/ATCG00700/AT3G52720/ATCG00520/AT1G56500/AT1G70410/AT1G55480/ATCG00300/AT2G34420/ATCG00080/AT2G30570/AT4G35250/AT5G02120/AT3G26650/AT4G12800/AT1G12900/AT1G30380/AT3G54890/ATCG00350/AT2G05070/AT5G64040/AT1G51400/ATCG00730/ATCG00550/AT4G21280/AT3G08940/AT1G08550/AT3G47470/ATCG00440/AT1G20020/ATCG00590/AT3G01480/AT4G04640/AT2G04039/AT2G46820/ATCG00580/AT1G31330/ATCG00510/ATCG01110/AT4G09650/ATCG00340/ATCG00680/ATCG00690/ATCG00710/ATCG00140/AT4G02770/ATCG00570/ATCG00540/ATCG00130/AT2G26500/ATCG00560/ATCG00470/ATCG01010/AT2G39470/AT4G21445/ATCG00020/ATCG00630/ATCG00120/ATCG00420/ATCG00430
#> 2                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 AT3G15095/AT1G71500/AT3G55330/AT4G19100/AT2G06520/AT4G34190/AT5G52440/AT5G63060/AT1G68830/AT1G29930/AT4G31040/AT1G16720/AT3G12345/AT2G20890/AT5G66570/AT1G79040/AT1G73060/AT1G67740/AT5G67030/AT3G15360/AT3G27690/AT4G02530/AT1G52220/AT1G75690/AT5G52780/AT2G05100/AT1G54780/AT5G12130/AT5G47110/AT1G29910/AT5G23120/AT1G74730/ATCG00220/ATCG00280/AT1G06680/AT4G05180/AT2G34430/AT5G01530/AT4G10340/AT1G54500/ATCG00530/AT1G15820/AT3G50820/AT1G29920/AT1G34000/AT5G54270/ATCG00070/AT3G21055/AT4G01150/AT5G08050/ATCG00700/AT1G56500/AT1G55480/ATCG00300/AT2G34420/ATCG00080/AT2G30570/AT4G35250/AT5G02120/AT2G05070/AT1G51400/ATCG00550/AT4G21280/AT3G08940/AT1G08550/AT3G01480/AT2G46820/ATCG00580/ATCG00680/ATCG00690/ATCG00710/ATCG00570/ATCG00560/ATCG00020
#> 3 AT5G15550/AT1G58380/AT3G02190/AT1G63780/AT1G02870/AT5G15750/AT1G58684/AT5G48680/AT1G66580/AT1G29320/AT1G08410/AT5G20160/AT1G59359/AT1G52930/AT2G17250/AT1G33140/AT1G31660/AT1G67120/AT3G03920/AT5G06360/AT2G36930/AT1G27470/AT3G21540/AT5G04600/AT3G23620/AT4G02400/AT3G10530/AT3G04230/AT5G55920/AT3G52580/AT3G11940/AT1G33120/AT5G57280/AT1G15440/AT5G02450/AT4G34670/AT1G07770/AT1G74060/AT5G61770/AT2G17360/AT1G72320/AT5G16750/AT5G14520/AT3G06530/AT1G14320/AT1G18540/AT5G27120/AT5G11010/AT1G26880/AT1G09590/AT1G04480/AT3G60360/AT5G14050/AT4G09800/AT1G70180/AT1G09690/AT3G57150/AT3G46040/AT3G09680/AT3G28500/AT3G16810/AT3G55280/AT3G49180/AT1G67430/AT2G47110/AT5G35530/AT4G04940/AT1G43170/AT3G53740/AT2G27720/AT3G13230/AT1G72370/AT2G46230/AT1G15930/AT4G02230/AT3G12860/AT5G52470/AT2G40360/AT2G33370/AT5G27850/AT1G69620/AT1G48830/AT4G39200/AT4G29410/AT1G15250/AT1G18080/AT1G72440/AT2G27710/AT2G44120/AT4G16720/AT2G42740/AT4G27090/AT5G47700/AT2G36160/AT2G20490/AT1G56110/AT4G00100/AT1G69070/AT1G52300/AT5G41520/AT3G61110/AT2G47420/AT3G02560/AT3G18740/AT3G04840/AT3G55510/AT2G18220/AT4G28450/AT1G25260/AT3G14600/AT1G22780/AT2G36170/AT5G58420/AT2G24500/AT1G08360/AT1G77940/AT5G10360/AT2G41840/AT4G31700/AT3G55620/AT5G18380/AT1G17690/AT3G57490/AT2G47990/AT3G62870/AT5G20600/AT3G04920/AT3G52590/AT2G34480/AT3G13580/AT3G56340/AT5G67510/AT5G03850/AT3G09200/AT3G53870/AT4G25630/AT5G47930/AT4G31985/AT1G02780/AT2G37990/AT1G52980/AT2G18020/AT1G79150/AT2G04390/AT3G11250/AT3G10610/AT3G07170/AT1G50920/AT5G27700/AT3G24830/AT5G02870/AT5G15200/AT5G62300/AT3G28900/AT5G52650/AT1G57660/AT1G74050/AT3G58700/AT1G01100/AT1G58983/AT1G27400/AT1G23290/AT3G09500/AT5G23900/AT3G62250/AT5G38720/AT3G16080/AT2G44860/AT3G59540/AT2G37270/AT3G02080/AT2G19730/AT3G60770/AT2G37190/AT5G39740/AT2G47610/AT5G20290/AT3G07110/AT5G12220/AT2G01250/AT5G48760/AT3G56020/AT3G48930/AT5G60340/AT2G19740/AT3G53890/AT1G80750/AT2G21440/AT3G45030/AT3G06700/AT2G40205/AT4G18100/AT3G55750/AT3G49910/AT5G23740/AT3G09630/AT5G09510/AT1G03530/AT3G60245/AT3G06680/AT3G49010/AT3G09720/AT1G41880/AT5G56670/AT5G64140/AT2G21580/AT5G16130/AT5G66540/AT2G40510/AT1G04270/AT2G31610/AT4G12600/AT3G11510/AT3G22230/AT1G63980/AT4G10450/AT4G34555/AT1G63810/AT2G39460/AT3G04400/AT1G29970/AT4G14320/AT2G05220/AT2G03820/AT5G59850/AT1G48920/AT1G57860/AT1G48630/AT5G07090/AT5G28060/AT5G02610/AT3G07050/AT3G44010/AT4G15000/AT2G43460/AT2G25210/AT2G01640/AT5G45775/AT3G05590/AT1G34030/AT4G17390/AT2G40430/AT2G09990/AT3G11964/AT5G61170/AT1G29965/AT5G46430/AT4G05410/AT4G18730/AT3G05560/AT5G22440/AT5G04800/AT3G47370/AT4G29390/AT3G23390/AT5G57290/AT3G51800/AT4G30800
#> 4                                                                                                                         AT1G29330/AT5G64870/AT3G22290/AT3G24350/AT4G16144/AT1G51740/AT1G11890/AT1G13340/AT4G30260/AT1G20110/AT2G28650/AT3G11130/AT5G05987/AT1G15130/AT4G24840/AT5G11040/AT4G09560/AT2G33110/AT1G14010/AT4G23460/AT5G16300/AT1G30900/AT2G40380/AT1G21900/AT2G44610/AT2G34840/AT4G18430/AT5G46750/AT1G06210/AT4G39220/AT1G34220/AT5G59730/AT1G31780/AT3G60860/AT2G20120/AT3G10380/AT1G10290/AT3G07680/AT5G53570/AT4G29950/AT1G10630/AT5G25260/AT4G29440/AT3G05280/AT1G36050/AT1G26690/AT1G48790/AT1G79990/AT5G13260/AT2G07360/AT1G23900/AT3G44340/AT4G19003/AT3G59920/AT1G71270/AT2G01600/AT5G47480/AT2G19950/AT4G32640/AT5G05010/AT3G08530/AT2G37550/AT3G53710/AT1G72470/AT1G21170/AT5G47200/AT2G21390/AT3G56190/AT1G51160/AT2G23310/AT4G31490/AT1G13980/AT1G06400/AT1G21380/AT5G22780/AT5G50380/AT1G57620/AT1G14910/AT1G76850/AT1G18200/AT5G50550/AT5G11490/AT5G45130/AT4G32760/AT1G80500/AT2G17790/AT1G31730/AT3G11397/AT1G30630/AT1G05520/AT5G51430/AT1G04750/AT5G16880/AT1G05020/AT1G24460/AT2G01470/AT1G80910/AT5G57460/AT3G12070/AT3G09740/AT4G21560/AT4G34450/AT4G26750/AT2G18840/AT2G33120/AT1G10730/AT2G15310/AT4G00800/AT4G25070/AT1G77140/AT1G43890/AT1G61250/AT2G06530/AT1G62020/AT3G15980/AT1G56330/AT5G24710/AT1G69460/AT3G63460/AT2G47170/AT1G08400/AT5G66160/AT1G09180/AT2G47960/AT5G43670/AT3G62290/AT4G02195/AT5G13860/AT1G79910/AT4G32160/AT1G73430/AT1G15370/AT3G20290/AT2G14740/AT5G63640/AT1G59610/AT3G53120/AT3G18480/AT3G16270/AT5G61210/AT1G02130/AT4G09720/AT3G56450/AT1G76970/AT5G05760/AT3G51890/AT2G28390/AT5G54780/AT5G52580/AT1G67930/AT4G02030/AT3G22845/AT4G04910/AT1G28490/AT2G20930/AT1G23490/AT3G06540/AT4G32285/AT5G04920/AT2G36680/AT4G39890/AT3G47810/AT1G43130/AT4G14160/AT3G51050/AT4G32150/AT5G54310/AT1G71820/AT4G24550/AT2G25430/AT3G09910/AT1G25420/AT4G29160/AT4G18800/AT5G61010/AT5G12210/AT5G58030/AT4G11380/AT3G24890/AT1G03550/AT1G50950/AT3G50590/AT1G04260/AT1G22200/AT3G17900/AT2G30050/AT1G20760/AT3G17440/AT1G32050/AT1G52315/AT3G23660/AT1G60780/AT3G05000/AT5G59840/AT3G14090/AT5G45750/AT3G15060/AT5G65950/AT3G52850/AT1G71980/AT2G20760/AT4G24490/AT3G47700/AT5G01640/AT3G07100/AT2G05170/AT3G48860/AT4G38200/AT1G01960/AT5G22950/AT3G10640/AT3G54840/AT4G08520/AT5G54750/AT2G44100/AT3G03120/AT4G34660/AT1G16020/AT1G60070/AT4G27540/AT1G21630/AT4G27690/AT5G58060/AT4G17160/AT2G27900/AT1G75310/AT1G49040/AT5G16280/AT5G60860/AT5G11980/AT4G12770/AT4G39820/AT3G25040/AT1G16920/AT3G49350/AT3G27530/AT5G52270/AT2G38360/AT3G18820/AT3G02460/AT5G53530/AT4G19490/AT5G65270/AT4G17730/AT4G20110/AT1G16240
#> 5                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           AT4G19006/AT1G64520/AT1G29150/AT3G60820/AT2G20580/AT5G42790/AT1G13060/AT5G35590/AT5G66140/AT1G79210/AT4G14800/AT1G53750/AT3G11270/AT1G16470/AT3G26340/AT3G05530/AT5G20000/AT1G56450/AT5G23540/AT2G05840/AT4G31300/AT5G58290/AT3G51260/AT5G45620/AT1G20200/AT1G53850/AT1G21720/AT1G09100/AT5G40580/AT5G43010/AT1G77440/AT5G09900/AT2G26590/AT4G28470/AT5G05780/AT2G27020/AT2G32730/AT1G75990/AT3G14290/AT1G45000/AT3G27430/AT5G64760/AT4G29040/AT5G19990/AT4G24820/AT1G04810/AT4G38630/AT3G22110/AT3G22630
#> 6                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   AT1G19150/AT5G44650/ATCG00360/AT2G34860/AT3G16140/AT1G45474/AT1G08380/AT3G61470/AT1G03130/AT1G55670/AT3G55250/AT2G20260/AT1G22700/AT1G52230/AT1G61520/AT4G28750/ATCG01060/ATCG00520/AT4G12800/AT1G30380/AT3G54890/ATCG00350/AT5G64040/AT3G47470/AT1G31330/ATCG00510/ATCG00340/AT4G02770/ATCG00630
```

We can then use
[`plot_nes()`](https://polyploidybii.github.io/pi3kit/reference/plot_nes.md)
to visualize the top N terms in a heatmap, with cells colored by NES and
symbols indicating adjusted P-values. Note, however, that this type of
plot (including enrichment barplots) only shows the first few of
typically hundreds of terms, so it’s a biased view of what pathways
change.

``` r

plot_nes(gsea, top_n = 25)
```

![](rnaseq_files/figure-html/nes-1.png)

Similarly, we can use
[`run_ora()`](https://polyploidybii.github.io/pi3kit/reference/run_ora.md)
to test for overrepresentation of MapMan bins among up- and
down-regulated genes.
[`run_ora()`](https://polyploidybii.github.io/pi3kit/reference/run_ora.md)
also takes the table of DE statistics and, for each group defined by the
`by` columns, tests genes classified as ‘Up’ and ‘Down’ in column
`regulation` (use `direction_col = "regulation_fc"` to also require a
minimum fold change). By default, all genes tested in each group are
used as background (argument `universe`).

``` r

# Run ORA
ora <- run_ora(
    pooled, t2g = ath_mapman$t2g, t2n = ath_mapman$t2n,
    by = c("dataset", "contrast"),
    min_size = 10, max_size = 500
)

# Show significant terms
ora_sig <- ora[ora$padj < 0.05, ]
head(ora_sig[order(ora_sig$padj), c(
    "dataset", "contrast", "direction", "name", "GeneRatio", "padj"
)])
#>     dataset contrast direction
#> 275 spikein 4x vs 2x        Up
#> 276 spikein 4x vs 2x        Up
#> 277 spikein 4x vs 2x        Up
#> 278 spikein 4x vs 2x        Up
#> 279 spikein 4x vs 2x        Up
#> 280 spikein 4x vs 2x        Up
#>                                                                                    name
#> 275                                            Protein biosynthesis.ribosome biogenesis
#> 276              Protein biosynthesis.ribosome biogenesis.large ribosomal subunit (LSU)
#> 277              Protein biosynthesis.ribosome biogenesis.small ribosomal subunit (SSU)
#> 278 Protein biosynthesis.ribosome biogenesis.large ribosomal subunit (LSU).LSU proteome
#> 279                                                               Protein translocation
#> 280                                                                 Vesicle trafficking
#>     GeneRatio         padj
#> 275  313/8201 8.974805e-24
#> 276  160/8201 4.521484e-12
#> 277  118/8201 2.845925e-10
#> 278  124/8201 2.845925e-10
#> 279  185/8201 3.120342e-09
#> 280  410/8201 8.029529e-09
```

In the spike-in data set, most genes are up-regulated in polyploids
(more transcripts per cell), so enrichment results describe which
functions change *more* or *less* than the transcriptome as a whole.

## Session information

``` r

sessionInfo()
#> R version 4.5.2 (2025-10-31)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 22.04.5 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.10.0 
#> LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.10.0  LAPACK version 3.10.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=nl_BE.UTF-8        LC_COLLATE=en_US.UTF-8    
#>  [5] LC_MONETARY=nl_BE.UTF-8    LC_MESSAGES=en_US.UTF-8   
#>  [7] LC_PAPER=nl_BE.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=nl_BE.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: Europe/Brussels
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats4    stats     graphics  grDevices utils     datasets  methods  
#> [8] base     
#> 
#> other attached packages:
#>  [1] ggplot2_4.0.1               DESeq2_1.50.2              
#>  [3] pi3kit_0.99.0               QFeatures_1.20.0           
#>  [5] MultiAssayExperiment_1.36.2 SummarizedExperiment_1.40.0
#>  [7] Biobase_2.70.0              GenomicRanges_1.62.1       
#>  [9] Seqinfo_1.0.0               IRanges_2.44.0             
#> [11] S4Vectors_0.48.0            BiocGenerics_0.56.0        
#> [13] generics_0.1.4              MatrixGenerics_1.22.0      
#> [15] matrixStats_1.5.0           BiocStyle_2.38.0           
#> 
#> loaded via a namespace (and not attached):
#>   [1] RColorBrewer_1.1-3      shape_1.4.6.1           rstudioapi_0.18.0      
#>   [4] jsonlite_2.0.0          tidydr_0.0.6            magrittr_2.0.4         
#>   [7] magick_2.9.0            ggtangle_0.1.1          farver_2.1.2           
#>  [10] rmarkdown_2.30          GlobalOptions_0.1.3     fs_1.6.6               
#>  [13] ragg_1.5.0              vctrs_0.7.1             Cairo_1.7-0            
#>  [16] memoise_2.0.1           ggtree_4.0.4            htmltools_0.5.9        
#>  [19] S4Arrays_1.10.1         BiocBaseUtils_1.12.0    SparseArray_1.10.8     
#>  [22] gridGraphics_0.5-1      sass_0.4.10             bslib_0.9.0            
#>  [25] htmlwidgets_1.6.4       desc_1.4.3              plyr_1.8.9             
#>  [28] cachem_1.1.0            igraph_2.2.1            iterators_1.0.14       
#>  [31] lifecycle_1.0.5         pkgconfig_2.0.3         gson_0.1.0             
#>  [34] Matrix_1.7-4            R6_2.6.1                fastmap_1.2.0          
#>  [37] clue_0.3-67             digest_0.6.39           aplot_0.2.9            
#>  [40] enrichplot_1.30.4       colorspace_2.1-2        ggnewscale_0.5.2       
#>  [43] patchwork_1.3.2         AnnotationDbi_1.72.0    textshaping_1.1.0      
#>  [46] RSQLite_2.4.5           labeling_0.4.3          polyclip_1.10-7        
#>  [49] httr_1.4.7              abind_1.4-8             compiler_4.5.2         
#>  [52] doParallel_1.0.17       withr_3.0.2             bit64_4.6.0-1          
#>  [55] fontquiver_0.2.1        S7_0.2.1                BiocParallel_1.44.0    
#>  [58] DBI_1.2.3               ggforce_0.5.0           R.utils_2.13.0         
#>  [61] MASS_7.3-65             rappdirs_0.3.4          DelayedArray_0.36.0    
#>  [64] rjson_0.2.23            tools_4.5.2             otel_0.2.0             
#>  [67] scatterpie_0.2.6        ape_5.8-1               R.oo_1.27.1            
#>  [70] glue_1.8.0              nlme_3.1-168            GOSemSim_2.36.0        
#>  [73] grid_4.5.2              cluster_2.1.8.1         reshape2_1.4.5         
#>  [76] fgsea_1.36.2            gtable_0.3.6            R.methodsS3_1.8.2      
#>  [79] tidyr_1.3.2             data.table_1.18.0       XVector_0.50.0         
#>  [82] foreach_1.5.2           ggrepel_0.9.6           pillar_1.11.1          
#>  [85] stringr_1.6.0           limma_3.66.0            yulab.utils_0.2.3      
#>  [88] circlize_0.4.17         splines_4.5.2           tweenr_2.0.3           
#>  [91] dplyr_1.1.4             treeio_1.34.0           lattice_0.22-5         
#>  [94] bit_4.6.0               tidyselect_1.2.1        ComplexHeatmap_2.26.1  
#>  [97] fontLiberation_0.1.0    GO.db_3.22.0            locfit_1.5-9.12        
#> [100] Biostrings_2.78.0       knitr_1.51              fontBitstreamVera_0.1.1
#> [103] bookdown_0.46           ProtGenerics_1.42.0     xfun_0.56              
#> [106] statmod_1.5.1           stringi_1.8.7           lazyeval_0.2.2         
#> [109] ggfun_0.2.0             yaml_2.3.12             evaluate_1.0.5         
#> [112] codetools_0.2-19        MsCoreUtils_1.22.1      gdtools_0.4.4          
#> [115] tibble_3.3.1            qvalue_2.42.0           BiocManager_1.30.27    
#> [118] ggplotify_0.1.3         cli_3.6.5               systemfonts_1.3.4      
#> [121] jquerylib_0.1.4         dichromat_2.0-1         Rcpp_1.1.1             
#> [124] png_0.1-8               parallel_4.5.2          pkgdown_2.2.0          
#> [127] blob_1.3.0              clusterProfiler_4.18.4  DOSE_4.4.0             
#> [130] AnnotationFilter_1.34.0 tidytree_0.4.7          ggiraph_0.9.3          
#> [133] scales_1.4.0            purrr_1.2.1             crayon_1.5.3           
#> [136] GetoptLong_1.1.0        rlang_1.1.7             cowplot_1.2.0          
#> [139] fastmatch_1.1-8         KEGGREST_1.50.0
```
