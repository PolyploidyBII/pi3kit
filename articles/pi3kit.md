# Introduction to pi3kit

## Introduction

The PI3 consortium studies the molecular consequences of polyploidy
across scales (transcriptome, proteome, metabolome) and model species
(plants, *Drosophila*, *C. elegans*, and more). Labs associated with PI3
generate omics data, which are used to find differentially abundant
features, explore pathways affected by polyploidy, and integrate results
to look for commonalities and differences.

*[pi3kit](https://github.com/PolyploidyBII/pi3kit)* integrates
functionalities that are reused across these analyses, so that they can
be shared by PI3 members instead of being copied across projects. It
works with standard Bioconductor data structures
(*[SummarizedExperiment](https://bioconductor.org/packages/3.22/SummarizedExperiment)*
and *[QFeatures](https://bioconductor.org/packages/3.22/QFeatures)*) and
statistical frameworks
(*[limma](https://bioconductor.org/packages/3.22/limma)* and
*[DESeq2](https://bioconductor.org/packages/3.22/DESeq2)*).

## Installation

*pi3kit* is an internal workflow package of the PI3 consortium, and it
can be installed from GitHub with:

``` r

if(!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("PolyploidyBII/pi3kit")
```

After that, the package can be loaded with:

``` r

library(pi3kit)
#> Loading required package: SummarizedExperiment
#> Loading required package: MatrixGenerics
#> Loading required package: matrixStats
#> 
#> Attaching package: 'MatrixGenerics'
#> The following objects are masked from 'package:matrixStats':
#> 
#>     colAlls, colAnyNAs, colAnys, colAvgsPerRowSet, colCollapse,
#>     colCounts, colCummaxs, colCummins, colCumprods, colCumsums,
#>     colDiffs, colIQRDiffs, colIQRs, colLogSumExps, colMadDiffs,
#>     colMads, colMaxs, colMeans2, colMedians, colMins, colOrderStats,
#>     colProds, colQuantiles, colRanges, colRanks, colSdDiffs, colSds,
#>     colSums2, colTabulates, colVarDiffs, colVars, colWeightedMads,
#>     colWeightedMeans, colWeightedMedians, colWeightedSds,
#>     colWeightedVars, rowAlls, rowAnyNAs, rowAnys, rowAvgsPerColSet,
#>     rowCollapse, rowCounts, rowCummaxs, rowCummins, rowCumprods,
#>     rowCumsums, rowDiffs, rowIQRDiffs, rowIQRs, rowLogSumExps,
#>     rowMadDiffs, rowMads, rowMaxs, rowMeans2, rowMedians, rowMins,
#>     rowOrderStats, rowProds, rowQuantiles, rowRanges, rowRanks,
#>     rowSdDiffs, rowSds, rowSums2, rowTabulates, rowVarDiffs, rowVars,
#>     rowWeightedMads, rowWeightedMeans, rowWeightedMedians,
#>     rowWeightedSds, rowWeightedVars
#> Loading required package: GenomicRanges
#> Loading required package: stats4
#> Loading required package: BiocGenerics
#> Loading required package: generics
#> 
#> Attaching package: 'generics'
#> The following objects are masked from 'package:base':
#> 
#>     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
#>     setequal, union
#> 
#> Attaching package: 'BiocGenerics'
#> The following objects are masked from 'package:stats':
#> 
#>     IQR, mad, sd, var, xtabs
#> The following objects are masked from 'package:base':
#> 
#>     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
#>     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
#>     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
#>     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
#>     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
#>     unsplit, which.max, which.min
#> Loading required package: S4Vectors
#> 
#> Attaching package: 'S4Vectors'
#> The following object is masked from 'package:utils':
#> 
#>     findMatches
#> The following objects are masked from 'package:base':
#> 
#>     expand.grid, I, unname
#> Loading required package: IRanges
#> Loading required package: Seqinfo
#> Loading required package: Biobase
#> Welcome to Bioconductor
#> 
#>     Vignettes contain introductory material; view with
#>     'browseVignettes()'. To cite Bioconductor, see
#>     'citation("Biobase")', and for packages 'citation("pkgname")'.
#> 
#> Attaching package: 'Biobase'
#> The following object is masked from 'package:MatrixGenerics':
#> 
#>     rowMedians
#> The following objects are masked from 'package:matrixStats':
#> 
#>     anyMissing, rowMedians
#> Loading required package: QFeatures
#> Loading required package: MultiAssayExperiment
#> 
#> Attaching package: 'QFeatures'
#> The following object is masked from 'package:base':
#> 
#>     sweep
#> 
```

## Software design notes

### Data structures

- **RNA-seq** data are stored in `SummarizedExperiment` objects with raw
  counts. Data are usually analyzed in **two separate objects**: one
  normalized by library size, and one normalized by cell number with
  spike-in controls (since polyploid cells usually have more transcripts
  per cell). They are not stored as assays of the same object because
  spike-ins do not always work for all samples (see
  [`split_rnaseq_normalizations()`](https://polyploidybii.github.io/pi3kit/reference/split_rnaseq_normalizations.md)
  and
  [`vignette("rnaseq", package = "pi3kit")`](https://polyploidybii.github.io/pi3kit/articles/rnaseq.md)).
- **MS** data (proteomics, metabolomics) are stored in `QFeatures`
  objects, with one set per processing step (raw, filtered,
  log-transformed, normalized, …). Most functions take a
  `SummarizedExperiment` (e.g., `get_set(qf, "protein_norm")`), and
  functions that add processing steps
  ([`filter_by_group()`](https://polyploidybii.github.io/pi3kit/reference/filter_by_group.md),
  [`normalize_ms()`](https://polyploidybii.github.io/pi3kit/reference/normalize_ms.md))
  take a `QFeatures` object and the name of the set (`i`) (see
  [`vignette("ms", package = "pi3kit")`](https://polyploidybii.github.io/pi3kit/articles/ms.md)).

### Sample metadata

Sample metadata (colData) should contain a **group** variable (default
column: `group`), whose levels are the experimental units compared in
contrasts (e.g., independent lines, or genotype x ploidy combinations),
and a **ploidy** variable (default column: `ploidy`). All functions have
arguments (`group_col`, `ploidy_col`) to use other column names.

### Contrasts

Models are fitted with one mean per group (`~ 0 + group`), and contrasts
are specified as a named character vector of expressions over group
levels:

``` r

groups <- c("Diploid_1", "Diploid_2", "Tetraploid_1", "Tetraploid_2")

# Each tetraploid line vs each diploid line
cons <- pairwise_contrasts(
    groups, ref = c("Diploid_1", "Diploid_2"),
    labels = c(Diploid_1 = "D1", Diploid_2 = "D2", Tetraploid_1 = "T1",
               Tetraploid_2 = "T2")
)
cons
#>                       T1 vs D1                       T2 vs D1 
#> "`Tetraploid_1` - `Diploid_1`" "`Tetraploid_2` - `Diploid_1`" 
#>                       T1 vs D2                       T2 vs D2 
#> "`Tetraploid_1` - `Diploid_2`" "`Tetraploid_2` - `Diploid_2`"

# All tetraploids vs all diploids (written by hand)
cons <- c(
    cons,
    All = "(Tetraploid_1 + Tetraploid_2) / 2 - (Diploid_1 + Diploid_2) / 2"
)
cons
#>                                                          T1 vs D1 
#>                                    "`Tetraploid_1` - `Diploid_1`" 
#>                                                          T2 vs D1 
#>                                    "`Tetraploid_2` - `Diploid_1`" 
#>                                                          T1 vs D2 
#>                                    "`Tetraploid_1` - `Diploid_2`" 
#>                                                          T2 vs D2 
#>                                    "`Tetraploid_2` - `Diploid_2`" 
#>                                                               All 
#> "(Tetraploid_1 + Tetraploid_2) / 2 - (Diploid_1 + Diploid_2) / 2"
```

[`ploidy_contrast()`](https://polyploidybii.github.io/pi3kit/reference/ploidy_contrast.md)
creates the pooled contrast (all groups with one ploidy level vs all
groups with another) from sample metadata.

### Results

[`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)
and
[`fit_deseq2()`](https://polyploidybii.github.io/pi3kit/reference/fit_deseq2.md)
return a tidy data frame of feature-wise statistics with the same
columns, which makes it easy to combine results across data sets, omics
layers, and species:

| Column | Description |
|----|----|
| `feature` | Feature ID |
| `contrast` | Contrast name (factor, in the order given) |
| `logFC` | Log2 fold change |
| `AveExpr` | Average log2 abundance (limma) or log2(baseMean + 1) (DESeq2) |
| `stat` | Moderated t (limma) or Wald statistic (DESeq2) |
| `pval`, `padj` | P-value and adjusted P-value |
| `regulation` | Up/Down/Unchanged, based on `padj` only |
| `regulation_fc` | Up/Down/Unchanged, based on `padj` and fold change |
| `da_class` | Strictest criterion passed (used to color plots) |

## Overview of functions

- **Import (MS)**:
  [`get_set()`](https://polyploidybii.github.io/pi3kit/reference/get_set.md),
  [`read_diann_matrix()`](https://polyploidybii.github.io/pi3kit/reference/read_diann_matrix.md),
  [`read_diann_report()`](https://polyploidybii.github.io/pi3kit/reference/read_diann_report.md),
  [`read_msdial()`](https://polyploidybii.github.io/pi3kit/reference/read_msdial.md),
  [`read_compound_discoverer()`](https://polyploidybii.github.io/pi3kit/reference/read_compound_discoverer.md),
  [`read_sciex()`](https://polyploidybii.github.io/pi3kit/reference/read_sciex.md),
  [`read_pd()`](https://polyploidybii.github.io/pi3kit/reference/read_pd.md),
  [`read_ms_table()`](https://polyploidybii.github.io/pi3kit/reference/read_ms_table.md),
  [`clean_library_name()`](https://polyploidybii.github.io/pi3kit/reference/clean_library_name.md)
- **Filtering**:
  [`filter_by_group()`](https://polyploidybii.github.io/pi3kit/reference/filter_by_group.md),
  [`filter_low_counts()`](https://polyploidybii.github.io/pi3kit/reference/filter_low_counts.md)
- **Normalization**:
  [`normalize_ms()`](https://polyploidybii.github.io/pi3kit/reference/normalize_ms.md),
  [`add_size_factors()`](https://polyploidybii.github.io/pi3kit/reference/add_size_factors.md),
  [`split_rnaseq_normalizations()`](https://polyploidybii.github.io/pi3kit/reference/split_rnaseq_normalizations.md)
- **Exploratory analyses**:
  [`plot_pca()`](https://polyploidybii.github.io/pi3kit/reference/plot_pca.md),
  [`variance_explained()`](https://polyploidybii.github.io/pi3kit/reference/variance_explained.md),
  [`group_sd()`](https://polyploidybii.github.io/pi3kit/reference/group_sd.md),
  [`plot_sample_cor()`](https://polyploidybii.github.io/pi3kit/reference/plot_sample_cor.md),
  [`plot_rle()`](https://polyploidybii.github.io/pi3kit/reference/plot_rle.md)
- **Contrasts**:
  [`pairwise_contrasts()`](https://polyploidybii.github.io/pi3kit/reference/pairwise_contrasts.md),
  [`ploidy_contrast()`](https://polyploidybii.github.io/pi3kit/reference/ploidy_contrast.md)
- **limma sample weights**:
  [`check_weights()`](https://polyploidybii.github.io/pi3kit/reference/check_weights.md),
  [`compare_weights()`](https://polyploidybii.github.io/pi3kit/reference/compare_weights.md),
  [`null_calibration()`](https://polyploidybii.github.io/pi3kit/reference/null_calibration.md)
- **Differential abundance/expression**:
  [`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md),
  [`fit_deseq2()`](https://polyploidybii.github.io/pi3kit/reference/fit_deseq2.md),
  [`count_da()`](https://polyploidybii.github.io/pi3kit/reference/count_da.md)
- **Differential detection**:
  [`test_detection()`](https://polyploidybii.github.io/pi3kit/reference/test_detection.md)
- **Shared features**:
  [`shared_across_contrasts()`](https://polyploidybii.github.io/pi3kit/reference/shared_across_contrasts.md),
  [`shared_terms()`](https://polyploidybii.github.io/pi3kit/reference/shared_terms.md)
- **Enrichment**:
  [`run_ora()`](https://polyploidybii.github.io/pi3kit/reference/run_ora.md),
  [`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md),
  [`fry_sets()`](https://polyploidybii.github.io/pi3kit/reference/fry_sets.md),
  [`reduce_redundancy()`](https://polyploidybii.github.io/pi3kit/reference/reduce_redundancy.md),
  [`nes_table()`](https://polyploidybii.github.io/pi3kit/reference/nes_table.md)
- **Metabolomics**:
  [`group_by_compound()`](https://polyploidybii.github.io/pi3kit/reference/group_by_compound.md),
  [`collapse_to_entities()`](https://polyploidybii.github.io/pi3kit/reference/collapse_to_entities.md),
  [`merge_modes()`](https://polyploidybii.github.io/pi3kit/reference/merge_modes.md),
  [`expand_to_entities()`](https://polyploidybii.github.io/pi3kit/reference/expand_to_entities.md),
  [`match_features()`](https://polyploidybii.github.io/pi3kit/reference/match_features.md),
  [`map_to_biocyc()`](https://polyploidybii.github.io/pi3kit/reference/map_to_biocyc.md)
- **Protein ID mapping**:
  [`map_uniprot_to_genes()`](https://polyploidybii.github.io/pi3kit/reference/map_uniprot_to_genes.md)
- **Visualization**:
  [`plot_volcano()`](https://polyploidybii.github.io/pi3kit/reference/plot_volcano.md),
  [`plot_da_freq()`](https://polyploidybii.github.io/pi3kit/reference/plot_da_freq.md),
  [`plot_dd_freq()`](https://polyploidybii.github.io/pi3kit/reference/plot_dd_freq.md),
  [`plot_upset()`](https://polyploidybii.github.io/pi3kit/reference/plot_upset.md),
  [`plot_lfc_heatmap()`](https://polyploidybii.github.io/pi3kit/reference/plot_lfc_heatmap.md),
  [`plot_nes()`](https://polyploidybii.github.io/pi3kit/reference/plot_nes.md),
  [`plot_pca()`](https://polyploidybii.github.io/pi3kit/reference/plot_pca.md),
  [`plot_rle()`](https://polyploidybii.github.io/pi3kit/reference/plot_rle.md),
  [`plot_sample_cor()`](https://polyploidybii.github.io/pi3kit/reference/plot_sample_cor.md)
- **Reporting**:
  [`kable_book()`](https://polyploidybii.github.io/pi3kit/reference/kable_book.md)

## Example data

- `rnaseq_ath`: gene-level counts (with ERCC spike-ins) of *A. thaliana*
  genotypes at different ploidy levels.
- `ms_ath`: raw proteomic (DIA-NN) and metabolomic (MS-DIAL) data of *A.
  thaliana* diploid and tetraploid lines.
- `ath_mapman`: MapMan gene sets for *A. thaliana*.

Functional annotation for PI3 model species (GO, InterPro, MapMan, KEGG,
Cyc databases, and others) is available in the companion data package
[pi3db](https://github.com/PolyploidyBII/pi3db) (e.g.,
`pi3db::get_mapman("ath")`), which returns `t2g` and `t2n` tables that
can be passed directly to
[`run_ora()`](https://polyploidybii.github.io/pi3kit/reference/run_ora.md),
[`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md),
and
[`fry_sets()`](https://polyploidybii.github.io/pi3kit/reference/fry_sets.md).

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
#>  [1] pi3kit_0.99.0               QFeatures_1.20.0           
#>  [3] MultiAssayExperiment_1.36.2 SummarizedExperiment_1.40.0
#>  [5] Biobase_2.70.0              GenomicRanges_1.62.1       
#>  [7] Seqinfo_1.0.0               IRanges_2.44.0             
#>  [9] S4Vectors_0.48.0            BiocGenerics_0.56.0        
#> [11] generics_0.1.4              MatrixGenerics_1.22.0      
#> [13] matrixStats_1.5.0           BiocStyle_2.38.0           
#> 
#> loaded via a namespace (and not attached):
#>   [1] RColorBrewer_1.1-3      rstudioapi_0.18.0       jsonlite_2.0.0         
#>   [4] tidydr_0.0.6            magrittr_2.0.4          ggtangle_0.1.1         
#>   [7] farver_2.1.2            rmarkdown_2.30          fs_1.6.6               
#>  [10] ragg_1.5.0              vctrs_0.7.1             memoise_2.0.1          
#>  [13] ggtree_4.0.4            htmltools_0.5.9         S4Arrays_1.10.1        
#>  [16] BiocBaseUtils_1.12.0    SparseArray_1.10.8      gridGraphics_0.5-1     
#>  [19] sass_0.4.10             bslib_0.9.0             htmlwidgets_1.6.4      
#>  [22] desc_1.4.3              plyr_1.8.9              cachem_1.1.0           
#>  [25] igraph_2.2.1            lifecycle_1.0.5         pkgconfig_2.0.3        
#>  [28] gson_0.1.0              Matrix_1.7-4            R6_2.6.1               
#>  [31] fastmap_1.2.0           clue_0.3-67             digest_0.6.39          
#>  [34] aplot_0.2.9             enrichplot_1.30.4       ggnewscale_0.5.2       
#>  [37] patchwork_1.3.2         AnnotationDbi_1.72.0    DESeq2_1.50.2          
#>  [40] textshaping_1.1.0       RSQLite_2.4.5           polyclip_1.10-7        
#>  [43] httr_1.4.7              abind_1.4-8             compiler_4.5.2         
#>  [46] withr_3.0.2             bit64_4.6.0-1           fontquiver_0.2.1       
#>  [49] S7_0.2.1                BiocParallel_1.44.0     DBI_1.2.3              
#>  [52] ggforce_0.5.0           R.utils_2.13.0          MASS_7.3-65            
#>  [55] rappdirs_0.3.4          DelayedArray_0.36.0     tools_4.5.2            
#>  [58] otel_0.2.0              scatterpie_0.2.6        ape_5.8-1              
#>  [61] R.oo_1.27.1             glue_1.8.0              nlme_3.1-168           
#>  [64] GOSemSim_2.36.0         grid_4.5.2              cluster_2.1.8.1        
#>  [67] reshape2_1.4.5          fgsea_1.36.2            gtable_0.3.6           
#>  [70] R.methodsS3_1.8.2       tidyr_1.3.2             data.table_1.18.0      
#>  [73] XVector_0.50.0          ggrepel_0.9.6           pillar_1.11.1          
#>  [76] stringr_1.6.0           limma_3.66.0            yulab.utils_0.2.3      
#>  [79] splines_4.5.2           tweenr_2.0.3            dplyr_1.1.4            
#>  [82] treeio_1.34.0           lattice_0.22-5          bit_4.6.0              
#>  [85] tidyselect_1.2.1        fontLiberation_0.1.0    GO.db_3.22.0           
#>  [88] locfit_1.5-9.12         Biostrings_2.78.0       knitr_1.51             
#>  [91] fontBitstreamVera_0.1.1 bookdown_0.46           ProtGenerics_1.42.0    
#>  [94] xfun_0.56               statmod_1.5.1           stringi_1.8.7          
#>  [97] lazyeval_0.2.2          ggfun_0.2.0             yaml_2.3.12            
#> [100] evaluate_1.0.5          codetools_0.2-19        MsCoreUtils_1.22.1     
#> [103] gdtools_0.4.4           tibble_3.3.1            qvalue_2.42.0          
#> [106] BiocManager_1.30.27     ggplotify_0.1.3         cli_3.6.5              
#> [109] systemfonts_1.3.4       jquerylib_0.1.4         dichromat_2.0-1        
#> [112] Rcpp_1.1.1              png_0.1-8               parallel_4.5.2         
#> [115] pkgdown_2.2.0           ggplot2_4.0.1           blob_1.3.0             
#> [118] clusterProfiler_4.18.4  DOSE_4.4.0              AnnotationFilter_1.34.0
#> [121] tidytree_0.4.7          ggiraph_0.9.3           scales_1.4.0           
#> [124] purrr_1.2.1             crayon_1.5.3            rlang_1.1.7            
#> [127] cowplot_1.2.0           fastmatch_1.1-8         KEGGREST_1.50.0
```
