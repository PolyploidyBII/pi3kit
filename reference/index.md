# Package index

## Import

- [`read_compound_discoverer()`](https://polyploidybii.github.io/pi3kit/reference/read_compound_discoverer.md)
  : Read Compound Discoverer results
- [`read_diann_matrix()`](https://polyploidybii.github.io/pi3kit/reference/read_diann_matrix.md)
  : Read DIA-NN matrices
- [`read_diann_report()`](https://polyploidybii.github.io/pi3kit/reference/read_diann_report.md)
  : Read precursor quantities from a DIA-NN main report
- [`read_ms_table()`](https://polyploidybii.github.io/pi3kit/reference/read_ms_table.md)
  : Read an abundance table in wide format
- [`read_msdial()`](https://polyploidybii.github.io/pi3kit/reference/read_msdial.md)
  : Read MS-DIAL alignment tables
- [`read_pd()`](https://polyploidybii.github.io/pi3kit/reference/read_pd.md)
  : Read Proteome Discoverer protein tables
- [`read_sciex()`](https://polyploidybii.github.io/pi3kit/reference/read_sciex.md)
  : Read SCIEX OS (Analytics) results
- [`get_set()`](https://polyploidybii.github.io/pi3kit/reference/get_set.md)
  : Extract a set from a QFeatures object, with sample metadata
- [`clean_library_name()`](https://polyploidybii.github.io/pi3kit/reference/clean_library_name.md)
  : Remove library suffixes from SCIEX OS library hits

## Filtering and normalization

- [`filter_by_group()`](https://polyploidybii.github.io/pi3kit/reference/filter_by_group.md)
  : Filter features by the number of observations per group
- [`filter_low_counts()`](https://polyploidybii.github.io/pi3kit/reference/filter_low_counts.md)
  : Filter genes with low counts
- [`normalize_ms()`](https://polyploidybii.github.io/pi3kit/reference/normalize_ms.md)
  : Normalize MS data in a QFeatures object
- [`add_size_factors()`](https://polyploidybii.github.io/pi3kit/reference/add_size_factors.md)
  : Add size factors to a SummarizedExperiment object
- [`split_rnaseq_normalizations()`](https://polyploidybii.github.io/pi3kit/reference/split_rnaseq_normalizations.md)
  : Create library size- and spike-in-normalized RNA-seq data sets

## Exploratory analyses

- [`plot_pca()`](https://polyploidybii.github.io/pi3kit/reference/plot_pca.md)
  : PCA plots for pairs of principal components
- [`variance_explained()`](https://polyploidybii.github.io/pi3kit/reference/variance_explained.md)
  : Proportion of variance explained by sample variables
- [`group_sd()`](https://polyploidybii.github.io/pi3kit/reference/group_sd.md)
  : Within-group standard deviations
- [`plot_sample_cor()`](https://polyploidybii.github.io/pi3kit/reference/plot_sample_cor.md)
  : Heatmap of sample-sample correlations
- [`plot_rle()`](https://polyploidybii.github.io/pi3kit/reference/plot_rle.md)
  : Relative log abundance (RLE) plots

## Contrasts and weights

- [`pairwise_contrasts()`](https://polyploidybii.github.io/pi3kit/reference/pairwise_contrasts.md)
  : Pairwise contrasts between groups
- [`ploidy_contrast()`](https://polyploidybii.github.io/pi3kit/reference/ploidy_contrast.md)
  : Define a contrast between ploidy levels, averaged over groups
- [`check_weights()`](https://polyploidybii.github.io/pi3kit/reference/check_weights.md)
  : Check heterogeneity of variances across ploidy levels and groups
- [`compare_weights()`](https://polyploidybii.github.io/pi3kit/reference/compare_weights.md)
  : Compare limma weighting strategies
- [`null_calibration()`](https://polyploidybii.github.io/pi3kit/reference/null_calibration.md)
  : Calibration of P-values under the null hypothesis

## Differential abundance and detection

- [`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)
  : Fit weighted limma models and extract tidy statistics
- [`fit_deseq2()`](https://polyploidybii.github.io/pi3kit/reference/fit_deseq2.md)
  : Fit DESeq2 models and extract tidy statistics
- [`count_da()`](https://polyploidybii.github.io/pi3kit/reference/count_da.md)
  : Count differentially abundant features per criterion
- [`test_detection()`](https://polyploidybii.github.io/pi3kit/reference/test_detection.md)
  : Test for differences in detection frequency

## Sets and enrichment

- [`shared_across_contrasts()`](https://polyploidybii.github.io/pi3kit/reference/shared_across_contrasts.md)
  : Identify terms significant in multiple contrasts
- [`shared_terms()`](https://polyploidybii.github.io/pi3kit/reference/shared_terms.md)
  : Terms consistently enriched across contrasts of the same set
- [`run_ora()`](https://polyploidybii.github.io/pi3kit/reference/run_ora.md)
  : Overrepresentation analysis
- [`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md)
  : Rank-based enrichment analysis (GSEA)
- [`fry_sets()`](https://polyploidybii.github.io/pi3kit/reference/fry_sets.md)
  : Self-contained gene/metabolite set tests with limma::fry
- [`reduce_redundancy()`](https://polyploidybii.github.io/pi3kit/reference/reduce_redundancy.md)
  : Remove redundant enriched terms
- [`nes_table()`](https://polyploidybii.github.io/pi3kit/reference/nes_table.md)
  : Table of NES values per contrast for the top enriched terms

## Metabolomics

- [`group_by_compound()`](https://polyploidybii.github.io/pi3kit/reference/group_by_compound.md)
  : Group features with the same compound annotation into analytes
- [`collapse_to_entities()`](https://polyploidybii.github.io/pi3kit/reference/collapse_to_entities.md)
  : Collapse annotated features to compound entities
- [`merge_modes()`](https://polyploidybii.github.io/pi3kit/reference/merge_modes.md)
  : Merge entity-level statistics from positive and negative ionization
  modes
- [`expand_to_entities()`](https://polyploidybii.github.io/pi3kit/reference/expand_to_entities.md)
  : Expand compound-level sets to entities
- [`match_features()`](https://polyploidybii.github.io/pi3kit/reference/match_features.md)
  : Match features between two data sets by m/z and retention time
- [`map_to_biocyc()`](https://polyploidybii.github.io/pi3kit/reference/map_to_biocyc.md)
  : Map compounds to BioCyc compound IDs
- [`map_uniprot_to_genes()`](https://polyploidybii.github.io/pi3kit/reference/map_uniprot_to_genes.md)
  : Map protein groups to genes

## Visualization and reporting

- [`plot_da_freq()`](https://polyploidybii.github.io/pi3kit/reference/plot_da_freq.md)
  : Barplot of the number of up- and down-regulated features
- [`plot_dd_freq()`](https://polyploidybii.github.io/pi3kit/reference/plot_dd_freq.md)
  : Barplot of features with differential detection
- [`plot_lfc_heatmap()`](https://polyploidybii.github.io/pi3kit/reference/plot_lfc_heatmap.md)
  : Heatmap of log2 fold changes across contrasts
- [`plot_nes()`](https://polyploidybii.github.io/pi3kit/reference/plot_nes.md)
  : Heatmap of NES for significant terms across contrasts
- [`plot_pca()`](https://polyploidybii.github.io/pi3kit/reference/plot_pca.md)
  : PCA plots for pairs of principal components
- [`plot_rle()`](https://polyploidybii.github.io/pi3kit/reference/plot_rle.md)
  : Relative log abundance (RLE) plots
- [`plot_sample_cor()`](https://polyploidybii.github.io/pi3kit/reference/plot_sample_cor.md)
  : Heatmap of sample-sample correlations
- [`plot_upset()`](https://polyploidybii.github.io/pi3kit/reference/plot_upset.md)
  : UpSet plot of differentially abundant features across contrasts
- [`plot_volcano()`](https://polyploidybii.github.io/pi3kit/reference/plot_volcano.md)
  : Volcano plots
- [`kable_book()`](https://polyploidybii.github.io/pi3kit/reference/kable_book.md)
  : Tables for Quarto/R Markdown books

## Data

- [`ms_ath`](https://polyploidybii.github.io/pi3kit/reference/ms_ath.md)
  : Example MS data: proteome and metabolome of A. thaliana polyploids
- [`rnaseq_ath`](https://polyploidybii.github.io/pi3kit/reference/rnaseq_ath.md)
  : Example RNA-seq data: transcriptome of A. thaliana polyploids
- [`ath_mapman`](https://polyploidybii.github.io/pi3kit/reference/ath_mapman.md)
  : MapMan gene sets for A. thaliana
- [`sim_se()`](https://polyploidybii.github.io/pi3kit/reference/sim_se.md)
  : Simulate MS-like log-abundance data
