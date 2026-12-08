# MS data analyses with pi3kit

## Introduction

This vignette shows the PI3 workflow for mass spectrometry (MS) data:
import, filtering, normalization, exploratory analyses, checks and
comparisons of *[limma](https://bioconductor.org/packages/3.22/limma)*
weighting strategies, differential abundance (DA) and detection tests,
and enrichment analyses. Following best practices to ensure
interoperability with Bioconductor packages, proteomics and metabolomics
data are stored in
*[QFeatures](https://bioconductor.org/packages/3.22/QFeatures)* objects.

``` r

library(pi3kit)
library(QFeatures)
library(ggplot2)
```

## Getting to know the example data

The `ms_ath` data set contains abundances of protein groups (DIA-NN) and
annotated metabolic features (MS-DIAL; positive and negative modes) of
*A. thaliana* rosettes from a diploid line (D) and three independent
colchicine-induced tetraploid lines (T1-T3), with three replicates each.

``` r

# Load the data and have a quick look at them
data(ms_ath)
ms_ath
#> An instance of class QFeatures (type: bulk) with 3 sets:
#> 
#>  [1] protein: SummarizedExperiment with 3243 rows and 12 columns 
#>  [2] metab_pos: SummarizedExperiment with 10463 rows and 12 columns 
#>  [3] metab_neg: SummarizedExperiment with 7567 rows and 12 columns

as.data.frame(colData(ms_ath))
#>       sample_id     ploidy line        group rep_block
#> D_01         01    Diploid    D      Diploid        R1
#> D_02         02    Diploid    D      Diploid        R2
#> D_03         03    Diploid    D      Diploid        R3
#> T1_07        07 Tetraploid   T1 Tetraploid_1        R1
#> T1_08        08 Tetraploid   T1 Tetraploid_1        R2
#> T1_09        09 Tetraploid   T1 Tetraploid_1        R3
#> T2_10        10 Tetraploid   T2 Tetraploid_2        R1
#> T2_11        11 Tetraploid   T2 Tetraploid_2        R2
#> T2_12        12 Tetraploid   T2 Tetraploid_2        R3
#> T3_13        13 Tetraploid   T3 Tetraploid_3        R1
#> T3_14        14 Tetraploid   T3 Tetraploid_3        R2
#> T3_15        15 Tetraploid   T3 Tetraploid_3        R3
```

### Importing data

Example data were imported with the readers available in **pi3kit**,
which return `SummarizedExperiment` objects that can be combined into a
`QFeatures` object. Readers detect sample columns with a regular
expression (whose capture group, if any, is used as sample ID) and match
them to a table of sample metadata:

``` r

# Import DIA-NN data into a `SummarizedExperiment` object
f <- system.file("extdata", "diann_pg_matrix.tsv", package = "pi3kit")
cd <- data.frame(sample_id = sprintf("%02d", c(1:3, 7:15)))
se <- read_diann_matrix(f, coldata = cd,
                        sample_pattern = "Prot\\.(\\d+)\\.wiff$")

se
#> class: SummarizedExperiment 
#> dim: 30 12 
#> metadata(0):
#> assays(1): intensity
#> rownames(30): A0A178U6D3;A0A7G2FK87;Q9FG81
#>   A0A178U6W6;A0A178U930;F4KDK1;Q8RXT0 ... A0A178UC08;Q9LVC5
#>   A0A178UC28;A0A5S9Y231;A0A654FZ75;F4K5B9
#> rowData names(5): protein_group protein_ids protein_names genes
#>   first_protein_description
#> colnames(12): 01 02 ... 14 15
#> colData names(1): sample_id
```

Readers are available for DIA-NN (matrices and main reports), MS-DIAL,
Compound Discoverer, SCIEX OS, and Proteome Discoverer exports (see
[`?read_ms_table`](https://polyploidybii.github.io/pi3kit/reference/read_ms_table.md)).

## Proteomics

### Filtering, log-transformation, and normalization

Zeros are converted to missing values, and protein groups with at least
two values in at least one group (here, based on the `group` column of
the `colData`) are kept. Data are then log2-transformed and normalized
with reference-based median normalization (equivalent to probabilistic
quotient normalization on the log scale; see
[`?normalize_ms`](https://polyploidybii.github.io/pi3kit/reference/normalize_ms.md)),
which is not biased when samples differ in depth.

``` r

# Replace 0 with NA
qf <- zeroIsNA(ms_ath, i = names(ms_ath))

# Keep only features with at least 2 non-missing values in at least one group
qf <- filter_by_group(
    qf, min_n = 2, group_col = "group",
    i = "protein", name = "protein_filt"
)
qf
#> An instance of class QFeatures (type: bulk) with 4 sets:
#> 
#>  [1] protein: SummarizedExperiment with 3243 rows and 12 columns 
#>  [2] metab_pos: SummarizedExperiment with 10463 rows and 12 columns 
#>  [3] metab_neg: SummarizedExperiment with 7567 rows and 12 columns 
#>  [4] protein_filt: SummarizedExperiment with 3171 rows and 12 columns

# Log-transform data
qf <- logTransform(qf, base = 2, i = "protein_filt", name = "protein_log")
qf
#> An instance of class QFeatures (type: bulk) with 5 sets:
#> 
#>  [1] protein: SummarizedExperiment with 3243 rows and 12 columns 
#>  [2] metab_pos: SummarizedExperiment with 10463 rows and 12 columns 
#>  [3] metab_neg: SummarizedExperiment with 7567 rows and 12 columns 
#>  [4] protein_filt: SummarizedExperiment with 3171 rows and 12 columns 
#>  [5] protein_log: SummarizedExperiment with 3171 rows and 12 columns

# Apply reference-based median normalization
qf <- normalize_ms(
    qf, i = "protein_log", name = "protein_norm", method = "ref_median"
)
qf
#> An instance of class QFeatures (type: bulk) with 6 sets:
#> 
#>  [1] protein: SummarizedExperiment with 3243 rows and 12 columns 
#>  [2] metab_pos: SummarizedExperiment with 10463 rows and 12 columns 
#>  [3] metab_neg: SummarizedExperiment with 7567 rows and 12 columns 
#>  [4] protein_filt: SummarizedExperiment with 3171 rows and 12 columns 
#>  [5] protein_log: SummarizedExperiment with 3171 rows and 12 columns 
#>  [6] protein_norm: SummarizedExperiment with 3171 rows and 12 columns
```

As a sanity check, we can visualize distributions of relative log
abundances across samples to check if medians are comparable. Note that,
in some cases, if RLE plots show that medians are already comparable
across samples, there’s no need to apply median centering or
reference-based median normalization.

``` r

# Plot RLE distributions for the normalized data
plot_rle(get_set(qf, "protein_norm"), fill_by = "ploidy")
```

![](ms_files/figure-html/rle-1.png)

### Exploratory analyses

Most pi3kit functions take a `SummarizedExperiment` with sample
metadata, which can be extracted from a `QFeatures` object with
[`get_set()`](https://polyploidybii.github.io/pi3kit/reference/get_set.md)
(a quiet wrapper around
[`MultiAssayExperiment::getWithColData()`](https://github.com/waldronlab/MultiAssayExperiment/reference/MultiAssayExperiment-helpers.html)).
PCA requires complete data, so missing values are imputed for
exploratory analyses only (models are fitted without imputation):

``` r

# Impute data for PCA only
qf <- impute(
    qf, method = "MinProb", i = "protein_norm", name = "protein_imputed"
)
#> Loading required namespace: imputeLCMD
#> Imputing along margin 2 (samples/columns).
#> [1] 0.3073989

# Plot PCA using imputed data
se_imp <- get_set(qf, "protein_imputed")
plot_pca(se_imp, color_by = "ploidy", shape_by = "line")
```

![](ms_files/figure-html/prot_pca-1.png)

Note that the
[`plot_pca()`](https://polyploidybii.github.io/pi3kit/reference/plot_pca.md)
function is highly customizable. You can define what PCs to plot, how to
map `colData` variables to plot aesthetics, what features to use, etc
(see
[`?plot_pca`](https://polyploidybii.github.io/pi3kit/reference/plot_pca.md)
for details).

You can also estimate the percentage of variance explained by each
`colData` variable with
[`variance_explained()`](https://polyploidybii.github.io/pi3kit/reference/variance_explained.md).

``` r

# Estimate percentage of variance explained by colData vars
variance_explained(se_imp, vars = c("ploidy", "line", "rep_block"))
#>    variable      prop
#> 1    ploidy 0.1948966
#> 2      line 0.1056301
#> 3 rep_block 0.0810734
#> 4 Residuals 0.6183999
```

### Checking and comparing limma weighting strategies

MS data of polyploids often show heterogeneous within-group variances
(e.g., some lines are noisier than others).
[`check_weights()`](https://polyploidybii.github.io/pi3kit/reference/check_weights.md)
estimates REML sample weights with one variance parameter per ploidy
level and per group, and computes ratios of within-group variances
between ploidy levels:

``` r

# Estimate sample weights with individual variance parameters
se_prot <- get_set(qf, "protein_norm")
chk <- check_weights(se_prot, group_col = "group", ploidy_col = "ploidy")

# Check weights (note: weights should be all 1 if variances are the same)
chk$weights_ploidy
#>    Diploid Tetraploid 
#>  0.9253172  1.0262105
chk$weights_group
#>      Diploid Tetraploid_1 Tetraploid_2 Tetraploid_3 
#>    0.9170033    0.8763153    0.9491061    1.3111548

median(chk$log2_var_ratio, na.rm = TRUE)
#> [1] 0.3432077
```

The check shows that weights differ more among groups (lines) than
between ploidy levels (e.g., T3 is less variable than the other lines),
so we should probably use separate variance parameters per group. To
help you decide what to do,
[`compare_weights()`](https://polyploidybii.github.io/pi3kit/reference/compare_weights.md)
compares weighting strategies with model fit (REML log-likelihood, AIC,
BIC) and with the calibration of P-values under the null hypothesis
(comparisons between replicates of the same group, whose false positive
rate should be close to 5%). In essence, this tells you whether you
should use only one variance parameter for the entire data set, or
separate variance parameters for levels of a group (and, if the latter
is true, what variable to use as group).

``` r

# Compare weight schemes
cw <- compare_weights(
    se_prot, strategies = c("none", "ploidy", "group", "sample")
)

cw$summary
#>   strategy    loglik n_par      AIC      BIC     dBIC    fpr_min    fpr_max
#> 1     none -9230.871     0 18461.74 18461.74 1333.070 0.02945381 0.06693684
#> 2   ploidy -9223.391     1 18448.78 18454.84 1326.172 0.03070268 0.07090528
#> 3    group -9121.292     3 18248.58 18266.77 1138.096 0.04539326 0.05651204
#> 4   sample -8519.996    11 17061.99 17128.67    0.000 0.04837908 0.05394758
#>   calibration_error
#> 1       0.013307708
#> 2       0.012598159
#> 3       0.004112097
#> 4       0.002361802
```

To get a visual summary of the FPR estimates:

``` r

ggplot(cw$calibration, aes(x = group, y = fpr, color = strategy)) +
    geom_hline(yintercept = 0.05, linetype = "dashed") +
    geom_point(position = position_dodge(width = 0.5)) +
    theme_classic() +
    labs(x = NULL, y = "False positive rate")
```

![](ms_files/figure-html/prot_calibration-1.png)

Ideally, dots should be close to the dashed line (5% FPR).

### Differential abundance

To identify differentially abundant features, we first need to define
our contrasts of interest. Here, we will compare each tetraploid line
with the diploid (T1 vs D, T2 vs D, T3 vs D), and all tetraploids with
all diploids (All):

``` r

# Define pairwise contrasts: each tetraploid vs diploid
labs <- setNames(c("D", "T1", "T2", "T3"), levels(se_prot$group))
cont_pairwise <- pairwise_contrasts(
    levels = names(labs), ref = "Diploid", labels = labs
)
cont_pairwise
#>                      T1 vs D                      T2 vs D 
#> "`Tetraploid_1` - `Diploid`" "`Tetraploid_2` - `Diploid`" 
#>                      T3 vs D 
#> "`Tetraploid_3` - `Diploid`"

# Define 'All' contrast
cont_all <- ploidy_contrast(se_prot, test = "Tetraploid", ref = "Diploid")
cont_all
#>                                                                  All 
#> "(`Tetraploid_1` + `Tetraploid_2` + `Tetraploid_3`) / 3 - `Diploid`"

# Combine contrast sets into one
cons <- c(cont_pairwise, cont_all)
cons
#>                                                              T1 vs D 
#>                                         "`Tetraploid_1` - `Diploid`" 
#>                                                              T2 vs D 
#>                                         "`Tetraploid_2` - `Diploid`" 
#>                                                              T3 vs D 
#>                                         "`Tetraploid_3` - `Diploid`" 
#>                                                                  All 
#> "(`Tetraploid_1` + `Tetraploid_2` + `Tetraploid_3`) / 3 - `Diploid`"
```

Once we have defined all contrasts, we can get differential abundance
statistics using
[`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md).
Here, we will use different weights for each level of the `group`
variable in `colData`.

``` r

# Get DA stats and add `dataset` column
da_prot <- fit_limma(se_prot, cons, weights = "group")
#> Warning: Partial NA coefficients for 191 probe(s)
da_prot <- cbind(dataset = "Proteome", da_prot)

head(da_prot)
#>    dataset
#> 1 Proteome
#> 2 Proteome
#> 3 Proteome
#> 4 Proteome
#> 5 Proteome
#> 6 Proteome
#>                                                                    feature
#> 1                                             A0A178U6D3;A0A7G2FK87;Q9FG81
#> 2                                      A0A178U6W6;A0A178U930;F4KDK1;Q8RXT0
#> 3                A0A178U7E8;A0A5S9Y5A1;A0A654G1L4;A0A7G2FF25;A8MS48;Q8H0X5
#> 4                                             A0A178U7R3;A0A654G2L6;Q94K76
#> 5                           A0A178U860;A0A654G649;A0A7G2FEV2;F4KBJ3;Q9FFW9
#> 6 A0A178U8A6;A0A178UB39;A0A1P8BFY0;A0A5S9YAF8;A0A654G816;A0A7G2FE30;F4K4L3
#>   contrast       logFC  AveExpr       stat       pval      padj regulation
#> 1  T1 vs D  0.07128743 7.509616  0.2670702 0.79351689 0.9466899  Unchanged
#> 2  T1 vs D  0.17640235 5.994392  0.6230846 0.54462539 0.8567236  Unchanged
#> 3  T1 vs D  0.38572973 7.555777  1.1138004 0.28511479 0.7074872  Unchanged
#> 4  T1 vs D  0.29641887 5.624421  0.6628594 0.51875873 0.8439177  Unchanged
#> 5  T1 vs D -0.72216598 6.662398 -2.3999390 0.03172542 0.3703553  Unchanged
#> 6  T1 vs D  0.55147900 6.325953  2.2455377 0.04567872 0.4093619  Unchanged
#>   regulation_fc  da_class
#> 1     Unchanged Unchanged
#> 2     Unchanged Unchanged
#> 3     Unchanged Unchanged
#> 4     Unchanged Unchanged
#> 5     Unchanged Unchanged
#> 6     Unchanged Unchanged

# Count number of DA features
count_da(da_prot)
#>    dataset contrast n_tested Up (P only) Up (P + FC) Down (P only)
#> 1 Proteome  T1 vs D     3047           3           3             0
#> 2 Proteome  T2 vs D     3018          17          17             9
#> 3 Proteome  T3 vs D     3018          27          27            29
#> 4 Proteome      All     2980          21          20             8
#>   Down (P + FC)
#> 1             0
#> 2             9
#> 3            28
#> 4             8
```

We can also visualize results as volcano plots and barplots of DA
frequencies.

``` r

plot_volcano(da_prot)
```

![](ms_files/figure-html/prot_da_plots-1.png)

``` r

plot_da_freq(da_prot)
```

![](ms_files/figure-html/prot_da_plots-2.png)

Proteins that change consistently across tetraploid lines can be found
with
[`shared_across_contrasts()`](https://polyploidybii.github.io/pi3kit/reference/shared_across_contrasts.md),
which counts significant contrasts per reference line:

``` r

# Define contrast sets
tvd <- setNames(rep("D", 3), names(cons)[1:3])
tvd
#> T1 vs D T2 vs D T3 vs D 
#>     "D"     "D"     "D"

# Get DA features and add `direction` column
sig <- da_prot[da_prot$regulation != "Unchanged", ]
sig$direction <- sig$regulation

head(shared_across_contrasts(sig, "feature", contrast_sets = tvd))
#>                        feature direction n_D n_contrasts
#> 1            A0A178W4U8;Q8GWC7        Up   3           3
#> 2            A0A5S9XUT2;A8MRQ5        Up   3           3
#> 3                       Q93Z16        Up   3           3
#> 4 A0A178V191;A0A5S9XTF3;Q501G7      Down   2           2
#> 5                       O03983      Down   2           2
#> 6                       O04309      Down   2           2
#>                   contrasts
#> 1 T1 vs D, T2 vs D, T3 vs D
#> 2 T1 vs D, T2 vs D, T3 vs D
#> 3 T1 vs D, T2 vs D, T3 vs D
#> 4          T2 vs D, T3 vs D
#> 5          T2 vs D, T3 vs D
#> 6          T2 vs D, T3 vs D
```

### Differential detection

Proteins detected in some lines only cannot be tested for DA, so they
are tested for differential detection instead (on/off rule for
one-vs-one contrasts, and Fisher’s exact test for the pooled contrast):

``` r

# Test for differential detection
dd_prot <- test_detection(get_set(qf, "protein_filt"), cons, min_n = 3)
head(dd_prot)
#>                                                                    feature
#> 1                                      A0A178U6W6;A0A178U930;F4KDK1;Q8RXT0
#> 2 A0A178U8A6;A0A178UB39;A0A1P8BFY0;A0A5S9YAF8;A0A654G816;A0A7G2FE30;F4K4L3
#> 3            A0A178U8W0;A0A1P8BA81;A0A5S9YEZ1;A0A654GC64;A0A7G2FKY9;Q8LAJ4
#> 4                                             A0A178U9V9;A0A7G2FHK1;Q8L9M9
#> 5                       A0A178UA90;A0A5S9Y688;A0A654G358;A0A7G2FCY5;F4K9W6
#> 6                                                        A0A178UA96;Q9FIJ5
#>   contrast n_det_test n_det_ref n_test n_ref pval padj detection
#> 1  T1 vs D          3         3      3     3   NA   NA Unchanged
#> 2  T1 vs D          3         2      3     3   NA   NA Unchanged
#> 3  T1 vs D          2         3      3     3   NA   NA Unchanged
#> 4  T1 vs D          3         2      3     3   NA   NA Unchanged
#> 5  T1 vs D          2         3      3     3   NA   NA Unchanged
#> 6  T1 vs D          3         2      3     3   NA   NA Unchanged

# Visualize frequencies
plot_dd_freq(cbind(dataset = "Proteome", dd_prot))
```

![](ms_files/figure-html/prot_dd-1.png)

### Enrichment analyses

Before perform rank-based enrichment analyses with
[`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md)
and/or overrepresentation-based analyses with
[`run_ora()`](https://polyploidybii.github.io/pi3kit/reference/run_ora.md),
we will get gene IDs (AGI codes) that match our rownames (UniProt IDs).

``` r

# Replace UniProt IDs with AGI gene IDs in DA test table
agi <- rowData(se_prot)$agi
st <- da_prot[da_prot$contrast %in% c("All", "T1 vs D"), ]
st$agi <- agi[match(st$feature, rownames(se_prot))]
st <- st[!is.na(st$agi) & !duplicated(st[, c("contrast", "agi")]), ]
st$feature <- st$agi

head(st)
#>    dataset             feature contrast       logFC  AveExpr       stat
#> 1 Proteome           AT5G43830  T1 vs D  0.07128743 7.509616  0.2670702
#> 2 Proteome           AT5G58200  T1 vs D  0.17640235 5.994392  0.6230846
#> 3 Proteome AT5G16300;AT5G16660  T1 vs D  0.38572973 7.555777  1.1138004
#> 4 Proteome           AT5G18470  T1 vs D  0.29641887 5.624421  0.6628594
#> 5 Proteome AT5G35850;AT5G38520  T1 vs D -0.72216598 6.662398 -2.3999390
#> 6 Proteome AT5G41040;AT5G43100  T1 vs D  0.55147900 6.325953  2.2455377
#>         pval      padj regulation regulation_fc  da_class                 agi
#> 1 0.79351689 0.9466899  Unchanged     Unchanged Unchanged           AT5G43830
#> 2 0.54462539 0.8567236  Unchanged     Unchanged Unchanged           AT5G58200
#> 3 0.28511479 0.7074872  Unchanged     Unchanged Unchanged AT5G16300;AT5G16660
#> 4 0.51875873 0.8439177  Unchanged     Unchanged Unchanged           AT5G18470
#> 5 0.03172542 0.3703553  Unchanged     Unchanged Unchanged AT5G35850;AT5G38520
#> 6 0.04567872 0.4093619  Unchanged     Unchanged Unchanged AT5G41040;AT5G43100
```

Then, we can look for MapMan pathways significantly concentrated in the
top or bottom of a ranked list. Here, we will use moderated t statistics
as ranks.

``` r

# Load annotation
data(ath_mapman)

# Run GSEA
gsea_prot <- run_gsea(st, ath_mapman$t2g, ath_mapman$t2n, min_size = 10)

head(gsea_prot[order(gsea_prot$padj), c("contrast", "name", "NES", "padj")])
#>     contrast                                                              name
#> 160      All                                                  Solute transport
#> 1    T1 vs D                               Photosynthesis.photophosphorylation
#> 2    T1 vs D                                             Amino acid metabolism
#> 3    T1 vs D                                                    Photosynthesis
#> 161      All Clade-specific metabolism.Brassicaceae.glucosinolate biosynthesis
#> 162      All                                         Clade-specific metabolism
#>           NES         padj
#> 160  2.462359 3.232870e-06
#> 1    2.084808 7.720121e-06
#> 2   -1.933894 3.078667e-04
#> 3    1.806610 3.078667e-04
#> 161 -2.207727 8.431104e-04
#> 162 -2.195980 8.431104e-04
```

Overrepresentation analyses of up- and down-regulated proteins use
[`run_ora()`](https://polyploidybii.github.io/pi3kit/reference/run_ora.md),
with all tested proteins in each contrast as background:

``` r

# Perform ORA
ora_prot <- run_ora(st, ath_mapman$t2g, ath_mapman$t2n, min_size = 10)
head(ora_prot[, c("contrast", "direction", "name", "padj")])
#>   contrast direction
#> 1  T1 vs D        Up
#> 2      All        Up
#> 3      All        Up
#> 4      All        Up
#> 5      All        Up
#> 6      All        Up
#>                                                                                                                       name
#> 1                                                                                                     Protein modification
#> 2                                                                                                         Solute transport
#> 3                                                         Photosynthesis.photophosphorylation.photosystem II.PS-II complex
#> 4 Cell wall organisation.cell wall proteins.hydroxyproline-rich glycoprotein activities.arabinogalactan-protein activities
#> 5                                                                                      Photosynthesis.photophosphorylation
#> 6                                                                              Solute transport.carrier-mediated transport
#>           padj
#> 1 6.723532e-02
#> 2 1.899422e-06
#> 3 1.072781e-03
#> 4 1.154638e-02
#> 5 1.154638e-02
#> 6 1.154638e-02
```

## Metabolomics

### Pre-processing and DA

Metabolomics data are processed and analyzed in the same way (here, for
positive and negative modes) we processed proteomics data:

``` r

# Filter, log-transform, and normalize data
modes <- c("metab_pos", "metab_neg")
for(x in modes) {
    qf <- filter_by_group(qf, min_n = 2, i = x, name = paste0(x, "_filt"))
    qf <- logTransform(
        qf, base = 2, i = paste0(x, "_filt"),
        name = paste0(x, "_log")
    )
}
qf <- normalize_ms(qf, i = paste0(modes, "_log"), name = paste0(modes, "_norm"))
qf
#> An instance of class QFeatures (type: bulk) with 13 sets:
#> 
#>  [1] protein: SummarizedExperiment with 3243 rows and 12 columns 
#>  [2] metab_pos: SummarizedExperiment with 10463 rows and 12 columns 
#>  [3] metab_neg: SummarizedExperiment with 7567 rows and 12 columns 
#>  ...
#>  [11] metab_neg_log: SummarizedExperiment with 7565 rows and 12 columns 
#>  [12] metab_pos_norm: SummarizedExperiment with 10460 rows and 12 columns 
#>  [13] metab_neg_norm: SummarizedExperiment with 7565 rows and 12 columns

# Get `SummarizedExperiment` objects used for DA tests
se_metab <- lapply(
    setNames(paste0(modes, "_norm"), modes),
    function(x) get_set(qf, x)
)
se_metab
#> $metab_pos
#> class: SummarizedExperiment 
#> dim: 10460 12 
#> metadata(0):
#> assays(1): intensity
#> rownames(10460): pos_56 pos_60 ... pos_29921 pos_29923
#> rowData names(13): rt mz ... compound_key feature_id
#> colnames(12): D_01 D_02 ... T3_14 T3_15
#> colData names(5): sample_id ploidy line group rep_block
#> 
#> $metab_neg
#> class: SummarizedExperiment 
#> dim: 7565 12 
#> metadata(0):
#> assays(1): intensity
#> rownames(7565): neg_5 neg_6 ... neg_28610 neg_28706
#> rowData names(13): rt mz ... compound_key feature_id
#> colnames(12): D_01 D_02 ... T3_14 T3_15
#> colData names(5): sample_id ploidy line group rep_block

# Fit limma models and get DA test stats
da_metab <- do.call(rbind, lapply(modes, function(x) {
    st <- fit_limma(se_metab[[x]], cons, weights = "group")
    rd <- as.data.frame(rowData(se_metab[[x]]))
    cbind(dataset = x, st,
          rd[st$feature, c("compound_key", "annot_level", "rt", "ontology")])
}))
#> Warning: Partial NA coefficients for 7 probe(s)
#> Warning: Partial NA coefficients for 41 probe(s)

head(da_metab)
#>          dataset feature contrast      logFC   AveExpr       stat      pval
#> pos_56 metab_pos  pos_56  T1 vs D  1.0607531 12.477203  1.6086168 0.1298930
#> pos_60 metab_pos  pos_60  T1 vs D  0.1376475  9.219842  0.2124513 0.8348009
#> pos_79 metab_pos  pos_79  T1 vs D  0.9822701  7.742491  0.8444804 0.4125251
#> pos_83 metab_pos  pos_83  T1 vs D -0.3061606 10.332246 -0.4549475 0.6560851
#> pos_84 metab_pos  pos_84  T1 vs D  0.3240988  9.986174  0.7209247 0.4827590
#> pos_85 metab_pos  pos_85  T1 vs D -0.2566906 13.000001 -0.4144922 0.6847615
#>             padj regulation regulation_fc  da_class compound_key annot_level
#> pos_56 0.6274695  Unchanged     Unchanged Unchanged     CID:1176         MS1
#> pos_60 0.9700558  Unchanged     Unchanged Unchanged      CID:700         MS1
#> pos_79 0.8569341  Unchanged     Unchanged Unchanged     CID:1647         MS1
#> pos_83 0.9340258  Unchanged     Unchanged Unchanged    CID:31268         MS1
#> pos_84 0.8830213  Unchanged     Unchanged Unchanged    CID:31268         MS1
#> pos_85 0.9360994  Unchanged     Unchanged Unchanged    CID:31268         MS1
#>            rt          ontology
#> pos_56  6.379             Ureas
#> pos_60  6.172 1,2-aminoalcohols
#> pos_79  6.579          Nitriles
#> pos_83  6.325      Pyrrolidines
#> pos_84 24.707      Pyrrolidines
#> pos_85  7.383      Pyrrolidines

# Count number of DA features
count_da(da_metab)
#>     dataset contrast n_tested Up (P only) Up (P + FC) Down (P only)
#> 1 metab_neg  T1 vs D     7555          12          12            11
#> 2 metab_neg  T2 vs D     7535          20          20            21
#> 3 metab_neg  T3 vs D     7536          59          59           126
#> 4 metab_neg      All     7524          73          73           108
#> 5 metab_pos  T1 vs D    10455          17          17            73
#> 6 metab_pos  T2 vs D    10457          34          34           162
#> 7 metab_pos  T3 vs D    10456          48          48           180
#> 8 metab_pos      All    10453          42          42           178
#>   Down (P + FC)
#> 1            11
#> 2            21
#> 3           126
#> 4           108
#> 5            73
#> 6           162
#> 7           180
#> 8           178
```

Nothing in the chunk above is new: we used the same functions we used
for the proteomics data.

### From features to compounds

The same compound is often annotated in multiple features (adducts,
in-source fragments, isomers in different chromatographic peaks).
Features with the same annotation are grouped into putative analytes
(similar retention times and correlated abundances), and each analyte is
represented by a single feature (MS2-supported, then the most abundant
one). Compounds annotated in more than one peak are flagged as
ambiguous.

``` r

# Collapse features to analytes based on RT and abundance similarities
fg <- do.call(
    rbind, 
    lapply(se_metab, group_by_compound, diff_rt = 0.1, min_cor = 0.7)
)
head(fg) # features and their feature groups
#>               feature    feature_group
#> metab_pos.1  pos_9244 CID:10001497_1.1
#> metab_pos.2 pos_13735 CID:10006487_1.1
#> metab_pos.3 pos_13736 CID:10006487_2.1
#> metab_pos.4 pos_29118 CID:10008010_1.1
#> metab_pos.5 pos_15652 CID:10008761_1.1
#> metab_pos.6 pos_12837   CID:100274_1.1

ent <- collapse_to_entities(da_metab, fg)
head(ent)
#>     dataset   feature contrast      logFC   AveExpr       stat      pval
#> 1 metab_neg neg_11065  T1 vs D -0.2957606 11.178850 -0.4278775 0.6750483
#> 2 metab_neg neg_11066  T1 vs D  0.4924296 13.654401  0.8521920 0.4080095
#> 3 metab_neg neg_10318  T1 vs D  0.4913489 12.791056  0.8181810 0.4265399
#> 4 metab_neg neg_10317  T1 vs D -0.6531715  9.162962 -1.0063081 0.3308212
#> 5 metab_neg neg_14145  T1 vs D  1.1382004  9.684090  1.6370301 0.1232095
#> 6 metab_neg neg_14144  T1 vs D  0.2646912 10.195211  0.4588343 0.6531785
#>        padj regulation regulation_fc  da_class compound_key annot_level     rt
#> 1 0.9339845  Unchanged     Unchanged Unchanged CID:10006487         MS1 12.521
#> 2 0.8268540  Unchanged     Unchanged Unchanged CID:10006487         MS1 14.578
#> 3 0.8353521  Unchanged     Unchanged Unchanged   CID:100274         MS1  7.145
#> 4 0.7834613  Unchanged     Unchanged Unchanged   CID:100274         MS1 12.011
#> 5 0.5940967  Unchanged     Unchanged Unchanged CID:10031482         MS1  9.427
#> 6 0.9279360  Unchanged     Unchanged Unchanged CID:10031482         MS1  9.648
#>                              ontology    feature_group n_features n_peaks
#> 1                    Alpha carbolines CID:10006487_1.1          1       2
#> 2                    Alpha carbolines CID:10006487_2.1          1       2
#> 3 Tricarboxylic acids and derivatives   CID:100274_1.1          1       2
#> 4 Tricarboxylic acids and derivatives   CID:100274_2.1          1       2
#> 5            Flavonoid-3-O-glycosides CID:10031482_1.1          1       2
#> 6            Flavonoid-3-O-glycosides CID:10031482_2.1          1       2
#>   ambiguous     entity_key
#> 1      TRUE CID:10006487#1
#> 2      TRUE CID:10006487#2
#> 3      TRUE   CID:100274#1
#> 4      TRUE   CID:100274#2
#> 5      TRUE CID:10031482#1
#> 6      TRUE CID:10031482#2

# Check the number of ambiguous features in the 'All' contrast
table(ent$dataset[ent$contrast == "All"], ent$ambiguous[ent$contrast == "All"])
#>            
#>             FALSE TRUE
#>   metab_neg  1958 5413
#>   metab_pos  2523 7728

# Compounds detected in both modes: keep one mode per compound
ent_merged <- merge_modes(ent, datasets = modes, merged_name = "Metabolome")

head(ent_merged)
#>      dataset   feature contrast      logFC   AveExpr       stat      pval
#> 1 Metabolome neg_10318  T1 vs D  0.4913489 12.791056  0.8181810 0.4265399
#> 2 Metabolome neg_10317  T1 vs D -0.6531715  9.162962 -1.0063081 0.3308212
#> 3 Metabolome neg_14927  T1 vs D  1.0980094  9.765860  1.2829231 0.2197143
#> 4 Metabolome  neg_6007  T1 vs D  0.6572217 10.242128  1.0190006 0.3249603
#> 5 Metabolome  neg_6490  T1 vs D -0.1660936 10.327560 -0.2333729 0.8187454
#> 6 Metabolome neg_26244  T1 vs D -1.4205108  7.423956 -1.2845166 0.2191717
#>        padj regulation regulation_fc  da_class  compound_key annot_level     rt
#> 1 0.8353521  Unchanged     Unchanged Unchanged    CID:100274         MS1  7.145
#> 2 0.7834613  Unchanged     Unchanged Unchanged    CID:100274         MS1 12.011
#> 3 0.7066588  Unchanged     Unchanged Unchanged  CID:10031835         MS1 10.705
#> 4 0.7796993  Unchanged     Unchanged Unchanged      CID:1005         MS1  9.929
#> 5 0.9672528  Unchanged     Unchanged Unchanged CID:101007591         MS1 13.959
#> 6 0.7064545  Unchanged     Unchanged Unchanged CID:101007593         MS1  7.276
#>                              ontology     feature_group n_features n_peaks
#> 1 Tricarboxylic acids and derivatives    CID:100274_1.1          1       2
#> 2 Tricarboxylic acids and derivatives    CID:100274_2.1          1       2
#> 3                    Oligosaccharides  CID:10031835_1.1          1       1
#> 4                    Phosphate esters      CID:1005_1.1          1       1
#> 5             Halogenated fatty acids CID:101007591_1.1          1       1
#> 6             Halogenated fatty acids CID:101007593_1.1          1       4
#>   ambiguous      entity_key      mode
#> 1      TRUE    CID:100274#1 metab_neg
#> 2      TRUE    CID:100274#2 metab_neg
#> 3     FALSE    CID:10031835 metab_neg
#> 4     FALSE        CID:1005 metab_neg
#> 5     FALSE   CID:101007591 metab_neg
#> 6      TRUE CID:101007593#1 metab_neg
table(ent_merged$mode[ent_merged$contrast == "All"])
#> 
#> metab_neg metab_pos 
#>      6089      8838
```

### Compound class enrichment

Most metabolic features are not annotated, and only some of the
annotated ones have a compound class, so lists of DA compounds are
usually too short for overrepresentation analyses. Instead, compound
classes (MS-DIAL `ontology`) are tested with two complementary
approaches that use all measured compounds of each class: GSEA, a
*competitive* test, and fry, a *self-contained* test.

In both cases, the units of analysis are entities (unambiguous
compounds, one representative feature each; see above), so that the same
compound is not counted more than once in a class. Ambiguous compounds
(annotated in more than one peak) and compounds without a class are not
used.

``` r

# Keep unambiguous entities with a compound class
ok <- !ent_merged$ambiguous & !is.na(ent_merged$ontology)
ent <- ent_merged[ok, ]
ent$feature <- ent$entity_key

# Class-to-entity mappings (term = class, feature = entity)
t2g <- unique(data.frame(term = ent$ontology, feature = ent$entity_key))
head(t2g)
#>                                            term       feature
#> 1                              Oligosaccharides  CID:10031835
#> 2                              Phosphate esters      CID:1005
#> 3                       Halogenated fatty acids CID:101007591
#> 4                       Halogenated fatty acids CID:101007602
#> 5                                Glucosinolates CID:101155926
#> 6 Perfluorooctane sulfonic acid and derivatives CID:101225681
```

#### GSEA (competitive)

For each contrast,
[`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md)
ranks all entities by their moderated *t* statistics (from
[`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md),
i.e., fold changes scaled by their standard errors), from most increased
to most decreased in tetraploids relative to the diploid. It then asks
whether the members of each class are concentrated at the top or at the
bottom of this ranking, compared to entities of other classes (hence,
*competitive*):

- The enrichment score is the maximum deviation from zero of a running
  sum that walks down the ranked list, increasing at class members
  (weighted by their *t* statistics) and decreasing at non-members.
- The normalized enrichment score (NES) corrects the enrichment score
  for class size. Positive NES values indicate classes whose compounds
  tend to accumulate in tetraploids, and negative values indicate
  classes whose compounds tend to decrease.
- P-values are obtained by comparing enrichment scores to those of
  random sets of the same size (fgsea, via
  *[clusterProfiler](https://bioconductor.org/packages/3.22/clusterProfiler)*),
  and they are adjusted for multiple testing within each contrast.

Since the background is the set of ranked entities (here, unambiguous
entities with a class), a class is only significant if it changes
differently from the other classes. If most compounds increase in
tetraploids, a class in which all compounds increase by the same amount
is not enriched.

``` r

# Run GSEA
gsea_metab <- run_gsea(ent, t2g, min_size = 5)
nes_table(gsea_metab, contrasts = names(cons), top_n = 10)
#>                         term T1 vs D T2 vs D  T3 vs D     All
#> 1              Triterpenoids  -1.89*   -1.68 -2.14*** -2.01**
#> 2 2,2-dimethyl-1-benzopyrans   1.89*    1.30     1.56    1.54
```

#### fry (self-contained)

[`fry_sets()`](https://polyploidybii.github.io/pi3kit/reference/fry_sets.md)
uses *[limma](https://bioconductor.org/packages/3.22/limma)*’s `fry()`,
which asks whether the compounds of a class, as a group, change between
groups in a contrast, regardless of what happens to compounds of other
classes (hence, *self-contained*). Since it uses the abundances (and the
same linear model, contrasts, and sample weights as
[`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)),
it also accounts for correlations between compounds of the same class,
and it reports the direction of change (‘Up’ or ‘Down’) of each class.

[`fry_sets()`](https://polyploidybii.github.io/pi3kit/reference/fry_sets.md)
takes a `SummarizedExperiment` object, so we first create one with the
abundances of the representative feature of each entity (from the mode
chosen for each compound). Note that fry requires complete data, so only
entities with no missing values are used.

``` r

# Entity-level abundances (representative features)
rep_feat <- unique(ent_merged[ok, c("mode", "feature", "entity_key")])
m <- do.call(rbind, lapply(modes, function(x) {
    r <- rep_feat[rep_feat$mode == x, ]
    a <- assay(se_metab[[x]])[r$feature, , drop = FALSE]
    rownames(a) <- r$entity_key
    a
}))
se_ent <- SummarizedExperiment(
    assays = list(abundance = m), colData = colData(se_metab[[1]])
)
se_ent
#> class: SummarizedExperiment 
#> dim: 4220 12 
#> metadata(0):
#> assays(1): abundance
#> rownames(4220): CID:10001497 CID:10008010 ... CID:92122
#>   IK:FFDULTAFAQRACT
#> rowData names(0):
#> colnames(12): D_01 D_02 ... T3_14 T3_15
#> colData names(5): sample_id ploidy line group rep_block

fry_metab <- fry_sets(se_ent, cons, t2g, weights = "group", min_size = 5)
head(fry_metab[fry_metab$padj < 0.05, ], 10)
#>     contrast                       term size direction         pval        padj
#> 1    T1 vs D 2,2-dimethyl-1-benzopyrans    5        Up 4.703355e-05 0.009265608
#> 2    T1 vs D     Long-chain fatty acids   29      Down 2.095069e-04 0.020636431
#> 3    T1 vs D   Tyrosine and derivatives    6        Up 7.191944e-04 0.047227097
#> 198  T2 vs D    Linear diarylheptanoids   15      Down 2.780205e-04 0.040738607
#> 199  T2 vs D   Tyrosine and derivatives    6        Up 4.591938e-04 0.040738607
#> 200  T2 vs D       Coumaric acid esters    8      Down 7.862914e-04 0.040738607
#> 201  T2 vs D        Benzylisoquinolines    6        Up 8.271798e-04 0.040738607
#> 395  T3 vs D     Long-chain fatty acids   29      Down 6.626504e-05 0.013054213
#> 396  T3 vs D 2,2-dimethyl-1-benzopyrans    5        Up 1.412634e-04 0.013914446
#> 397  T3 vs D              Triterpenoids   60      Down 2.557430e-04 0.016793788
```

The two tests answer different questions, so they can give different
results. GSEA detects classes that change *more* than other compounds,
while fry detects classes that change at all, so fry often detects more
classes, especially when many compounds change in the same direction.
For instance, we can compare significant classes in the pooled contrast:

``` r

sig_gsea <- gsea_metab$term[gsea_metab$contrast == "All" &
                                gsea_metab$padj < 0.05]
sig_fry <- fry_metab$term[fry_metab$contrast == "All" &
                              fry_metab$padj < 0.05]
list(
    both = intersect(sig_gsea, sig_fry),
    gsea_only = setdiff(sig_gsea, sig_fry),
    fry_only = setdiff(sig_fry, sig_gsea)
)
#> $both
#> [1] "Triterpenoids"
#> 
#> $gsea_only
#> character(0)
#> 
#> $fry_only
#> [1] "2,2-dimethyl-1-benzopyrans" "Long-chain fatty acids"    
#> [3] "Tyrosine and derivatives"   "Androgens and derivatives" 
#> [5] "Indoles"
```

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
#>  [1] ggplot2_4.0.1               pi3kit_0.99.0              
#>  [3] QFeatures_1.20.0            MultiAssayExperiment_1.36.2
#>  [5] SummarizedExperiment_1.40.0 Biobase_2.70.0             
#>  [7] GenomicRanges_1.62.1        Seqinfo_1.0.0              
#>  [9] IRanges_2.44.0              S4Vectors_0.48.0           
#> [11] BiocGenerics_0.56.0         generics_0.1.4             
#> [13] MatrixGenerics_1.22.0       matrixStats_1.5.0          
#> [15] BiocStyle_2.38.0           
#> 
#> loaded via a namespace (and not attached):
#>   [1] RColorBrewer_1.1-3      rstudioapi_0.18.0       jsonlite_2.0.0         
#>   [4] tidydr_0.0.6            datawizard_1.5.0        magrittr_2.0.4         
#>   [7] ggtangle_0.1.1          estimability_1.5.1      farver_2.1.2           
#>  [10] rmarkdown_2.30          fs_1.6.6                ragg_1.5.0             
#>  [13] vctrs_0.7.1             memoise_2.0.1           ggtree_4.0.4           
#>  [16] effectsize_1.0.3        htmltools_0.5.9         S4Arrays_1.10.1        
#>  [19] BiocBaseUtils_1.12.0    SparseArray_1.10.8      gridGraphics_0.5-1     
#>  [22] sass_0.4.10             bslib_0.9.0             htmlwidgets_1.6.4      
#>  [25] desc_1.4.3              sandwich_3.1-1          plyr_1.8.9             
#>  [28] zoo_1.8-15              impute_1.84.0           emmeans_2.0.3          
#>  [31] cachem_1.1.0            igraph_2.2.1            lifecycle_1.0.5        
#>  [34] pkgconfig_2.0.3         gson_0.1.0              Matrix_1.7-4           
#>  [37] R6_2.6.1                fastmap_1.2.0           clue_0.3-67            
#>  [40] digest_0.6.39           aplot_0.2.9             enrichplot_1.30.4      
#>  [43] pcaMethods_2.2.0        ggnewscale_0.5.2        patchwork_1.3.2        
#>  [46] AnnotationDbi_1.72.0    DESeq2_1.50.2           textshaping_1.1.0      
#>  [49] RSQLite_2.4.5           labeling_0.4.3          polyclip_1.10-7        
#>  [52] httr_1.4.7              abind_1.4-8             compiler_4.5.2         
#>  [55] withr_3.0.2             fontquiver_0.2.1        bit64_4.6.0-1          
#>  [58] S7_0.2.1                BiocParallel_1.44.0     DBI_1.2.3              
#>  [61] ggforce_0.5.0           R.utils_2.13.0          MASS_7.3-65            
#>  [64] rappdirs_0.3.4          DelayedArray_0.36.0     tools_4.5.2            
#>  [67] otel_0.2.0              scatterpie_0.2.6        ape_5.8-1              
#>  [70] R.oo_1.27.1             glue_1.8.0              nlme_3.1-168           
#>  [73] GOSemSim_2.36.0         grid_4.5.2              cluster_2.1.8.1        
#>  [76] reshape2_1.4.5          fgsea_1.36.2            gtable_0.3.6           
#>  [79] R.methodsS3_1.8.2       tidyr_1.3.2             data.table_1.18.0      
#>  [82] XVector_0.50.0          ggrepel_0.9.6           pillar_1.11.1          
#>  [85] stringr_1.6.0           limma_3.66.0            yulab.utils_0.2.3      
#>  [88] gmm_1.9-1               splines_4.5.2           tweenr_2.0.3           
#>  [91] dplyr_1.1.4             treeio_1.34.0           lattice_0.22-5         
#>  [94] bit_4.6.0               tidyselect_1.2.1        fontLiberation_0.1.0   
#>  [97] GO.db_3.22.0            locfit_1.5-9.12         Biostrings_2.78.0      
#> [100] knitr_1.51              fontBitstreamVera_0.1.1 bookdown_0.46          
#> [103] ProtGenerics_1.42.0     imputeLCMD_2.1          xfun_0.56              
#> [106] statmod_1.5.1           stringi_1.8.7           lazyeval_0.2.2         
#> [109] ggfun_0.2.0             yaml_2.3.12             evaluate_1.0.5         
#> [112] codetools_0.2-19        gdtools_0.4.4           MsCoreUtils_1.22.1     
#> [115] tibble_3.3.1            qvalue_2.42.0           BiocManager_1.30.27    
#> [118] ggplotify_0.1.3         cli_3.6.5               xtable_1.8-4           
#> [121] parameters_0.30.0       systemfonts_1.3.4       jquerylib_0.1.4        
#> [124] dichromat_2.0-1         Rcpp_1.1.1              norm_1.0-11.1          
#> [127] coda_0.19-4.1           png_0.1-8               parallel_4.5.2         
#> [130] pkgdown_2.2.0           blob_1.3.0              clusterProfiler_4.18.4 
#> [133] bayestestR_0.20.0       DOSE_4.4.0              AnnotationFilter_1.34.0
#> [136] tidytree_0.4.7          mvtnorm_1.3-7           ggiraph_0.9.3          
#> [139] tmvtnorm_1.7            MsFeatures_1.18.0       scales_1.4.0           
#> [142] insight_1.7.0           purrr_1.2.1             crayon_1.5.3           
#> [145] rlang_1.1.7             cowplot_1.2.0           fastmatch_1.1-8        
#> [148] KEGGREST_1.50.0
```
