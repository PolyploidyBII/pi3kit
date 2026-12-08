# Fit DESeq2 models and extract tidy statistics

Fits negative binomial GLMs with DESeq2 using a cell-means design
(`~ 0 + group`, plus optional fixed blocking effects. Size factors
stored in the colData column `sizeFactor` (e.g., from
[`add_size_factors()`](https://polyploidybii.github.io/pi3kit/reference/add_size_factors.md)
or
[`split_rnaseq_normalizations()`](https://polyploidybii.github.io/pi3kit/reference/split_rnaseq_normalizations.md))
are used as they are, so the same function can be used for library size-
and spike-in-normalized data.

## Usage

``` r
fit_deseq2(
  se,
  contrasts,
  assay = "counts",
  group_col = "group",
  block_cols = NULL,
  shrink = FALSE,
  lfc = log2(1.5),
  alpha = 0.05,
  BPPARAM = SerialParam(),
  ...
)
```

## Arguments

- se:

  A `SummarizedExperiment` object with raw counts.

- contrasts:

  Named character vector of contrasts: linear combinations of group
  levels (e.g., `"Tetraploid_1 - Diploid"`, or
  `"(Tetraploid_1 + Tetraploid_2) / 2 - Diploid"`), named by contrast
  labels (e.g., `"T1 vs D"`). Group names that are not syntactic (e.g.,
  `"2x_2C"`) can be used as they are, or quoted with backticks. See
  [`pairwise_contrasts()`](https://polyploidybii.github.io/pi3kit/reference/pairwise_contrasts.md)
  and
  [`ploidy_contrast()`](https://polyploidybii.github.io/pi3kit/reference/ploidy_contrast.md).

- assay:

  Name or index of the count assay.

- group_col:

  Name of the colData column with groups.

- block_cols:

  Optional colData columns with fixed blocking effects.

- shrink:

  Logical indicating whether to shrink log2 fold changes with
  [`DESeq2::lfcShrink()`](https://rdrr.io/pkg/DESeq2/man/lfcShrink.html)
  (`type = "ashr"`; requires the ashr package). P-values are not
  affected.

- lfc, alpha:

  Log2 fold change and adjusted P-value cut-offs used to classify
  features (see Value). `alpha` is also used for independent filtering.

- BPPARAM:

  A `BiocParallelParam` object. Default: serial execution, to keep
  memory usage low.

- ...:

  Additional arguments passed to
  [`DESeq2::results()`](https://rdrr.io/pkg/DESeq2/man/results.html).

## Value

A data frame with one row per tested gene and contrast (the same schema
as
[`fit_limma()`](https://polyploidybii.github.io/pi3kit/reference/fit_limma.md)
output, plus `baseMean`), with columns:

- `feature` (character): feature ID (row names of `se`).

- `contrast` (factor): contrast name, with levels in the order of
  `contrasts`.

- `logFC` (numeric): log2 fold change.

- `AveExpr` (numeric): log2(`baseMean` + 1).

- `stat` (numeric): Wald statistic (`NA` if `shrink = TRUE`).

- `pval` (numeric): P-value.

- `padj` (numeric): Benjamini-Hochberg adjusted P-value, with
  independent filtering (`NA` for genes removed by independent
  filtering).

- `baseMean` (numeric): mean of normalized counts across all samples.

- `regulation` (character): 'Up', 'Down', or 'Unchanged', based on
  `padj` \< `alpha` only.

- `regulation_fc` (character): 'Up', 'Down', or 'Unchanged', based on
  `padj` \< `alpha` and \|`logFC`\| \>= `lfc`.

- `da_class` (factor): combined class: 'Up (P + FC)', 'Up (P; small
  FC)', 'Down (P; small FC)', 'Down (P + FC)', or 'Unchanged'.

Genes with missing P-values (e.g., all-zero counts or Cook's distance
outliers) are removed.

## Examples

``` r
data(rnaseq_ath)
se <- split_rnaseq_normalizations(rnaseq_ath)$libsize
se <- filter_low_counts(se[, se$genotype == "C"], min_prop = 0.5)
se <- se[seq_len(500), ]
res <- fit_deseq2(se, pairwise_contrasts(c("C2x", "C4x")),
    group_col = "genotype_ploidy")
count_da(res)
#>     contrast n_tested Up (P only) Up (P + FC) Down (P only) Down (P + FC)
#> 1 C4x vs C2x      499           6           6             1             1
```
