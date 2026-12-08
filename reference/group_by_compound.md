# Group features with the same compound annotation into analytes

For each compound annotation, features are grouped with MsFeatures if
they have similar retention times (chained grouping, i.e., features
within `diff_rt` of any group member) and, within these groups,
correlated abundances across samples (Pearson's r \>= `min_cor`). Each
feature group is a putative analyte (e.g., adducts and in-source
fragments of the same chromatographic peak).

## Usage

``` r
group_by_compound(se, assay = 1, diff_rt = 0.1, min_cor = 0.7)
```

## Arguments

- se:

  A `SummarizedExperiment` object with rowData columns `rt`,
  `compound_key` (compound identifier, e.g., InChIKey), and
  `annot_level` (`"none"` for unannotated features).

- assay:

  Assay name or index (log-scale abundances).

- diff_rt:

  Maximum retention time difference (same unit as `rt`).

- min_cor:

  Minimum correlation of abundances.

## Value

A data frame with one row per annotated feature, with columns:

- `feature` (character): feature ID.

- `feature_group` (character): feature group ID, as
  '\<compound_key\>\_.'.

## Examples

``` r
if (requireNamespace("MsFeatures", quietly = TRUE)) {
    data(ms_ath)
    se <- ms_ath[["metab_pos"]]
    SummarizedExperiment::assay(se) <- log2(SummarizedExperiment::assay(se))
    fg <- group_by_compound(se[seq_len(300), ])
    head(fg)
}
#>   feature feature_group
#> 1 pos_179  CID:1004_1.1
#> 2 pos_178  CID:1004_2.1
#> 3 pos_177  CID:1004_3.1
#> 4 pos_180  CID:1004_4.1
#> 5 pos_176  CID:1004_5.1
#> 6 pos_803  CID:1015_1.1
```
