# Simulate MS-like log-abundance data

Simulates log2 abundances for a design with diploid and tetraploid lines
(groups nested in ploidy levels), with differentially abundant features,
group-specific variances, and missing values (more likely for
low-abundance features). Useful for examples and tests.

## Usage

``` r
sim_se(
  n_features = 300,
  groups = c(D1 = "2x", D2 = "2x", T1 = "4x", T2 = "4x"),
  n_reps = 3,
  prop_da = 0.2,
  sd_group = c(0.3, 0.3, 0.6, 0.3),
  prop_na = 0.05,
  seed = 123
)
```

## Arguments

- n_features:

  Number of features.

- groups:

  Named character vector mapping groups to ploidy levels.

- n_reps:

  Number of replicates per group.

- prop_da:

  Proportion of features with ploidy effects.

- sd_group:

  Named numeric vector of within-group SDs (recycled).

- prop_na:

  Approximate proportion of missing values.

- seed:

  Random seed.

## Value

A `SummarizedExperiment` object with assay `intensity` (log2 abundances)
and colData columns `group`, `ploidy`, and `rep_block`. Features with
true ploidy effects are flagged in rowData column `is_da`.

## Examples

``` r
se <- sim_se()
se
#> class: SummarizedExperiment 
#> dim: 300 12 
#> metadata(0):
#> assays(1): intensity
#> rownames(300): F0001 F0002 ... F0299 F0300
#> rowData names(1): is_da
#> colnames(12): D1_1 D1_2 ... T2_2 T2_3
#> colData names(3): group ploidy rep_block
```
