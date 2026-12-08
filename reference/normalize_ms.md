# Normalize MS data in a QFeatures object

Normalizes log-scale abundances with reference-based median
normalization (`method = "ref_median"`), or with
[`QFeatures::normalize()`](https://rformassspectrometry.github.io/QFeatures/reference/QFeatures-processing.html)
(all other methods, e.g., `"center.median"`; see
[`MsCoreUtils::normalizeMethods()`](https://rdrr.io/pkg/MsCoreUtils/man/normalize.html)).

## Usage

``` r
normalize_ms(qf, i, name, method = "ref_median")
```

## Arguments

- qf:

  A `QFeatures` object.

- i:

  Name(s) of the set(s) to normalize (log-scale data).

- name:

  Name(s) of the new set(s).

- method:

  Normalization method.

## Value

A `QFeatures` object with additional (linked) sets.

## Details

In reference-based median normalization, the normalization factor of
each sample is the median difference between its log-scale values and a
reference profile (the feature-wise median across samples), computed
over features observed in that sample. Factors are subtracted from
log-scale values. On the log scale, this is equivalent to probabilistic
quotient normalization (PQN) with the median profile as reference. In
contrast to median centering, it is not biased when samples differ in
depth (in low-depth samples, only abundant features are detected, so
median centering would shift these samples downwards).

## Examples

``` r
data(ms_ath)
qf <- QFeatures::zeroIsNA(ms_ath, i = "protein")
qf <- QFeatures::logTransform(qf, base = 2, i = "protein",
    name = "protein_log")
qf <- normalize_ms(qf, i = "protein_log", name = "protein_norm")
qf
#> An instance of class QFeatures (type: bulk) with 5 sets:
#> 
#>  [1] protein: SummarizedExperiment with 3243 rows and 12 columns 
#>  [2] metab_pos: SummarizedExperiment with 10463 rows and 12 columns 
#>  [3] metab_neg: SummarizedExperiment with 7567 rows and 12 columns 
#>  [4] protein_log: SummarizedExperiment with 3243 rows and 12 columns 
#>  [5] protein_norm: SummarizedExperiment with 3243 rows and 12 columns 
```
