# MapMan gene sets for A. thaliana

MapMan bins of *A. thaliana* genes (AGI codes) from PLAZA Dicots 5.0,
propagated to parent bins, in the format used by enrichment functions
(see
[`run_gsea()`](https://polyploidybii.github.io/pi3kit/reference/run_gsea.md)
and
[`run_ora()`](https://polyploidybii.github.io/pi3kit/reference/run_ora.md)).
Annotation for this and other species and databases is available in the
pi3db data package.

## Usage

``` r
data(ath_mapman)
```

## Format

A list with elements `t2g` (data frame with columns term and gene) and
`t2n` (data frame with columns term and name).

## Source

PLAZA Dicots 5.0, from `pi3db::get_mapman("ath")`. See
`system.file("scripts", "make-data.R", package = "pi3kit")`.

## Examples

``` r
data(ath_mapman)
head(ath_mapman$t2g)
#>       term      gene
#> 1       15 AT1G01030
#> 2     15.5 AT1G01030
#> 3   15.5.5 AT1G01030
#> 4 15.5.5.3 AT1G01030
#> 5       16 AT1G01040
#> 6     16.9 AT1G01040
```
