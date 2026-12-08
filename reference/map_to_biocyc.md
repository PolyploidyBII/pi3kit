# Map compounds to BioCyc compound IDs

Compounds are matched by PubChem CID, InChIKey skeleton (first block,
since BioCyc stores compounds in their physiological charge state), or
KEGG compound ID.

## Usage

``` r
map_to_biocyc(compounds, xrefs)
```

## Arguments

- compounds:

  Data frame with columns `compound_key`, `cid`, `inchikey`, and `kegg`
  (multiple KEGG IDs separated by ';').

- xrefs:

  Compound cross-references, with columns `id`, `pubchem`,
  `inchikey_block1`, and `kegg` (e.g., element `compounds` of
  [`pi3db::get_cyc()`](https://rdrr.io/pkg/pi3db/man/get_annotation.html)
  output).

## Value

A data frame with one row per matched compound and BioCyc compound, with
columns:

- `compound_key` (character): compound ID (from `compounds`).

- `biocyc_id` (character): BioCyc compound ID (column `id` of `xrefs`).

## Examples

``` r
cpd <- data.frame(compound_key = c("K1", "K2"), cid = c(5950, NA),
    inchikey = c(NA, "ONIBWKKTOPOVIA-UHFFFAOYSA-N"), kegg = c(NA, "C00148"))
xrefs <- data.frame(id = c("L-ALPHA-ALANINE", "PRO"),
    pubchem = c("5950", NA), inchikey_block1 = c(NA, "ONIBWKKTOPOVIA"),
    kegg = c("C00041", "C00148"))
map_to_biocyc(cpd, xrefs)
#>   compound_key       biocyc_id
#> 1           K1 L-ALPHA-ALANINE
#> 2           K2             PRO
```
