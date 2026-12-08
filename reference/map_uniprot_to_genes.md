# Map protein groups to genes

Maps protein groups (e.g., from DIA-NN) to gene IDs using (i) gene IDs
matching `gene_pattern` in a gene column (if given), (ii)
UniProt-to-gene conversions for the leading accessions of each group,
and (iii) for groups not mapped otherwise, all accessions in the group.

## Usage

``` r
map_uniprot_to_genes(
  groups,
  conv,
  group_col = "Protein.Group",
  ids_col = NULL,
  genes_col = NULL,
  gene_pattern = NULL,
  sep = ";"
)
```

## Arguments

- groups:

  A data frame with protein groups (one per row).

- conv:

  A data frame with columns `uniprot` and `gene` (UniProt-to-gene
  conversions, e.g., from PLAZA with
  [`rplaza::get_id_conversions()`](https://rdrr.io/pkg/rplaza/man/get_id_conversions.html)).

- group_col:

  Column with protein group IDs (leading accessions, separated by
  `sep`).

- ids_col:

  Optional column with all accessions of each group.

- genes_col:

  Optional column with gene names/IDs.

- gene_pattern:

  Regular expression to extract gene IDs from `genes_col` (after
  conversion to upper case).

- sep:

  Separator of accessions.

## Value

A data frame with one row per protein group and gene, with columns:

- `protein_group` (character): protein group ID (from `group_col`).

- `gene` (character): gene ID.

- `source` (character): column used for the mapping (`genes_col`,
  `group_col`, or `ids_col`).

## Examples

``` r
groups <- data.frame(pg = c("P1;P2", "P3"), ids = c("P1;P2", "P3;P4"),
    genes = c("AT1G01010", NA))
conv <- data.frame(uniprot = "P4", gene = "AT1G01020")
map_uniprot_to_genes(groups, conv, group_col = "pg", ids_col = "ids",
    genes_col = "genes", gene_pattern = "AT[1-5CM]G\\d{5}")
#>   protein_group      gene source
#> 1         P1;P2 AT1G01010  genes
#> 2            P3 AT1G01020    ids
```
