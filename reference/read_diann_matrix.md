# Read DIA-NN matrices

Reads DIA-NN output matrices (e.g., `report.pg_matrix.tsv`,
`report.pr_matrix.tsv`, or Excel exports of them), in which sample
columns are raw file paths.

## Usage

``` r
read_diann_matrix(
  file,
  coldata = NULL,
  sample_pattern = "\\.(?:d|raw|wiff|mzML|dia)$",
  id_col = "Protein.Group",
  sample_id_col = "sample_id",
  ...
)
```

## Arguments

- file:

  Path to a delimited text (TSV, CSV) or Excel file.

- coldata:

  Optional data frame of sample metadata, with sample IDs in column
  `sample_id_col`. Sample columns are matched to rows of `coldata` by
  sample ID, and reordered to follow `coldata`. If `NULL`, a data frame
  with sample IDs only is created.

- sample_pattern:

  Regular expression (Perl-compatible) matching sample columns.

- id_col:

  Column with feature IDs (`"Protein.Group"` for protein group matrices;
  `"Precursor.Id"` for precursor matrices).

- sample_id_col:

  Column of `coldata` with sample IDs.

- ...:

  Additional arguments passed to
  [`read_ms_table()`](https://polyploidybii.github.io/pi3kit/reference/read_ms_table.md).

## Value

A `SummarizedExperiment` object (see
[`read_ms_table()`](https://polyploidybii.github.io/pi3kit/reference/read_ms_table.md)).

## Examples

``` r
f <- system.file("extdata", "diann_pg_matrix.tsv", package = "pi3kit")
read_diann_matrix(f, sample_pattern = "Prot\\.(\\d+)\\.wiff$")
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
