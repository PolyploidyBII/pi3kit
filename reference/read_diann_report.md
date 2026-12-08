# Read precursor quantities from a DIA-NN main report

Precursors are filtered with the same criteria used by DIA-NN for its
matrices (run-specific precursor q-value and global protein group
q-value \<= `qvalue`). Un-normalized quantities (`Precursor.Quantity`)
are used by default, so that normalization can be done in R.

## Usage

``` r
read_diann_report(
  file,
  coldata = NULL,
  qvalue = 0.01,
  quantity = "Precursor.Quantity",
  run_pattern = NULL,
  sample_id_col = "sample_id"
)
```

## Arguments

- file:

  Path to the main report (`report.parquet`, or `report.tsv` for DIA-NN
  \< 2.0).

- coldata:

  Optional data frame of sample metadata, with sample IDs in column
  `sample_id_col`.

- qvalue:

  Q-value cut-off.

- quantity:

  Quantity column.

- run_pattern:

  Optional regular expression with a capture group to extract sample IDs
  from run names. Default: run names are used.

- sample_id_col:

  Column of `coldata` with sample IDs.

## Value

A `SummarizedExperiment` object (precursors x runs), with precursor and
protein group information in rowData.

## Examples

``` r
if (FALSE) { # \dontrun{
se <- read_diann_report("report.parquet")
} # }
```
