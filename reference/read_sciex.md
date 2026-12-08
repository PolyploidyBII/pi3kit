# Read SCIEX OS (Analytics) results

Results are in long format (one row per component and sample). Only
quantifier ions are used (qualifiers are other ions of the same
components). Library hits are assigned per sample, so each component is
annotated with the hit with the highest library score across samples.

## Usage

``` r
read_sciex(
  file,
  sample_pattern,
  coldata = NULL,
  prefix = "sciex",
  sample_id_col = "sample_id"
)
```

## Arguments

- file:

  Path to the SCIEX OS results table (Excel or TSV).

- sample_pattern:

  Regular expression with a capture group to extract sample IDs from the
  'Sample Name' column.

- coldata:

  Optional data frame of sample metadata.

- prefix:

  Prefix of feature IDs.

- sample_id_col:

  Column of `coldata` with sample IDs.

## Value

A `SummarizedExperiment` object (see
[`read_ms_table()`](https://polyploidybii.github.io/pi3kit/reference/read_ms_table.md)),
with rowData columns `component`, `mz`, `rt`, `expected_rt`, `adduct`,
`library_score`, and `library_hit`.

## Examples

``` r
if (FALSE) { # \dontrun{
se <- read_sciex("Analytics_pos.xlsx", "met\\.(\\d+)$", prefix = "pos")
} # }
```
