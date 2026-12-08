# Read Compound Discoverer results

Read Compound Discoverer results

## Usage

``` r
read_compound_discoverer(
  file,
  coldata = NULL,
  sample_pattern = "^Group Area: (.+)$",
  prefix = "cd",
  sheet = "Compounds",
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

- prefix:

  Optional prefix for feature IDs (e.g., `"pos"`).

- sheet:

  Sheet (Excel files).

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
if (FALSE) { # \dontrun{
se <- read_compound_discoverer("CD.xlsx", prefix = "cd")
} # }
```
