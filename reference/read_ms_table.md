# Read an abundance table in wide format

Generic reader for tables with one row per feature, feature metadata
columns, and one abundance column per sample (as exported by most MS
software). Sample columns are detected with `sample_pattern`; if it
contains a capture group, the group is used as sample ID; otherwise,
sample IDs are the base names of column names without extensions.

## Usage

``` r
read_ms_table(
  file,
  sample_pattern,
  coldata = NULL,
  id_col = NULL,
  prefix = NULL,
  meta_cols = NULL,
  skip = 0,
  sheet = 1,
  na = c("", "NA"),
  sample_id_col = "sample_id",
  assay_name = "intensity"
)
```

## Arguments

- file:

  Path to a delimited text (TSV, CSV) or Excel file.

- sample_pattern:

  Regular expression (Perl-compatible) matching sample columns.

- coldata:

  Optional data frame of sample metadata, with sample IDs in column
  `sample_id_col`. Sample columns are matched to rows of `coldata` by
  sample ID, and reordered to follow `coldata`. If `NULL`, a data frame
  with sample IDs only is created.

- id_col:

  Optional column with feature IDs. If `NULL`, IDs are row numbers.

- prefix:

  Optional prefix for feature IDs (e.g., `"pos"`).

- meta_cols:

  Feature metadata columns. Default: all columns that are not sample
  columns.

- skip:

  Number of lines to skip before the header.

- sheet:

  Sheet (Excel files).

- na:

  Strings interpreted as missing values.

- sample_id_col:

  Column of `coldata` with sample IDs.

- assay_name:

  Name of the assay.

## Value

A `SummarizedExperiment` object with abundances in assay `assay_name`,
cleaned feature metadata column names in rowData (lower case, with
underscores), and `coldata` in colData. Column names are the row names
of `coldata` (if any) or sample IDs.

## Examples

``` r
f <- system.file("extdata", "diann_pg_matrix.tsv", package = "pi3kit")
se <- read_ms_table(f, sample_pattern = "Prot\\.(\\d+)\\.wiff$",
    id_col = "Protein.Group")
se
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
