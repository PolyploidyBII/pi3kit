# Read MS-DIAL alignment tables

MS-DIAL alignment exports have metadata rows (class, file type,
injection order, batch) above the header (`skip = 4`), and empty
annotations encoded as 'null'. Summary columns (e.g., average and SD)
are excluded if they do not match `sample_pattern`.

## Usage

``` r
read_msdial(
  file,
  sample_pattern,
  coldata = NULL,
  prefix = NULL,
  skip = 4,
  sample_id_col = "sample_id",
  ...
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

- prefix:

  Optional prefix for feature IDs (e.g., `"pos"`).

- skip:

  Number of lines to skip before the header.

- sample_id_col:

  Column of `coldata` with sample IDs.

- ...:

  Additional arguments passed to
  [`read_ms_table()`](https://polyploidybii.github.io/pi3kit/reference/read_ms_table.md).

## Value

A `SummarizedExperiment` object (see
[`read_ms_table()`](https://polyploidybii.github.io/pi3kit/reference/read_ms_table.md)),
with feature IDs '\_'.

## Examples

``` r
f <- system.file("extdata", "msdial_pos.tsv", package = "pi3kit")
se <- read_msdial(f, sample_pattern = "met\\.(\\d+)$", prefix = "pos")
head(SummarizedExperiment::rowData(se)[, c("rt", "mz", "metabolite_name")])
#> DataFrame with 6 rows and 3 columns
#>              rt        mz metabolite_name
#>       <numeric> <numeric>     <character>
#> pos_0     9.982   50.0144         Unknown
#> pos_1     5.471   50.9867         Unknown
#> pos_2    25.315   50.9876         Unknown
#> pos_3    25.306   51.9844         Unknown
#> pos_4     5.459   51.9853         Unknown
#> pos_5    24.353   53.0016         Unknown
```
