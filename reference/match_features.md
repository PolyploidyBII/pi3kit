# Match features between two data sets by m/z and retention time

For each feature in `x`, the closest feature in `y` (in retention time)
within `ppm` and `drt` is selected, and only mutual best matches are
kept. Useful to compare data sets processed with different software from
the same raw files.

## Usage

``` r
match_features(x, y, ppm = 10, drt = 0.1)
```

## Arguments

- x, y:

  Data frames with columns `feature`, `mz`, and `rt`.

- ppm:

  Maximum m/z difference (parts per million).

- drt:

  Maximum retention time difference.

## Value

A data frame with one row per pair of matched features, with columns:

- `feature_x` (character): feature ID in `x`.

- `feature_y` (character): feature ID in `y`.

## Examples

``` r
x <- data.frame(feature = c("a", "b"), mz = c(100, 200), rt = c(1, 2))
y <- data.frame(feature = c("A", "B"), mz = c(100.0005, 300),
    rt = c(1.05, 2))
match_features(x, y)
#>   feature_x feature_y
#> 1         a         A
```
