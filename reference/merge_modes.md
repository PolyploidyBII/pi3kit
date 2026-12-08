# Merge entity-level statistics from positive and negative ionization modes

For compounds detected in both modes, entities are taken from a single
mode: the mode with MS2-level support (if any), then the mode with fewer
peaks (less ambiguous), then the mode with the most abundant feature.
This choice does not depend on DA results, and it is the same for all
contrasts.

## Usage

``` r
merge_modes(compound_stats, datasets, merged_name = "merged")
```

## Arguments

- compound_stats:

  Entity-level statistics (see
  [`collapse_to_entities()`](https://polyploidybii.github.io/pi3kit/reference/collapse_to_entities.md))
  with columns `dataset`, `compound_key`, `entity_key`, `annot_level`,
  and `AveExpr`.

- datasets:

  Data sets (e.g., positive and negative modes) to merge.

- merged_name:

  Name of the merged data set.

## Value

A data frame with the rows of `compound_stats` for the selected mode of
each compound (one row per entity and contrast), with the same columns
as `compound_stats`, except that:

- `dataset` (character) is `merged_name`.

- `mode` (character; added) is the original data set (e.g., 'pos' or
  'neg').

## Examples

``` r
cs <- data.frame(dataset = c("pos", "neg", "neg"),
    compound_key = c("K1", "K1", "K2"), entity_key = c("K1", "K1", "K2"),
    annot_level = c("MS1", "MS2", "MS1"), AveExpr = c(10, 8, 9),
    contrast = "A")
merge_modes(cs, datasets = c("pos", "neg"))
#>   dataset compound_key entity_key annot_level AveExpr contrast mode
#> 1  merged           K1         K1         MS2       8        A  neg
#> 2  merged           K2         K2         MS1       9        A  neg
```
