# Collapse annotated features to compound entities

An entity is a compound annotation within a feature group (see
[`group_by_compound()`](https://polyploidybii.github.io/pi3kit/reference/group_by_compound.md)).
If a compound is supported by MS2 in at least one feature group, feature
groups with only MS1-level annotations for the same compound are
discarded. Within each entity, the feature annotated at the MS2 level is
kept (if any), followed by the most abundant one. Compounds annotated in
more than one feature group (i.e., more than one chromatographic peak)
are flagged as ambiguous. None of these choices depend on DA results.

## Usage

``` r
collapse_to_entities(da_stats, feature_groups)
```

## Arguments

- da_stats:

  Feature-level DA statistics with columns `feature`, `contrast`,
  `compound_key`, `annot_level` (`"MS2"`, `"MS1"`, or `"none"`),
  `AveExpr`, and `rt` (optionally, `dataset`).

- feature_groups:

  Output of
  [`group_by_compound()`](https://polyploidybii.github.io/pi3kit/reference/group_by_compound.md).

## Value

A data frame with one row per entity and contrast (the representative
feature of each entity), with all columns of `da_stats` plus:

- `feature_group` (character): feature group (from `feature_groups`).

- `n_features` (integer): number of features in the entity.

- `n_peaks` (integer): number of entities (chromatographic peaks) for
  the same compound.

- `ambiguous` (logical): whether the compound has more than one entity.

- `entity_key` (character): entity ID (`compound_key`, followed by '#',
  ordered by retention time, for ambiguous compounds).

## Examples

``` r
da <- data.frame(
    feature = c("f1", "f2", "f3"), contrast = "A",
    compound_key = c("K1", "K1", "K1"), annot_level = c("MS2", "MS1", "MS1"),
    AveExpr = c(10, 12, 9), rt = c(1, 1.02, 5), logFC = c(1, 1.1, -1)
)
fg <- data.frame(feature = c("f1", "f2", "f3"),
    feature_group = c("K1_1.1", "K1_1.1", "K1_2.1"))
collapse_to_entities(da, fg)
#>   feature contrast compound_key annot_level AveExpr rt logFC feature_group
#> 1      f1        A           K1         MS2      10  1     1        K1_1.1
#>   n_features n_peaks ambiguous entity_key
#> 1          2       1     FALSE         K1
```
