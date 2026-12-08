# Identify terms significant in multiple contrasts

Counts, for each item (e.g., feature or pathway) and, optionally,
direction, the number of contrasts in which it is significant, overall
and per set of contrasts (e.g., all tetraploid lines vs the same diploid
line).

## Usage

``` r
shared_across_contrasts(
  df,
  id_cols,
  contrast_sets = NULL,
  direction = "direction",
  directional = TRUE
)
```

## Arguments

- df:

  A data frame with significant items only, with one row per item and
  contrast, and columns `contrast` and `direction` (if
  `directional = TRUE`).

- id_cols:

  Names of the columns identifying items.

- contrast_sets:

  Optional named character vector mapping contrasts (names) to sets
  (values), e.g., `c("T1 vs D1" = "Ref: D1")`. Only contrasts in
  `contrast_sets` are used. If `NULL`, all contrasts are used and only
  total counts are returned.

- direction:

  Name of the column with directions.

- directional:

  Logical indicating whether to count items separately by direction.

## Value

A data frame with one row per item (and direction), sorted by decreasing
counts, with columns:

- The `id_cols` (character).

- `direction` (character; only if `directional = TRUE`): direction.

- `n_<set>` (integer; one column per set, only if `contrast_sets` is
  given): number of contrasts of the set in which the item is
  significant.

- `n_contrasts` (integer): total number of contrasts in which the item
  is significant.

- `contrasts` (character): contrasts in which the item is significant,
  separated by ', ' (with directions, e.g., 'A:Up, B:Down', if
  `directional = FALSE`).

## Examples

``` r
df <- data.frame(
    feature = c("a", "a", "a", "b"),
    contrast = c("T1 vs D1", "T2 vs D1", "T1 vs D2", "T1 vs D1"),
    direction = "Up"
)
sets <- c("T1 vs D1" = "D1", "T2 vs D1" = "D1", "T1 vs D2" = "D2")
shared_across_contrasts(df, "feature", contrast_sets = sets)
#>   feature direction n_D1 n_D2 n_contrasts                    contrasts
#> 1       a        Up    2    1           3 T1 vs D1, T2 vs D1, T1 vs D2
#> 2       b        Up    1    0           1                     T1 vs D1
```
