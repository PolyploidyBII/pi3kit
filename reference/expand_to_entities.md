# Expand compound-level sets to entities

Expand compound-level sets to entities

## Usage

``` r
expand_to_entities(t2g, entities)
```

## Arguments

- t2g:

  Data frame with columns `term` and `compound_key`.

- entities:

  Data frame with columns `compound_key` and `entity_key`.

## Value

A data frame with one row per term and entity, with columns:

- `term` (same type as in `t2g`): term ID.

- `entity_key` (same type as in `entities`): entity ID.

## Examples

``` r
t2g <- data.frame(term = "P1", compound_key = c("K1", "K2"))
ent <- data.frame(compound_key = c("K1", "K1"),
    entity_key = c("K1#1", "K1#2"))
expand_to_entities(t2g, ent)
#>   term entity_key
#> 1   P1       K1#1
#> 2   P1       K1#2
```
