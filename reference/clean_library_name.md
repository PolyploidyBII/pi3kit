# Remove library suffixes from SCIEX OS library hits

Remove library suffixes from SCIEX OS library hits

## Usage

``` r
clean_library_name(x)
```

## Arguments

- x:

  Character vector of library hits.

## Value

A character vector of compound names.

## Examples

``` r
clean_library_name("L-Serine (HR NIST) [Smart Confirmation]")
#> [1] "L-Serine"
```
