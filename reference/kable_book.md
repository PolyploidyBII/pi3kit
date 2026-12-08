# Tables for Quarto/R Markdown books

Creates a LaTeX (PDF output) or HTML table, depending on the output
format. In PDF output, the first column is wrapped to `term_width`, and
the table uses a small font and `longtable`.

## Usage

``` r
kable_book(df, term_width = "7.5cm", linesep = "")
```

## Arguments

- df:

  A data frame.

- term_width:

  Width of the first column in PDF output.

- linesep:

  Separators between rows (see
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html)).

## Value

A `knit_asis` object.

## Examples

``` r
if (requireNamespace("knitr", quietly = TRUE)) {
    kable_book(data.frame(term = c("a", "b"), n = 1:2))
}
#> [1] "<table>\n <thead>\n  <tr>\n   <th style=\"text-align:left;\"> term </th>\n   <th style=\"text-align:right;\"> n </th>\n  </tr>\n </thead>\n<tbody>\n  <tr>\n   <td style=\"text-align:left;\"> a </td>\n   <td style=\"text-align:right;\"> 1 </td>\n  </tr>\n  <tr>\n   <td style=\"text-align:left;\"> b </td>\n   <td style=\"text-align:right;\"> 2 </td>\n  </tr>\n</tbody>\n</table>"
#> attr(,"format")
#> [1] "html"
#> attr(,"class")
#> [1] "knit_asis"
#> attr(,"knit_cacheable")
#> [1] NA
```
