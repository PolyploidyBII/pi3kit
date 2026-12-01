
#' Tables for Quarto/R Markdown books
#'
#' Creates a LaTeX (PDF output) or HTML table, depending on the output
#' format. In PDF output, the first column is wrapped to `term_width`, and
#' the table uses a small font and `longtable`.
#'
#' @param df A data frame.
#' @param term_width Width of the first column in PDF output.
#' @param linesep Separators between rows (see [knitr::kable()]).
#'
#' @return A `knit_asis` object.
#'
#' @export
#' @examples
#' if (requireNamespace("knitr", quietly = TRUE)) {
#'     kable_book(data.frame(term = c("a", "b"), n = 1:2))
#' }
kable_book <- function(df, term_width = "7.5cm", linesep = "") {
    .require("knitr", "create tables")
    latex <- knitr::is_latex_output()
    tab <- knitr::kable(
        df, format = if (latex) "latex" else "html", booktabs = TRUE,
        longtable = TRUE, row.names = FALSE, linesep = linesep,
        align = c(if (latex) paste0("p{", term_width, "}") else "l",
                  rep("r", ncol(df) - 1))
    )
    if (latex) {
        tab <- paste0("\\begingroup\\footnotesize\n", tab, "\n\\endgroup\n")
    }
    knitr::asis_output(tab)
}
