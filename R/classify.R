
#' Levels of differential abundance classes
#'
#' @return A character vector with the levels of the `da_class` column
#'   created by [add_da_classes()].
#'
#' @export
#' @examples
#' da_levels()
da_levels <- function() {
    c("Up (P + FC)", "Up (P; small FC)", "Down (P; small FC)",
      "Down (P + FC)", "Unchanged")
}

#' Color palettes used in pi3kit plots
#'
#' @return A list of named character vectors with colors for
#'   differential abundance classes (`da`), criteria (`criterion`),
#'   detection changes (`detection`), directions (`direction`), and
#'   diverging scales (`diverging`: low, mid, high).
#'
#' @export
#' @examples
#' pi3_palettes()$da
pi3_palettes <- function() {
    list(
        da = c(
            "Up (P + FC)" = "firebrick", "Up (P; small FC)" = "#F4A3A3",
            "Down (P; small FC)" = "#9DBBEA", "Down (P + FC)" = "#1F4E9C",
            "Unchanged" = "gray85"
        ),
        criterion = c(
            "Up (P only)" = "#F4A3A3", "Up (P + FC)" = "firebrick",
            "Down (P only)" = "#9DBBEA", "Down (P + FC)" = "#1F4E9C"
        ),
        detection = c(Gained = "firebrick", Lost = "cornflowerblue"),
        direction = c(Up = "firebrick", Down = "#1F4E9C"),
        diverging = c(low = "cornflowerblue", mid = "white",
                      high = "firebrick")
    )
}

#' Classify features based on adjusted P-values and fold changes
#'
#' Features are classified with two criteria: adjusted P-value only
#' (column `regulation`), and adjusted P-value + fold change (column
#' `regulation_fc`). Features passing the second criterion are a subset of
#' those passing the first. Column `da_class` shows the strictest criterion
#' passed by each feature (e.g., 'Up (P + FC)' passes both, and
#' 'Up (P; small FC)' passes the P-value cut-off only), and is used to
#' color points in plots.
#'
#' @param stats A data frame with columns `logFC` and `padj`.
#' @param lfc Minimum absolute log2 fold change for `regulation_fc`.
#'   Default: `log2(1.5)`, i.e., 1.5-fold changes.
#' @param alpha Cut-off for adjusted P-values.
#'
#' @return `stats` (as a data frame) with three additional columns:
#'   - `regulation` (character): 'Up', 'Down', or 'Unchanged', based on
#'     `padj` < `alpha` only (features with
#'     missing `padj` are 'Unchanged').
#'   - `regulation_fc` (character): 'Up', 'Down', or 'Unchanged', based on
#'     `padj` < `alpha` and |`logFC`| >= `lfc`.
#'   - `da_class` (factor): combined class, with levels [da_levels()].
#'
#'   Existing columns with these names are replaced.
#'
#' @export
#' @examples
#' df <- data.frame(logFC = c(2, 0.2, -1, 0), padj = c(0.01, 0.01, 0.2, 1))
#' add_da_classes(df)
add_da_classes <- function(stats, lfc = log2(1.5), alpha = 0.05) {
    sig <- !is.na(stats$padj) & stats$padj < alpha
    reg <- ifelse(sig & stats$logFC > 0, "Up",
                  ifelse(sig & stats$logFC < 0, "Down", "Unchanged"))
    reg_fc <- ifelse(reg == "Up" & stats$logFC >= lfc, "Up",
                     ifelse(reg == "Down" & stats$logFC <= -lfc, "Down",
                            "Unchanged"))
    cls <- ifelse(reg_fc != "Unchanged", paste(reg, "(P + FC)"),
                  ifelse(reg != "Unchanged", paste(reg, "(P; small FC)"),
                         "Unchanged"))
    stats$regulation <- reg
    stats$regulation_fc <- reg_fc
    stats$da_class <- factor(cls, levels = da_levels())
    stats
}

#' Count differentially abundant features per criterion
#'
#' 'P only' counts all features with adjusted P-values below the cut-off,
#' and 'P + FC' counts those that also pass the fold change cut-off, so
#' 'P + FC' is always a subset of 'P only'.
#'
#' @param da_stats A data frame created by [add_da_classes()] (e.g., the
#'   `stats` element of [fit_limma()] output, or [fit_deseq2()] output).
#' @param by Grouping columns. Columns not present in `da_stats` are
#'   ignored.
#'
#' @return A data frame with one row per group, with columns:
#'   - The `by` columns present in `da_stats` (same types as in
#'     `da_stats`).
#'   - `n_tested` (integer): number of features tested.
#'   - `Up (P only)`, `Down (P only)` (integer): number of features with
#'     `regulation` 'Up' or 'Down' (adjusted P-value below the cut-off).
#'   - `Up (P + FC)`, `Down (P + FC)` (integer): number of features with
#'     `regulation_fc` 'Up' or 'Down' (adjusted P-value and fold change
#'     cut-offs).
#'
#' @export
#' @examples
#' df <- data.frame(
#'     contrast = "A", logFC = c(2, 0.2, -1, 0), padj = c(0.01, 0.01, 0.01, 1)
#' )
#' count_da(add_da_classes(df))
count_da <- function(da_stats, by = c("dataset", "contrast")) {
    by <- intersect(by, colnames(da_stats))
    da_stats <- as.data.frame(da_stats)
    gi <- .group_index(da_stats, by)
    n_reg <- function(col, value) {
        vapply(gi$index, function(i) sum(da_stats[[col]][i] == value),
               integer(1))
    }
    out <- gi$keys
    out$n_tested <- lengths(gi$index)
    out[["Up (P only)"]] <- n_reg("regulation", "Up")
    out[["Up (P + FC)"]] <- n_reg("regulation_fc", "Up")
    out[["Down (P only)"]] <- n_reg("regulation", "Down")
    out[["Down (P + FC)"]] <- n_reg("regulation_fc", "Down")
    out
}
