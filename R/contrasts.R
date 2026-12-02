
# Designs and contrasts ----

#' Syntactic names for group levels
#' @noRd
.syntactic <- function(x) make.names(x, unique = TRUE)

#' Escape regex metacharacters
#' @noRd
.escape_regex <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)

#' Replace group level names by their syntactic versions in expressions
#' @noRd
.translate_expr <- function(expr, levels) {
    syn <- .syntactic(levels)
    o <- order(nchar(levels), decreasing = TRUE) # longest names first
    for (i in o) {
        if (identical(levels[i], syn[i])) next
        pat <- paste0(
            "(?<![A-Za-z0-9._])", .escape_regex(levels[i]),
            "(?![A-Za-z0-9._])"
        )
        expr <- gsub(pat, syn[i], expr, perl = TRUE)
    }
    gsub("`", "", expr)
}

#' Create a cell-means design matrix
#'
#' Creates a design matrix with one coefficient per group (`~ 0 + group`)
#' and, optionally, additive fixed effects for blocking variables (e.g.,
#' replicate blocks or batches). Group coefficients are named after
#' syntactic versions of group levels (see [make.names()]).
#'
#' @param se A `SummarizedExperiment` object.
#' @param group_col Name of the colData column with groups.
#' @param block_cols Optional names of colData columns with blocking
#'   variables to include as fixed effects.
#'
#' @return A design matrix (samples x coefficients), with attribute
#'   `groups` (original group levels, named by coefficient names).
#'
#' @importFrom stats as.formula model.matrix setNames
#' @export
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(x = matrix(rnorm(24), ncol = 6)),
#'     colData = data.frame(
#'         group = rep(c("2x", "4x"), each = 3), batch = rep(1:3, 2)
#'     )
#' )
#' make_design(se)
#' make_design(se, block_cols = "batch")
make_design <- function(se, group_col = "group", block_cols = NULL) {
    group <- .get_factor(se, group_col)
    lv <- levels(group)
    df <- data.frame(.group = group)
    for (b in block_cols) df[[b]] <- .get_factor(se, b)
    form <- as.formula(
        paste("~ 0 + .group", paste(c("", block_cols), collapse = " + "))
    )
    design <- model.matrix(form, data = df)
    gcols <- seq_along(lv)
    colnames(design)[gcols] <- .syntactic(lv)
    colnames(design) <- make.names(colnames(design), unique = TRUE)
    rownames(design) <- colnames(se)
    attr(design, "groups") <- setNames(lv, .syntactic(lv))
    design
}

#' Create a contrast matrix from contrast expressions
#'
#' Contrasts are specified as a named character vector of linear
#' combinations of group levels (e.g., `"Tetraploid_1 - Diploid_1"`, or
#' `"(T1 + T2 + T3) / 3 - (D1 + D2) / 2"`). Group names that are not
#' syntactic (e.g., `"2x_2C"`) can be used as they are, or quoted with
#' backticks.
#'
#' @param contrasts Named character vector of contrast expressions. Names
#'   are used as contrast labels (e.g., `"T1 vs D1"`). If unnamed, the
#'   expressions are used as names.
#' @param levels Character vector of group levels, or a design matrix
#'   created with [make_design()] (rows for additional coefficients, such
#'   as blocks, are filled with zeros).
#'
#' @return A numeric matrix (coefficients x contrasts), with attribute
#'   `groups` (original group levels, named by coefficient names).
#'
#' @importFrom limma makeContrasts
#' @importFrom stats setNames
#' @export
#' @examples
#' lv <- c("D1", "D2", "T1", "T2")
#' make_contrast_matrix(
#'     c("T1 vs D1" = "T1 - D1", All = "(T1 + T2) / 2 - (D1 + D2) / 2"), lv
#' )
make_contrast_matrix <- function(contrasts, levels) {

    if(is.matrix(levels)) {
        groups <- attr(levels, "groups")
        if (is.null(groups)) {
            groups <- setNames(colnames(levels), colnames(levels))
        }
        coefs <- colnames(levels)
    } else {
        groups <- setNames(as.character(levels), .syntactic(levels))
        coefs <- names(groups)
    }
    if (is.null(names(contrasts))) names(contrasts) <- contrasts
    if (anyDuplicated(names(contrasts))) {
        stop("Contrast names must be unique.", call. = FALSE)
    }
    expr <- .translate_expr(unname(contrasts), unname(groups))
    cm <- makeContrasts(contrasts = expr, levels = names(groups))
    colnames(cm) <- names(contrasts)
    full <- matrix(
        0, nrow = length(coefs), ncol = ncol(cm),
        dimnames = list(coefs, colnames(cm))
    )
    full[rownames(cm), ] <- cm
    attr(full, "groups") <- groups
    full
}

#' Pairwise contrasts between groups
#'
#' @param levels Character vector of group levels.
#' @param ref Optional reference level(s). If given, each other level is
#'   compared to each reference; otherwise, all pairs are compared (later
#'   levels vs earlier levels).
#' @param labels Optional named character vector of short labels for
#'   group levels (e.g., `c(Tetraploid_1 = "T1")`), used in contrast names.
#' @param sep Separator between groups in contrast names.
#'
#' @return A named character vector of contrast expressions (see
#'   [make_contrast_matrix()]).
#'
#' @importFrom utils combn
#' @export
#' @examples
#' pairwise_contrasts(c("D1", "D2", "T1", "T2"), ref = c("D1", "D2"))
#' pairwise_contrasts(c("2x", "4x", "6x"))
pairwise_contrasts <- function(levels, ref = NULL, labels = NULL,
                               sep = " vs ") {
    levels <- as.character(levels)
    lab <- function(x) if (is.null(labels)) x else unname(labels[x])
    if(!is.null(ref)) {
        stopifnot(all(ref %in% levels))
        pairs <- lapply(ref, function(r) {
            lapply(setdiff(levels, ref), function(t) c(t, r))
        })
        pairs <- unlist(pairs, recursive = FALSE)
    } else {
        cmb <- combn(length(levels), 2, simplify = FALSE)
        pairs <- lapply(cmb, function(i) levels[rev(i)])
    }
    expr <- vapply(pairs, function(p) {
        paste0("`", p[1], "` - `", p[2], "`")
    }, character(1))
    names(expr) <- vapply(pairs, function(p) {
        paste(lab(p[1]), lab(p[2]), sep = sep)
    }, character(1))
    expr
}

#' Define a contrast between ploidy levels, averaged over groups
#'
#' Creates a contrast comparing the average of all groups with a given
#' ploidy level (e.g., all tetraploid lines) with the average of all groups
#' with another ploidy level (e.g., all diploid lines).
#'
#' @param se A `SummarizedExperiment` object.
#' @param test,ref Ploidy levels to compare (`test` - `ref`).
#' @param group_col,ploidy_col Names of the colData columns with groups and
#'   ploidy levels. Groups must be nested in ploidy levels.
#' @param name Name of the contrast.
#'
#' @return A named character vector of length 1 (see
#'   [make_contrast_matrix()]).
#'
#' @importFrom stats setNames
#' @export
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(x = matrix(rnorm(40), ncol = 10)),
#'     colData = data.frame(
#'         group = rep(c("D1", "D2", "T1", "T2", "T3"), each = 2),
#'         ploidy = rep(c("2x", "4x"), c(4, 6))
#'     )
#' )
#' ploidy_contrast(se, test = "4x", ref = "2x")
ploidy_contrast <- function(se, test, ref, group_col = "group",
                            ploidy_col = "ploidy", name = "All") {
    group <- as.character(.get_factor(se, group_col))
    ploidy <- as.character(.get_factor(se, ploidy_col))
    map <- unique(data.frame(group, ploidy))
    if (anyDuplicated(map$group)) {
        stop("Groups must be nested in ploidy levels.", call. = FALSE)
    }
    avg <- function(p) {
        g <- map$group[map$ploidy == p]
        if (length(g) == 0) stop("No groups with ploidy '", p, "'.")
        if (length(g) == 1) return(paste0("`", g, "`"))
        paste0(
            "(", paste0("`", g, "`", collapse = " + "), ") / ", length(g)
        )
    }
    setNames(paste(avg(test), "-", avg(ref)), name)
}

#' Groups involved in a contrast
#'
#' @param cmat A contrast matrix created with [make_contrast_matrix()].
#' @param contrast Name of the contrast.
#'
#' @return A list with elements `test` (groups with positive weights) and
#'   `ref` (groups with negative weights), as original group levels.
#'
#' @importFrom stats setNames
#' @export
#' @examples
#' cm <- make_contrast_matrix(c(A = "T1 - D1"), c("D1", "T1"))
#' contrast_groups(cm, "A")
contrast_groups <- function(cmat, contrast) {
    groups <- attr(cmat, "groups")
    if (is.null(groups)) {
        groups <- setNames(rownames(cmat), rownames(cmat))
    }
    w <- cmat[names(groups), contrast]
    list(
        test = unname(groups[w > 0]),
        ref = unname(groups[w < 0])
    )
}
