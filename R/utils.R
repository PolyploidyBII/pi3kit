
#' Extract an assay as a numeric matrix
#'
#' @param se A `SummarizedExperiment` object.
#' @param assay Assay name or index.
#' @return A numeric matrix.
#' @importFrom SummarizedExperiment assay
#' @noRd
.get_assay <- function(se, assay = 1) {
    if (!is(se, "SummarizedExperiment")) {
        stop("'se' must be a SummarizedExperiment object.", call. = FALSE)
    }
    m <- assay(se, assay)
    as.matrix(m)
}

#' Check that columns exist in colData
#' @importFrom SummarizedExperiment colData
#' @noRd
.check_coldata_cols <- function(se, cols) {
    cols <- cols[!is.null(cols)]
    miss <- setdiff(cols, colnames(colData(se)))
    if (length(miss) > 0) {
        stop(
            "Column(s) not found in colData: ",
            paste(miss, collapse = ", "), call. = FALSE
        )
    }
    invisible(TRUE)
}

#' Get a colData column as a factor (unused levels dropped)
#' @importFrom SummarizedExperiment colData
#' @noRd
.get_factor <- function(se, col) {
    .check_coldata_cols(se, col)
    x <- colData(se)[[col]]
    if (!is.factor(x)) x <- factor(x, levels = unique(x))
    droplevels(x)
}

#' Check that a Suggested package is installed
#' @noRd
.require <- function(pkg, why = NULL) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        why <- if (is.null(why)) "" else sprintf(" to %s", why)
        stop("Package '", pkg, "' is required", why,
             ". Install it with BiocManager::install('", pkg, "').",
             call. = FALSE)
    }
    invisible(TRUE)
}

#' Add an assay derived from an existing set to a QFeatures object, with a
#' one-to-one link
#' @importFrom QFeatures addAssay addAssayLink addAssayLinkOneToOne
#' @importFrom SummarizedExperiment rowData "rowData<-"
#' @noRd
.add_linked_assay <- function(qf, se, from, name) {
    if (nrow(se) == nrow(qf[[from]])) {
        qf <- addAssay(qf, se, name = name)
        return(addAssayLinkOneToOne(qf, from = from, to = name))
    }
    # Subsets: link by feature IDs stored in rowData column 'feature_id'
    parent <- qf[[from]]
    rd <- rowData(parent)
    if (!"feature_id" %in% colnames(rd)) {
        rd$feature_id <- rownames(parent)
        rowData(parent) <- rd
        qf[[from]] <- parent
    } else if (!identical(as.character(rd$feature_id), rownames(parent))) {
        stop("rowData column 'feature_id' of set '", from,
             "' must contain the row names.", call. = FALSE)
    }
    rowData(se)$feature_id <- rownames(se)
    qf <- addAssay(qf, se, name = name)
    addAssayLink(qf, from = from, to = name,
                            varFrom = "feature_id", varTo = "feature_id")
}

#' Empirical Bayes moderation, excluding features without observations
#'
#' Features without any observed value (average expression `NA`) are
#' removed before [limma::eBayes()], since they break intensity-dependent
#' (`trend = TRUE`) priors.
#' @importFrom limma eBayes
#' @noRd
.ebayes <- function(fit, trend = TRUE, robust = TRUE) {
    ok <- !is.na(fit$Amean)
    if (!any(ok)) stop("No features with observed values.", call. = FALSE)
    eBayes(fit[ok, ], trend = trend, robust = robust)
}

#' Clean column names
#'
#' Converts names to lower case and replaces runs of non-alphanumeric
#' characters with underscores (leading/trailing underscores are removed).
#'
#' @param x Character vector.
#'
#' @return A character vector of cleaned names.
#'
#' @export
#' @examples
#' clean_names(c("Precursor Mass", "Library Score (%)"))
clean_names <- function(x) {
    x <- tolower(x)
    x <- gsub("[^a-z0-9]+", "_", x)
    gsub("^_|_$", "", x)
}

#' Extract a set from a QFeatures object, with sample metadata
#'
#' A quiet wrapper around [MultiAssayExperiment::getWithColData()], which
#' returns a set of a `QFeatures` object as a `SummarizedExperiment` with
#' the colData of the `QFeatures` object (as required by most pi3kit
#' functions).
#'
#' @param qf A `QFeatures` object.
#' @param i Name or index of the set.
#'
#' @return A `SummarizedExperiment` object.
#'
#' @importFrom MultiAssayExperiment getWithColData
#' @export
#' @examples
#' data(ms_ath)
#' get_set(ms_ath, "protein")
get_set <- function(qf, i) {
    withCallingHandlers(
        getWithColData(qf, i),
        warning = function(w) {
            if (grepl("experiments' dropped", conditionMessage(w))) {
                invokeRestart("muffleWarning")
            }
        }
    )
}

# Data frame helpers (base R) ----

#' Convert to a plain data frame with default row names
#' @noRd
.as_df <- function(x) {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    rownames(x) <- NULL
    x
}

#' Groups of rows defined by one or more columns
#'
#' Groups are sorted by the grouping columns (factors by level order,
#' character vectors in the C locale).
#'
#' @return A list with elements `index` (list of row indices per group)
#'   and `keys` (data frame with one row per group and the `by` columns).
#' @noRd
.group_index <- function(df, by) {
    df <- as.data.frame(df)
    if (length(by) == 0 || nrow(df) == 0) {
        return(list(index = list(seq_len(nrow(df))),
                    keys = df[min(1, nrow(df)), by, drop = FALSE]))
    }
    ord <- do.call(order, c(unname(as.list(df[by])), method = "radix"))
    key <- do.call(paste, c(unname(as.list(df[by])), sep = "\r"))
    key <- factor(key, levels = unique(key[ord]))
    index <- split(seq_len(nrow(df)), key)
    first <- vapply(index, `[`, integer(1), 1)
    keys <- df[first, by, drop = FALSE]
    rownames(keys) <- NULL
    list(index = unname(index), keys = keys)
}

#' Inner join keeping the order of rows in `x` (many-to-many)
#' @noRd
.inner_join <- function(x, y, by) {
    x <- as.data.frame(x)
    y <- as.data.frame(y)
    yi <- split(seq_len(nrow(y)), as.character(y[[by]]))
    i <- yi[as.character(x[[by]])]
    i[vapply(i, is.null, logical(1))] <- list(integer(0))
    n <- lengths(i)
    out <- cbind(x[rep(seq_len(nrow(x)), n), , drop = FALSE],
                 y[unlist(i), setdiff(colnames(y), by), drop = FALSE])
    .as_df(out)
}

#' Symbols for adjusted P-values (* < 0.05, ** < 0.01, *** < 0.001)
#' @noRd
.p_symbol <- function(p) {
    s <- ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
                                         ifelse(p < 0.05, "*", "")))
    s[is.na(s)] <- ""
    s
}
