
#' Identify features with enough observations in at least one group
#'
#' @param m A numeric matrix (features x samples), with `NA` for missing
#'   values.
#' @param groups A vector or factor of groups (one per column of `m`).
#' @param min_n Minimum number of non-missing values.
#'
#' @return A logical vector indicating features with >= `min_n`
#'   non-missing values in at least one group.
#'
#' @export
#' @examples
#' m <- matrix(c(1, NA, NA, 2, 3, 4, NA, NA, NA, NA, 1, 2), nrow = 2)
#' keep_by_group(m, groups = rep(c("A", "B"), each = 3), min_n = 2)
keep_by_group <- function(m, groups, min_n = 3) {
    stopifnot(ncol(m) == length(groups))
    groups <- factor(groups)
    obs <- !is.na(m)
    counts <- vapply(levels(groups), function(g) {
        rowSums(obs[, groups == g, drop = FALSE])
    }, numeric(nrow(m)))
    counts <- matrix(counts, nrow = nrow(m))
    rowSums(counts >= min_n) > 0
}

#' Filter features by the number of observations per group
#'
#' Keeps features with >= `min_n` non-missing values in at least one group.
#' Zeros should be converted to `NA` beforehand (e.g., with
#' [QFeatures::zeroIsNA()]).
#'
#' @param object A `SummarizedExperiment` or `QFeatures` object.
#' @param min_n Minimum number of non-missing values.
#' @param group_col Name of the colData column with groups.
#' @param assay Assay name or index (for `SummarizedExperiment` objects).
#' @param i,name For `QFeatures` objects: the set to filter, and the name
#'   of the new (filtered) set, which is linked to `i`.
#'
#' @return An object of the same class as `object`: a filtered
#'   `SummarizedExperiment`, or a `QFeatures` object with an additional
#'   set.
#'
#' @importFrom SummarizedExperiment colData
#' @export
#' @examples
#' data(ms_ath)
#' qf <- QFeatures::zeroIsNA(ms_ath, i = "protein")
#' qf <- filter_by_group(qf, min_n = 2, i = "protein",
#'     name = "protein_filtered")
#' qf
filter_by_group <- function(object, min_n = 3, group_col = "group",
                            assay = 1, i = NULL, name = NULL) {
    if (is(object, "QFeatures")) {
        if (is.null(i) || is.null(name)) {
            stop("'i' and 'name' are required for QFeatures objects.")
        }
        se <- object[[i]]
        groups <- colData(object)[colnames(se),
                                                        group_col]
        keep <- keep_by_group(.get_assay(se, 1), groups, min_n = min_n)
        return(.add_linked_assay(object, se[keep, ], from = i, name = name))
    }
    groups <- .get_factor(object, group_col)
    keep <- keep_by_group(.get_assay(object, assay), groups, min_n = min_n)
    object[keep, ]
}

#' Filter genes with low counts
#'
#' Keeps genes with counts >= `min_count` in at least `min_prop` of the
#' samples (or in at least `min_samples` samples).
#'
#' @param se A `SummarizedExperiment` object with a count assay.
#' @param min_count Minimum count.
#' @param min_prop Minimum proportion of samples with counts >=
#'   `min_count`. Ignored if `min_samples` is given.
#' @param min_samples Optional minimum number of samples.
#' @param assay Assay name or index.
#'
#' @return A filtered `SummarizedExperiment` object.
#'
#' @export
#' @examples
#' data(rnaseq_ath)
#' dim(filter_low_counts(rnaseq_ath, min_count = 1, min_prop = 0.5))
filter_low_counts <- function(se, min_count = 1, min_prop = 0.5,
                              min_samples = NULL, assay = "counts") {
    m <- .get_assay(se, assay)
    n <- if (is.null(min_samples)) ceiling(ncol(m) * min_prop) else
        min_samples
    se[rowSums(m >= min_count) >= n, ]
}
