
# Differential detection ----

#' Test for differences in detection frequency
#'
#' Features detected in some samples only (e.g., proteins detected in
#' tetraploids only) cannot be tested for differential abundance, so they
#' are tested for differential detection instead. For each contrast:
#' \itemize{
#'   \item If the contrast compares one group with another (e.g., T1 vs
#'     D1), features are classified as 'Gained' if they are detected in
#'     >= `min_n` replicates of the test group and in none of the reference
#'     group, and as 'Lost' in the opposite case. With few replicates, no
#'     exact test can reach significance after multiple testing correction,
#'     so this is a descriptive rule.
#'   \item If the contrast involves more than one group on either side
#'     (e.g., all tetraploids vs all diploids), Fisher's exact test
#'     (detection x side) is used or, if `strata` is given, an exact
#'     Cochran-Mantel-Haenszel test stratified by `strata` (e.g., lineages,
#'     when each lineage has its own diploid and tetraploid groups).
#'     P-values are adjusted with `adjust`, and features with adjusted
#'     P-values < `alpha` are classified as 'Gained' or 'Lost'.
#' }
#'
#' @param se A `SummarizedExperiment` object, with `NA` for missing
#'   values.
#' @param contrasts Named character vector of contrasts (see
#'   [make_contrast_matrix()]).
#' @param assay Assay name or index.
#' @param group_col Name of the colData column with groups.
#' @param min_n Minimum number of detections for the on/off rule.
#' @param strata Optional name of a colData column with strata for
#'   Cochran-Mantel-Haenszel tests.
#' @param alpha Cut-off for adjusted P-values.
#' @param adjust Multiple testing correction method.
#'
#' @return A data frame with one row per feature and contrast (only features
#'   with at least one missing value), with columns:
#'   - `feature` (character): feature ID.
#'   - `contrast` (factor): contrast name, with levels in the order of
#'     `contrasts`.
#'   - `n_det_test`, `n_det_ref` (numeric): number of samples in which the
#'     feature was detected in the test and reference groups.
#'   - `n_test`, `n_ref` (integer): number of samples in the test and
#'     reference groups.
#'   - `pval` (numeric): P-value of Fisher's exact test or exact CMH test
#'     (`NA` for one-vs-one contrasts, which use the on/off rule).
#'   - `padj` (numeric): adjusted P-value (`NA` for one-vs-one contrasts).
#'   - `detection` (character): 'Gained', 'Lost', or 'Unchanged' in the
#'     test group(s) relative to the reference group(s).
#'
#' @importFrom stats fisher.test mantelhaen.test p.adjust
#' @export
#' @examples
#' se <- sim_se(prop_na = 0.2)
#' cons <- c(pairwise_contrasts(levels(se$group), ref = "D1"),
#'     ploidy_contrast(se, test = "4x", ref = "2x"))
#' dd <- test_detection(se, cons, min_n = 2)
#' table(dd$contrast, dd$detection)
test_detection <- function(se, contrasts, assay = 1, group_col = "group",
                           min_n = 3, strata = NULL, alpha = 0.05,
                           adjust = "BH") {
    det <- !is.na(.get_assay(se, assay))
    det <- det[rowSums(!det) > 0, , drop = FALSE]
    group <- as.character(.get_factor(se, group_col))
    str <- if (!is.null(strata)) .get_factor(se, strata)
    cmat <- make_contrast_matrix(contrasts, levels(.get_factor(se,
                                                                group_col)))

    res <- lapply(colnames(cmat), function(x) {
        g <- contrast_groups(cmat, x)
        it <- group %in% g$test
        ir <- group %in% g$ref
        nt <- rowSums(det[, it, drop = FALSE])
        nr <- rowSums(det[, ir, drop = FALSE])
        df <- data.frame(
            feature = rownames(det), contrast = x,
            n_det_test = nt, n_det_ref = nr,
            n_test = sum(it), n_ref = sum(ir)
        )
        if (length(g$test) == 1 && length(g$ref) == 1) {
            df$pval <- NA_real_
            df$padj <- NA_real_
            df$detection <- ifelse(
                nt >= min_n & nr == 0, "Gained",
                ifelse(nr >= min_n & nt == 0, "Lost", "Unchanged")
            )
            return(df)
        }
        sel <- it | ir
        side <- factor(it[sel], levels = c(TRUE, FALSE))
        df$pval <- apply(det[, sel, drop = FALSE], 1, function(d) {
            d <- factor(d, levels = c(TRUE, FALSE))
            tryCatch({
                if (is.null(str)) {
                    fisher.test(table(d, side))$p.value
                } else {
                    mantelhaen.test(
                        table(d, side, droplevels(str[sel])), exact = TRUE
                    )$p.value
                }
            }, error = function(e) NA_real_)
        })
        df$padj <- p.adjust(df$pval, method = adjust)
        ft <- df$n_det_test / df$n_test
        fr <- df$n_det_ref / df$n_ref
        sig <- !is.na(df$padj) & df$padj < alpha
        df$detection <- ifelse(sig & ft > fr, "Gained",
                               ifelse(sig & ft < fr, "Lost", "Unchanged"))
        df
    })
    res <- do.call(rbind, res)
    res$contrast <- factor(res$contrast, levels = colnames(cmat))
    rownames(res) <- NULL
    .as_df(res)
}
