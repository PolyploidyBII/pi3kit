
#' Number of observed values per group
#'
#' @param m A numeric matrix (features x samples).
#' @param groups A factor of groups (one per column of `m`).
#'
#' @return An integer matrix (features x groups).
#' @noRd
.n_obs_by_group <- function(m, groups) {
    groups <- factor(groups)
    res <- vapply(levels(groups), function(g) {
        as.integer(rowSums(!is.na(m[, groups == g, drop = FALSE])))
    }, integer(nrow(m)))
    res <- matrix(res, nrow = nrow(m), dimnames = list(rownames(m),
                                                       levels(groups)))
    res
}

#' Tidy limma results for all contrasts
#' @importFrom limma topTable
#' @importFrom stats p.adjust
#' @noRd
.tidy_limma <- function(fit2, m, groups, cmat, min_obs, lfc, alpha,
                        adjust) {
    nobs <- .n_obs_by_group(m, groups)
    stats <- lapply(colnames(cmat), function(x) {
        tt <- topTable(fit2, coef = x, number = Inf, sort.by = "none")
        df <- data.frame(
            feature = rownames(tt), contrast = x, logFC = tt$logFC,
            AveExpr = tt$AveExpr, stat = tt$t, pval = tt$P.Value
        )
        ok <- !is.na(df$pval)
        if (!is.null(min_obs)) {
            g <- unlist(.contrast_groups(cmat, x))
            ok <- ok & apply(nobs[df$feature, g, drop = FALSE] >= min_obs,
                             1, all)
        }
        df <- df[ok, , drop = FALSE]
        df$padj <- p.adjust(df$pval, method = adjust)
        df
    })
    stats <- do.call(rbind, stats)
    stats$contrast <- factor(stats$contrast, levels = colnames(cmat))
    rownames(stats) <- NULL
    .as_df(.add_da_classes(stats, lfc = lfc, alpha = alpha))
}

#' Fit weighted limma models and extract tidy statistics
#'
#' Models include one mean per group (`~ 0 + group`), optional fixed
#' blocking effects, sample weights (see `weights`), and,
#' optionally, a random block effect estimated with
#' [limma::duplicateCorrelation()] (e.g., fractions from the same plant).
#' Prior variances are intensity-dependent (`trend = TRUE`) and robust by
#' default. Missing values are not imputed.
#'
#' For each contrast, only features with >= `min_obs` observed values in
#' every group with nonzero weight are tested (if `min_obs` is not
#' `NULL`), and P-values are adjusted for multiple testing among tested
#' features (features without observed values are removed). Features that
#' cannot be tested can be analyzed with
#' [test_detection()].
#'
#' @param se A `SummarizedExperiment` object with log-scale abundances.
#' @param contrasts Named character vector of contrasts: linear
#'   combinations of group levels (e.g., `"Tetraploid_1 - Diploid"`, or
#'   `"(Tetraploid_1 + Tetraploid_2) / 2 - Diploid"`), named by contrast
#'   labels (e.g., `"T1 vs D"`). Group names that are not syntactic (e.g.,
#'   `"2x_2C"`) can be used as they are, or quoted with backticks. See
#'   [pairwise_contrasts()] and [ploidy_contrast()].
#' @param assay Assay name or index.
#' @param group_col Name of the colData column with groups.
#' @param weights Weighting strategy for limma sample weights
#'   (estimated with [limma::arrayWeights()]): `"none"` (all weights = 1),
#'   `"sample"` (one variance parameter per sample), or the name of a
#'   colData column (one variance parameter per level of that variable,
#'   e.g., `"group"` or `"ploidy"`). Alternatively, a numeric vector of
#'   sample weights.
#' @param block_cols Optional colData columns with fixed blocking effects.
#' @param dup_block Optional colData column with blocks for
#'   [limma::duplicateCorrelation()].
#' @param min_obs Minimum number of observations per group for a feature
#'   to be tested in a contrast. If `NULL`, all features with estimable
#'   contrasts are tested.
#' @param trend,robust Passed to [limma::eBayes()].
#' @param lfc,alpha Log2 fold change and adjusted P-value cut-offs
#'   used to classify features (see Value).
#' @param adjust Multiple testing correction method (see
#'   [stats::p.adjust()]).
#'
#' @return A data frame with one row per tested feature and contrast, with
#'   columns:
#'   - `feature` (character): feature ID (row names of `se`).
#'   - `contrast` (factor): contrast name, with levels in the order of
#'     `contrasts`.
#'   - `logFC` (numeric): log2 fold change.
#'   - `AveExpr` (numeric): average log-abundance across all samples.
#'   - `stat` (numeric): moderated t statistic.
#'   - `pval` (numeric): P-value.
#'   - `padj` (numeric): P-value adjusted with `adjust` within each
#'     contrast.
#'   - `regulation` (character): 'Up', 'Down', or 'Unchanged', based on
#'     `padj` < `alpha` only.
#'   - `regulation_fc` (character): 'Up', 'Down', or 'Unchanged', based on
#'     `padj` < `alpha` and |`logFC`| >= `lfc`.
#'   - `da_class` (factor): combined class: 'Up (P + FC)',
#'     'Up (P; small FC)', 'Down (P; small FC)', 'Down (P + FC)', or
#'     'Unchanged'.
#'
#' @importFrom limma contrasts.fit duplicateCorrelation lmFit
#' @importFrom stats setNames
#' @export
#' @examples
#' se <- sim_se()
#' cons <- c(pairwise_contrasts(levels(se$group), ref = "D1"),
#'     ploidy_contrast(se, test = "4x", ref = "2x"))
#' res <- fit_limma(se, cons, weights = "group")
#' head(res)
#' count_da(res)
fit_limma <- function(se, contrasts, assay = 1, group_col = "group",
                      weights = "group", block_cols = NULL,
                      dup_block = NULL, min_obs = NULL, trend = TRUE,
                      robust = TRUE, lfc = log2(1.5), alpha = 0.05,
                      adjust = "BH") {
    m <- .get_assay(se, assay)
    groups <- .get_factor(se, group_col)
    design <- .make_design(se, group_col, block_cols)
    cmat <- .make_contrast_matrix(contrasts, design)

    w <- if (is.numeric(weights)) {
        stopifnot(length(weights) == ncol(m))
        setNames(weights, colnames(m))
    } else {
        .estimate_weights(se, design, strategy = weights, assay = assay)
    }

    if (is.null(dup_block)) {
        fit <- lmFit(m, design, weights = w)
    } else {
        blk <- .get_factor(se, dup_block)
        corr <- duplicateCorrelation(
            m, design, block = blk, weights = w
        )$consensus.correlation
        fit <- lmFit(m, design, weights = w, block = blk,
                            correlation = corr)
    }
    fit2 <- .ebayes(contrasts.fit(fit, cmat), trend = trend,
                    robust = robust)

    .tidy_limma(fit2, m, groups, cmat, min_obs, lfc, alpha, adjust)
}
