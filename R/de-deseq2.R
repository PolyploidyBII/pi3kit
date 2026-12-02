
#' Fit DESeq2 models and extract tidy statistics
#'
#' Fits negative binomial GLMs with DESeq2 using a cell-means design
#' (`~ 0 + group`, plus optional fixed blocking effects.
#' Size factors stored in the
#' colData column `sizeFactor` (e.g., from [add_size_factors()] or
#' [split_rnaseq_normalizations()]) are used as they are, so the same
#' function can be used for library size- and spike-in-normalized data.
#'
#' @param se A `SummarizedExperiment` object with raw counts.
#' @param contrasts Named character vector of contrasts: linear
#'   combinations of group levels (e.g., `"Tetraploid_1 - Diploid"`, or
#'   `"(Tetraploid_1 + Tetraploid_2) / 2 - Diploid"`), named by contrast
#'   labels (e.g., `"T1 vs D"`). Group names that are not syntactic (e.g.,
#'   `"2x_2C"`) can be used as they are, or quoted with backticks. See
#'   [pairwise_contrasts()] and [ploidy_contrast()].
#' @param assay Name or index of the count assay.
#' @param group_col Name of the colData column with groups.
#' @param block_cols Optional colData columns with fixed blocking effects.
#' @param shrink Logical indicating whether to shrink log2 fold changes
#'   with [DESeq2::lfcShrink()] (`type = "ashr"`; requires the ashr
#'   package). P-values are not affected.
#' @param lfc,alpha Log2 fold change and adjusted P-value cut-offs
#'   used to classify features (see Value). `alpha` is also used for
#'   independent filtering.
#' @param BPPARAM A `BiocParallelParam` object. Default: serial execution,
#'   to keep memory usage low.
#' @param ... Additional arguments passed to [DESeq2::results()].
#'
#' @return A data frame with one row per tested gene and contrast (the
#'   same schema as [fit_limma()] output, plus
#'   `baseMean`), with columns:
#'   - `feature` (character): feature ID (row names of `se`).
#'   - `contrast` (factor): contrast name, with levels in the order of
#'     `contrasts`.
#'   - `logFC` (numeric): log2 fold change.
#'   - `AveExpr` (numeric): log2(`baseMean` + 1).
#'   - `stat` (numeric): Wald statistic (`NA` if `shrink = TRUE`).
#'   - `pval` (numeric): P-value.
#'   - `padj` (numeric): Benjamini-Hochberg adjusted P-value, with
#'     independent filtering (`NA` for genes removed by independent
#'     filtering).
#'   - `baseMean` (numeric): mean of normalized counts across all samples.
#'   - `regulation` (character): 'Up', 'Down', or 'Unchanged', based on
#'     `padj` < `alpha` only.
#'   - `regulation_fc` (character): 'Up', 'Down', or 'Unchanged', based on
#'     `padj` < `alpha` and |`logFC`| >= `lfc`.
#'   - `da_class` (factor): combined class: 'Up (P + FC)',
#'     'Up (P; small FC)', 'Down (P; small FC)', 'Down (P + FC)', or
#'     'Unchanged'.
#'
#'   Genes with missing P-values (e.g., all-zero counts or Cook's distance
#'   outliers) are removed.
#'
#' @importFrom BiocParallel SerialParam
#' @importFrom DESeq2 DESeq DESeqDataSetFromMatrix lfcShrink results sizeFactors
#' @importFrom DESeq2 "sizeFactors<-"
#' @importFrom SummarizedExperiment colData
#' @export
#' @examples
#' data(rnaseq_ath)
#' se <- split_rnaseq_normalizations(rnaseq_ath)$libsize
#' se <- filter_low_counts(se[, se$genotype == "C"], min_prop = 0.5)
#' se <- se[seq_len(500), ]
#' res <- fit_deseq2(se, pairwise_contrasts(c("C2x", "C4x")),
#'     group_col = "genotype_ploidy")
#' count_da(res)
fit_deseq2 <- function(se, contrasts, assay = "counts", group_col = "group",
                       block_cols = NULL, shrink = FALSE, lfc = log2(1.5),
                       alpha = 0.05,
                       BPPARAM = SerialParam(), ...) {
    counts <- .get_assay(se, assay)
    if (any(counts != round(counts), na.rm = TRUE)) {
        stop("Counts must be integers (see round()).", call. = FALSE)
    }
    storage.mode(counts) <- "integer"
    design <- .make_design(se, group_col, block_cols)
    cmat <- .make_contrast_matrix(contrasts, design)

    dds <- DESeqDataSetFromMatrix(
        counts, colData = colData(se), design = ~ 1
    )
    if("sizeFactor" %in% colnames(colData(se))) {
        sizeFactors(dds) <- se$sizeFactor
    } else {
        message("No 'sizeFactor' column found; using median-of-ratios.")
    }
    dds <- DESeq(
        dds, full = design, quiet = TRUE, parallel = FALSE, BPPARAM = BPPARAM
    )

    stats <- lapply(colnames(cmat), function(x) {
        res <- results(
            dds, contrast = unname(cmat[, x]), alpha = alpha, ...
        )
        if (shrink) {
            .require("ashr", "shrink log2 fold changes")
            res <- lfcShrink(dds, contrast = unname(cmat[, x]),
                                     res = res, type = "ashr", quiet = TRUE)
        }
        data.frame(
            feature = rownames(res), contrast = x,
            logFC = res$log2FoldChange, AveExpr = log2(res$baseMean + 1),
            stat = if (is.null(res$stat)) NA_real_ else res$stat,
            pval = res$pvalue, padj = res$padj, baseMean = res$baseMean
        )
    })
    stats <- do.call(rbind, stats)
    stats <- stats[!is.na(stats$pval), , drop = FALSE]
    stats$contrast <- factor(stats$contrast, levels = colnames(cmat))
    rownames(stats) <- NULL
    stats <- as.data.frame(.add_da_classes(stats, lfc = lfc, alpha = alpha))

    return(stats)
}
