
#' Select features for PCA
#' @importFrom matrixStats rowVars
#' @importFrom stats complete.cases
#' @noRd
.pca_matrix <- function(se, assay, ntop) {
    m <- .get_assay(se, assay)
    ok <- complete.cases(m)
    if (!all(ok)) {
        message(sum(!ok), " features with missing values were removed. ",
                "Consider imputing missing values for PCA.")
        m <- m[ok, , drop = FALSE]
    }
    if (!is.null(ntop)) {
        n <- if (ntop <= 1) round(nrow(m) * ntop) else ntop
        v <- rowVars(m)
        m <- m[order(v, decreasing = TRUE)[seq_len(min(n, nrow(m)))], ,
               drop = FALSE]
    }
    m
}

#' Principal component analysis of samples
#'
#' @param se A `SummarizedExperiment` object with log-scale (or
#'   variance-stabilized) values, e.g., the output of [DESeq2::vst()].
#'   Features with missing values are removed.
#' @param assay Assay name or index.
#' @param ntop Optional number (if > 1) or proportion (if <= 1) of features
#'   with the highest variances to use (e.g., 0.1 for the top 10% most
#'   variable genes in RNA-seq data). Default: all features.
#' @param scale Logical indicating whether to scale features.
#'
#' @return A list with elements:
#'   - `data`: a data frame with one row per sample, with columns `PC1`,
#'     `PC2`, ... (numeric; PC scores), followed by all colData columns
#'     (same types as in `colData(se)`).
#'   - `var_explained`: numeric vector with the percentage of variance
#'     explained by each PC.
#'
#' @importFrom stats prcomp
#' @importFrom SummarizedExperiment colData
#' @noRd
.pca_data <- function(se, assay = 1, ntop = NULL, scale = FALSE) {
    m <- .pca_matrix(se, assay, ntop)
    pca <- prcomp(t(m), center = TRUE, scale. = scale)
    vexp <- 100 * pca$sdev^2 / sum(pca$sdev^2)
    names(vexp) <- colnames(pca$x)
    list(
        data = cbind(
            as.data.frame(pca$x),
            as.data.frame(colData(se))
        ),
        var_explained = vexp
    )
}

#' PCA plots for pairs of principal components
#'
#' @param se A `SummarizedExperiment` object with log-scale (or
#'   variance-stabilized) values, e.g., the output of [DESeq2::vst()].
#'   Features with missing values are removed.
#' @param assay Assay name or index.
#' @param ntop Optional number (if > 1) or proportion (if <= 1) of features
#'   with the highest variances to use (e.g., 0.1 for the top 10% most
#'   variable genes in RNA-seq data). Default: all features.
#' @param scale Logical indicating whether to scale features.
#' @param color_by,shape_by Names of colData columns used for point colors
#'   and shapes (`shape_by` is optional).
#' @param pcs List of pairs of PCs to plot.
#' @param colors Optional named vector of colors for `color_by` levels.
#' @param title Optional plot title.
#'
#' @return A `patchwork` object with one panel per pair of PCs.
#'
#' @importFrom ggplot2 aes geom_point ggplot labs scale_color_manual
#' @importFrom ggplot2 .data theme_classic
#' @importFrom patchwork plot_layout wrap_plots
#' @importFrom tools toTitleCase
#' @export
#' @examples
#' se <- sim_se(prop_na = 0)
#' plot_pca(se, color_by = "ploidy", shape_by = "group")
plot_pca <- function(se, assay = 1, color_by = "ploidy", shape_by = NULL,
                     pcs = list(c(1, 2), c(1, 3), c(2, 3)), ntop = NULL,
                     scale = FALSE, colors = NULL, title = NULL) {
    .check_coldata_cols(se, c(color_by, shape_by))
    pca <- .pca_data(se, assay = assay, ntop = ntop, scale = scale)
    pdata <- pca$data
    pdata[[color_by]] <- factor(pdata[[color_by]])
    if (!is.null(shape_by)) pdata[[shape_by]] <- factor(pdata[[shape_by]])
    lab <- function(x) toTitleCase(gsub("_", " ", x))

    plot_pair <- function(p) {
        x <- paste0("PC", p[1])
        y <- paste0("PC", p[2])
        aes_pt <- if (is.null(shape_by)) {
            aes(color = .data[[color_by]])
        } else {
            aes(color = .data[[color_by]], shape = .data[[shape_by]])
        }
        g <- ggplot(pdata, aes(x = .data[[x]],
                                                 y = .data[[y]])) +
            geom_point(aes_pt, size = 3, alpha = 0.8) +
            theme_classic() +
            labs(
                x = sprintf("%s (%.1f%%)", x, pca$var_explained[[x]]),
                y = sprintf("%s (%.1f%%)", y, pca$var_explained[[y]]),
                color = lab(color_by),
                shape = if (!is.null(shape_by)) lab(shape_by)
            )
        if (!is.null(colors)) {
            g <- g + scale_color_manual(values = colors)
        }
        g
    }
    npc <- length(pca$var_explained)
    pcs <- pcs[vapply(pcs, function(p) max(p) <= npc, logical(1))]
    plots <- lapply(pcs, plot_pair)
    plots[[1]] <- plots[[1]] + labs(subtitle = title)
    wrap_plots(plots, nrow = 1) +
        plot_layout(guides = "collect")
}

#' Proportion of variance explained by sample variables
#'
#' PVCA-like variance partitioning: the proportion of total variance
#' explained by each variable is the sum over the first PCs (explaining
#' at least `min_cumvar` of the variance) of the PC variance times the
#' proportion
#' of variance of the PC explained by the variable (from sequential sums of
#' squares, in the order given in `vars`).
#'
#' Raw proportions of sums of squares (eta^2) increase with the number of
#' degrees of freedom of each term, even without true effects. With
#' `adjust = TRUE` (default), proportions are corrected for degrees of
#' freedom (omega^2, computed with `effectsize::omega_squared()`; negative
#' values are set to 0), so that they are comparable across variables.
#'
#' @param se A `SummarizedExperiment` object without missing values (e.g.,
#'   imputed data).
#' @param assay Assay name or index.
#' @param vars Model terms (colData columns or interactions such as
#'   `"ploidy:line"`).
#' @param min_cumvar Minimum cumulative proportion of variance of the PCs
#'   used.
#' @param adjust Logical indicating whether to use omega^2 (`TRUE`) or
#'   eta^2 (`FALSE`).
#'
#' @return A data frame with one row per variable, with columns:
#'   - `variable` (character): model term (as in `vars`), plus
#'     'Residuals'.
#'   - `prop` (numeric): proportion of total variance explained (omega^2
#'     or eta^2, weighted by PC variances; between 0 and 1).
#'
#' @importFrom stats as.formula lm prcomp setNames
#' @importFrom SummarizedExperiment colData
#' @export
#' @examples
#' se <- sim_se(prop_na = 0)
#' variance_explained(se, vars = c("ploidy", "group", "rep_block"))
variance_explained <- function(se, assay = 1,
                               vars = c("ploidy", "group", "rep_block"),
                               min_cumvar = 0.8, adjust = TRUE) {
    .require("effectsize", "compute variance explained")
    m <- .pca_matrix(se, assay, ntop = NULL)
    pca <- prcomp(t(m))
    pvar <- pca$sdev^2 / sum(pca$sdev^2)
    npc <- which(cumsum(pvar) >= min_cumvar)[1]
    cdata <- as.data.frame(colData(se))
    form <- as.formula(paste("pc ~", paste(vars, collapse = " + ")))

    ve <- vapply(seq_len(npc), function(k) {
        cdata$pc <- pca$x[, k]
        fit <- lm(form, data = cdata)
        es <- if (adjust) {
            effectsize::omega_squared(fit, partial = FALSE, ci = NULL)
        } else {
            effectsize::eta_squared(fit, partial = FALSE, ci = NULL)
        }
        prop <- pmax(es[[if (adjust) "Omega2" else "Eta2"]], 0)
        prop <- setNames(c(prop, 1 - sum(prop)),
                                c(es$Parameter, "Residuals"))
        out <- setNames(rep(0, length(vars) + 1),
                               c(vars, "Residuals"))
        out[intersect(names(prop), names(out))] <-
            prop[intersect(names(prop), names(out))]
        pvar[k] * out
    }, numeric(length(vars) + 1))

    ve <- rowSums(matrix(ve, nrow = length(vars) + 1)) / sum(pvar[seq_len(npc)])
    data.frame(variable = c(vars, "Residuals"), prop = ve)
}

#' Within-group standard deviations
#'
#' @param se A `SummarizedExperiment` object with log-scale values.
#' @param assay Assay name or index.
#' @param group_col Name of the colData column with groups.
#'
#' @return A data frame with one row per feature and group (groups with
#'   missing SDs are removed), with columns:
#'   - `feature` (character): feature ID.
#'   - `group` (character): group.
#'   - `sd` (numeric): within-group standard deviation of log2 values
#'     (approximately the coefficient of variation on the original
#'     scale).
#'
#' @importFrom matrixStats rowSds
#' @export
#' @examples
#' se <- sim_se()
#' gsd <- group_sd(se)
#' tapply(gsd$sd, gsd$group, median)
group_sd <- function(se, assay = 1, group_col = "group") {
    m <- .get_assay(se, assay)
    g <- .get_factor(se, group_col)
    sds <- vapply(levels(g), function(x) {
        rowSds(m[, g == x, drop = FALSE], na.rm = TRUE)
    }, numeric(nrow(m)))
    sds <- matrix(sds, nrow = nrow(m), dimnames = list(rownames(m),
                                                       levels(g)))
    out <- data.frame(
        feature = rep(rownames(m), each = ncol(sds)),
        group = rep(colnames(sds), times = nrow(m)),
        sd = as.vector(t(sds))
    )
    .as_df(out[!is.na(out$sd), ])
}

#' Heatmap of sample-sample correlations
#'
#' Pearson correlations between samples are computed on feature-centered
#' values, and samples are clustered hierarchically (average linkage, with
#' 1 - r as distance).
#'
#' @param se A `SummarizedExperiment` object without missing values.
#' @param assay Assay name or index.
#' @param annotation_cols colData columns shown as column annotations.
#' @param colors Optional named list of named color vectors for
#'   annotations (see [ComplexHeatmap::HeatmapAnnotation()]).
#' @param title Optional plot title.
#' @param fontsize Font size of sample names.
#'
#' @return A `ggplot` object (heatmap converted with ggplotify).
#'
#' @importFrom grid gpar
#' @importFrom stats as.dist cor hclust
#' @importFrom SummarizedExperiment colData
#' @export
#' @examples
#' if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
#'     requireNamespace("ggplotify", quietly = TRUE)) {
#'     plot_sample_cor(sim_se(prop_na = 0))
#' }
plot_sample_cor <- function(se, assay = 1, annotation_cols = "ploidy",
                            colors = NULL, title = NULL, fontsize = 6) {
    .require("ComplexHeatmap", "plot heatmaps")
    .require("circlize", "plot heatmaps")
    .require("ggplotify", "plot heatmaps")
    .check_coldata_cols(se, annotation_cols)
    m <- .pca_matrix(se, assay, ntop = NULL)
    cmat <- cor(m - rowMeans(m))
    cd <- as.data.frame(colData(se))[,
                                                           annotation_cols,
                                                           drop = FALSE]
    ann_args <- c(as.list(cd), if (!is.null(colors)) list(col = colors))
    ann <- do.call(ComplexHeatmap::HeatmapAnnotation, ann_args)
    hc <- hclust(as.dist(1 - cmat), method = "average")
    pal <- .pi3_palettes()$diverging
    hm <- ComplexHeatmap::Heatmap(
        cmat, name = "r",
        col = circlize::colorRamp2(c(-1, 0, 1), unname(pal)),
        top_annotation = ann, cluster_rows = hc, cluster_columns = hc,
        row_names_gp = gpar(fontsize = fontsize),
        column_names_gp = gpar(fontsize = fontsize),
        column_title = title
    )
    ggplotify::as.ggplot(hm)
}

#' Relative log abundance (RLE) plots
#'
#' Boxplots of log-scale values per sample, with features centered by
#' their median across samples (RLE; `center = TRUE`) or not (raw
#' distributions). Well-normalized data have RLE medians close to 0 and
#' similar spreads.
#'
#' @param se A `SummarizedExperiment` object with log-scale values.
#' @param assay Assay name or index.
#' @param fill_by Name of a colData column used for box colors.
#' @param center Logical indicating whether to center features by their
#'   medians.
#' @param colors Optional named vector of colors for `fill_by` levels.
#' @param title Optional plot title.
#'
#' @return A `ggplot` object.
#'
#' @importFrom ggplot2 aes element_text geom_boxplot geom_hline ggplot labs
#' @importFrom ggplot2 .data scale_fill_manual theme theme_classic
#' @importFrom matrixStats rowMedians
#' @importFrom tools toTitleCase
#' @export
#' @examples
#' plot_rle(sim_se())
plot_rle <- function(se, assay = 1, fill_by = "ploidy", center = TRUE,
                     colors = NULL, title = NULL) {
    .check_coldata_cols(se, fill_by)
    m <- .get_assay(se, assay)
    if (center) m <- m - rowMedians(m, na.rm = TRUE)
    df <- data.frame(
        sample = factor(rep(colnames(m), each = nrow(m)),
                        levels = colnames(m)),
        value = as.vector(m),
        fill = rep(as.character(se[[fill_by]]), each = nrow(m))
    )
    df <- df[!is.na(df$value), ]
    g <- ggplot(df, aes(x = sample, y = value)) +
        geom_boxplot(aes(fill = .data[["fill"]]),
                              outlier.size = 0.3) +
        theme_classic() +
        theme(axis.text.x = element_text(
            angle = 90, hjust = 1, vjust = 0.5, size = 6
        )) +
        labs(
            x = NULL, y = if (center) "Relative log abundance" else
                "Log abundance",
            fill = toTitleCase(gsub("_", " ", fill_by)), title = title
        )
    if (center) {
        g <- g + geom_hline(yintercept = 0, linetype = "dashed",
                                     color = "gray40")
    }
    if (!is.null(colors)) g <- g + scale_fill_manual(values = colors)
    g
}
