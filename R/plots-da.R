
# Visualization of differential abundance and enrichment results ----

#' Facet by data set (if present) and contrast
#' @importFrom ggplot2 facet_grid
#' @noRd
.facet_da <- function(df, scales = "free_y", drop = TRUE) {
    if ("dataset" %in% colnames(df)) {
        facet_grid(dataset ~ contrast, scales = scales, drop = drop)
    } else {
        facet_grid(. ~ contrast, scales = scales, drop = drop)
    }
}

#' Common theme for faceted plots
#' @importFrom ggplot2 element_rect theme theme_classic
#' @noRd
.theme_pi3 <- function() {
    theme_classic() +
        theme(
            strip.background = element_rect(fill = "gray95",
                                                     color = NA),
            legend.position = "bottom"
        )
}

#' Volcano plots
#'
#' @param da_stats Tidy DA statistics (see [fit_limma()] and
#'   [fit_deseq2()]), optionally with a `dataset` column (facet rows).
#' @param lfc Fold change cut-off shown as dashed lines.
#' @param title Plot title.
#'
#' @return A `ggplot` object faceted by data set and contrast.
#'
#' @importFrom ggplot2 aes geom_point geom_vline ggplot guide_legend guides labs
#' @importFrom ggplot2 scale_color_manual
#' @export
#' @examples
#' se <- sim_se()
#' res <- fit_limma(se, c(All = "(T1 + T2) / 2 - (D1 + D2) / 2"))
#' plot_volcano(res)
plot_volcano <- function(da_stats, lfc = log2(1.5),
                         title = "Feature-wise differential abundance") {
    da_stats <- da_stats[order(da_stats$da_class != "Unchanged"), ]
    ggplot(da_stats, aes(x = logFC, y = -log10(pval))) +
        geom_point(aes(color = da_class), alpha = 0.6,
                            size = 0.8) +
        scale_color_manual(values = pi3_palettes()$da, drop = FALSE) +
        .facet_da(da_stats) +
        geom_vline(xintercept = c(-lfc, lfc), color = "gray60",
                            linetype = "dashed") +
        .theme_pi3() +
        guides(color = guide_legend(
            override.aes = list(size = 2, alpha = 1), nrow = 2
        )) +
        labs(
            x = expression(Log[2] ~ "fold change"),
            y = expression(-Log[10] ~ italic(P)), title = title,
            subtitle = paste0(
                "Dark: Padj < cut-off and |log2FC| >= ", round(lfc, 2),
                "; light: smaller fold change"
            ),
            color = NULL
        )
}

#' Barplot of the number of up- and down-regulated features
#'
#' Each direction has two bars: all features with adjusted P-values below
#' the cut-off ('P only'), and those that also pass the fold change cut-off
#' ('P + FC', a subset of 'P only').
#'
#' @inheritParams plot_volcano
#'
#' @return A `ggplot` object.
#'
#' @importFrom ggplot2 aes expansion geom_col geom_text ggplot labs
#' @importFrom ggplot2 position_dodge scale_fill_manual scale_y_continuous
#' @export
#' @examples
#' se <- sim_se()
#' res <- fit_limma(se, pairwise_contrasts(levels(se$group), ref = "D1"))
#' plot_da_freq(res)
plot_da_freq <- function(da_stats,
                         title = "Frequency of DA features across contrasts") {
    by <- intersect(c("dataset", "contrast"), colnames(da_stats))
    counts <- count_da(da_stats, by = by)
    counts$n_tested <- NULL
    crit <- setdiff(colnames(counts), by)
    counts <- data.frame(
        counts[rep(seq_len(nrow(counts)), each = length(crit)), by,
               drop = FALSE],
        criterion = rep(crit, times = nrow(counts)),
        n = as.vector(t(as.matrix(counts[crit]))), check.names = FALSE
    )
    counts$direction <- factor(sub(" .*", "", counts$criterion),
                               levels = c("Up", "Down"))
    counts$criterion <- factor(counts$criterion,
                               levels = names(pi3_palettes()$criterion))
    pd <- position_dodge(width = 0.9)
    ggplot(counts, aes(x = direction, y = n,
                                         fill = criterion)) +
        geom_col(position = pd) +
        geom_text(aes(label = n), position = pd,
                           vjust = -0.3, size = 2) +
        scale_fill_manual(values = pi3_palettes()$criterion) +
        scale_y_continuous(
            expand = expansion(mult = c(0.01, 0.2))
        ) +
        .facet_da(counts) +
        .theme_pi3() +
        labs(title = title, subtitle = "P + FC is a subset of P only",
                      x = NULL, y = "N", fill = NULL)
}

#' Barplot of features with differential detection
#'
#' @param dd_stats Output of [test_detection()], optionally with a
#'   `dataset` column.
#'
#' @return A `ggplot` object.
#'
#' @importFrom ggplot2 aes expansion geom_col geom_text ggplot labs
#' @importFrom ggplot2 scale_fill_manual scale_y_continuous theme
#' @export
#' @examples
#' se <- sim_se(prop_na = 0.2)
#' dd <- test_detection(se, pairwise_contrasts(levels(se$group), ref = "D1"),
#'     min_n = 2)
#' plot_dd_freq(dd)
plot_dd_freq <- function(dd_stats) {
    by <- intersect(c("dataset", "contrast"), colnames(dd_stats))
    df <- dd_stats[dd_stats$detection != "Unchanged", , drop = FALSE]
    df$detection <- factor(df$detection, levels = c("Gained", "Lost"))
    # counts for all combinations, including zeros
    vars <- c(by, "detection")
    lv <- lapply(df[vars], function(x) {
        if (is.factor(x)) levels(x) else sort(unique(x), method = "radix")
    })
    grid <- expand.grid(lv, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    grid <- grid[do.call(order, c(unname(as.list(grid)), method = "radix")), ,
                 drop = FALSE]
    for (v in vars) {
        if (is.factor(df[[v]])) grid[[v]] <- factor(grid[[v]], levels(df[[v]]))
    }
    key <- function(d) do.call(paste, c(lapply(d[vars], as.character),
                                        sep = "\r"))
    grid$n <- as.integer(table(factor(key(df), levels = key(grid))))
    df <- .as_df(grid)
    ggplot(df, aes(x = detection, y = n)) +
        geom_col(aes(fill = detection)) +
        geom_text(aes(label = n), vjust = -0.3, size = 3) +
        scale_fill_manual(values = pi3_palettes()$detection) +
        scale_y_continuous(
            expand = expansion(mult = c(0.01, 0.15))
        ) +
        .facet_da(df, drop = FALSE) +
        .theme_pi3() +
        theme(legend.position = "none") +
        labs(
            title = "Features with differential detection",
            subtitle = paste("Detected mostly in the test (gained) or in",
                             "the reference (lost) groups"),
            x = NULL, y = "N"
        )
}

#' UpSet plot for a named list of sets
#'
#' Only the `max_combs` largest intersections are shown. For directional
#' sets (names ending in '_up' or '_down'; see [make_sets()]), set-size
#' bars are red (up) or blue (down).
#'
#' @param sets Named list of character vectors.
#' @param title Plot title.
#' @param order Optional order of sets (see [set_order()]).
#' @param max_combs Maximum number of intersections.
#' @param row_title Title of set rows.
#' @param fontsize Base font size.
#'
#' @return A `ggplot` object, or `NULL` if fewer than two non-empty sets.
#'
#' @importFrom grDevices colorRampPalette
#' @importFrom grid gpar unit
#' @export
#' @examples
#' if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
#'     requireNamespace("ggplotify", quietly = TRUE)) {
#'     sets <- list(A_up = letters[1:10], B_up = letters[5:12],
#'         A_down = LETTERS[1:5])
#'     plot_upset_sets(sets)
#' }
plot_upset_sets <- function(sets, title = NULL, order = NULL, max_combs = 40,
                            row_title = NULL, fontsize = 10) {
    .require("ComplexHeatmap", "plot UpSet plots")
    .require("ggplotify", "plot UpSet plots")
    sets <- sets[lengths(sets) > 0]
    if (length(sets) < 2) return(NULL)
    cm <- ComplexHeatmap::make_comb_mat(sets)
    cs <- ComplexHeatmap::comb_size(cm)
    if (length(cs) > max_combs) {
        cm <- cm[order(cs, decreasing = TRUE)[seq_len(max_combs)]]
    }
    sn <- ComplexHeatmap::set_name(cm)
    so <- if (is.null(order)) names(sets) else intersect(order, sn)
    deg <- ComplexHeatmap::comb_degree(cm)
    pal <- colorRampPalette(
        c("#000000", "#E69F00", "#56B4E9", "#009E73", "#CC79A7")
    )(max(5, max(deg)))
    dir_pal <- pi3_palettes()$direction
    set_cols <- ifelse(grepl("_up$", sn), dir_pal[["Up"]],
                       ifelse(grepl("_down$", sn), dir_pal[["Down"]],
                              "gray40"))
    gp <- gpar(fontsize = fontsize)
    small <- gpar(fontsize = fontsize - 2)
    p <- ComplexHeatmap::UpSet(
        cm, set_order = so, comb_col = pal[deg],
        pt_size = unit(fontsize / 4, "mm"), lwd = fontsize / 5,
        top_annotation = ComplexHeatmap::upset_top_annotation(
            cm, add_numbers = TRUE, numbers_gp = small, numbers_rot = 0,
            annotation_name_gp = small, axis_param = list(gp = small),
            height = unit(fontsize * 3, "mm")
        ),
        right_annotation = ComplexHeatmap::upset_right_annotation(
            cm, add_numbers = TRUE, gp = gpar(fill = set_cols),
            numbers_gp = small, annotation_name_gp = small,
            axis_param = list(gp = small)
        ),
        row_names_gp = gp,
        height = unit(length(so) * fontsize * 0.5, "mm"),
        row_title = row_title, row_title_gp = gp,
        column_title = title, column_title_gp = gp
    )
    ggplotify::as.ggplot(p)
}

#' UpSet plot of differentially abundant features across contrasts
#'
#' @inheritParams plot_volcano
#' @param criterion Column used to define DA features: `"regulation"`
#'   (adjusted P-value only) or `"regulation_fc"` (adjusted P-value + fold
#'   change).
#' @param directional Logical. If `TRUE`, sets are contrasts x directions.
#' @inheritParams plot_upset_sets
#'
#' @return A `ggplot` object, or `NULL` if fewer than two non-empty sets.
#'
#' @export
#' @examples
#' if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
#'     requireNamespace("ggplotify", quietly = TRUE)) {
#'     se <- sim_se()
#'     res <- fit_limma(se, pairwise_contrasts(levels(se$group), ref = "D1"))
#'     plot_upset(res)
#' }
plot_upset <- function(da_stats, title = NULL, criterion = "regulation",
                       directional = TRUE, max_combs = 40, fontsize = 10) {
    df <- da_stats[da_stats[[criterion]] != "Unchanged", , drop = FALSE]
    df$direction <- df[[criterion]]
    sets <- make_sets(df, "feature", directional = directional)
    lv <- if (is.factor(da_stats$contrast)) levels(da_stats$contrast) else
        unique(da_stats$contrast)
    plot_upset_sets(
        sets, title = title, order = set_order(lv, directional),
        max_combs = max_combs,
        row_title = if (directional) "Contrast x direction" else "Contrast",
        fontsize = fontsize
    )
}

#' Heatmap of log2 fold changes across contrasts
#'
#' Shows the `max_features` DA features with the smallest adjusted
#' P-values (in any contrast).
#'
#' @inheritParams plot_volcano
#' @param max_features Maximum number of features.
#' @param show_names Logical indicating whether to show feature names.
#'   Default: only if there are <= 50 features.
#'
#' @return A `ggplot` object, or `NULL` if fewer than two DA features.
#'
#' @importFrom grid gpar
#' @importFrom stats quantile
#' @export
#' @examples
#' if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
#'     requireNamespace("ggplotify", quietly = TRUE)) {
#'     se <- sim_se()
#'     res <- fit_limma(se, pairwise_contrasts(levels(se$group), ref = "D1"))
#'     plot_lfc_heatmap(res)
#' }
plot_lfc_heatmap <- function(da_stats, title = NULL, max_features = 100,
                             show_names = NULL) {
    .require("ComplexHeatmap", "plot heatmaps")
    .require("circlize", "plot heatmaps")
    .require("ggplotify", "plot heatmaps")
    sig <- da_stats[da_stats$regulation != "Unchanged", , drop = FALSE]
    if (nrow(sig) == 0) return(NULL)
    minp <- tapply(sig$padj, sig$feature, min)
    feats <- names(sort(minp))[seq_len(min(max_features, length(minp)))]
    if (length(feats) < 2) return(NULL)
    df <- da_stats[da_stats$feature %in% feats, c("feature", "contrast",
                                                  "logFC")]
    cons <- if (is.factor(df$contrast)) {
        intersect(levels(df$contrast), as.character(df$contrast))
    } else {
        unique(df$contrast)
    }
    rows <- unique(df$feature)
    m <- matrix(0, nrow = length(rows), ncol = length(cons),
                dimnames = list(rows, cons))
    m[cbind(match(df$feature, rows),
            match(as.character(df$contrast), cons))] <- df$logFC
    m[is.na(m)] <- 0
    lim <- quantile(abs(m), 0.98)
    if (is.null(show_names)) show_names <- nrow(m) <= 50
    hm <- ComplexHeatmap::Heatmap(
        m, name = "log2FC",
        col = circlize::colorRamp2(c(-lim, 0, lim),
                                   unname(pi3_palettes()$diverging)),
        cluster_columns = FALSE, show_row_names = show_names,
        row_names_gp = gpar(fontsize = 6), column_title = title
    )
    ggplotify::as.ggplot(hm)
}

#' Heatmap of NES for significant terms across contrasts
#'
#' Shows the `top_n` terms significant in the largest number of contrasts
#' (ties broken by the smallest P-value), ordered by mean NES. Cells are
#' colored by NES, and adjusted P-values are indicated with symbols
#' (* < 0.05, ** < 0.01, *** < 0.001). Gray cells indicate terms that were
#' not tested in a contrast.
#'
#' @param gsea GSEA results (see [run_gsea()]), optionally with a
#'   `dataset` column (facets).
#' @param alpha Cut-off for adjusted P-values used to select terms.
#' @param top_n Maximum number of terms.
#' @param title Plot title.
#' @param width Maximum width of term labels.
#'
#' @return A `ggplot` object, or `NULL` if no term is significant.
#'
#' @importFrom ggplot2 aes element_blank element_rect element_text facet_grid
#' @importFrom ggplot2 geom_text geom_tile ggplot labs scale_fill_gradient2
#' @importFrom ggplot2 scale_x_discrete scale_y_discrete theme theme_minimal
#' @export
#' @examples
#' gsea <- data.frame(term = c("t1", "t1", "t2", "t2"),
#'     name = c("Term 1", "Term 1", "Term 2", "Term 2"),
#'     contrast = c("A", "B", "A", "B"), NES = c(2, 1.5, -1.8, -0.5),
#'     pval = c(0.0001, 0.01, 0.001, 0.5), padj = c(0.001, 0.04, 0.01, 0.6))
#' plot_nes(gsea)
plot_nes <- function(gsea, alpha = 0.05, top_n = 30, title = NULL,
                     width = 70) {
    sig <- gsea[gsea$padj < alpha & !is.na(gsea$padj), , drop = FALSE]
    if (nrow(sig) == 0) return(NULL)
    # terms significant in most contrasts (ties: smallest P-value)
    by_term <- split(sig$pval, sig$term)
    n_sig <- lengths(by_term)
    min_p <- vapply(by_term, min, numeric(1))
    top <- names(by_term)[order(-n_sig, min_p, names(by_term),
                                method = "radix")]
    top <- top[seq_len(min(top_n, length(top)))]
    pdata <- as.data.frame(gsea[gsea$term %in% top, , drop = FALSE])
    lab <- paste0(pdata$name, " (", sub(".*__", "", pdata$term), ")")
    pdata$label <- ifelse(nchar(lab) > width,
                          paste0(substr(lab, 1, width - 3), "..."), lab)
    lvl <- names(sort(tapply(pdata$NES, pdata$label, mean)))
    pdata$label <- factor(pdata$label, levels = lvl)
    pdata$contrast <- factor(pdata$contrast)
    facet <- intersect("dataset", colnames(pdata))
    # add empty cells for terms not tested in some contrasts
    vars <- c(facet, "contrast", "label")
    lv <- lapply(pdata[vars], function(x) {
        if (is.factor(x)) levels(x) else sort(unique(x), method = "radix")
    })
    grid <- expand.grid(lv, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    key <- function(d) do.call(paste, c(lapply(d[vars], as.character),
                                        sep = "\r"))
    miss <- grid[!key(grid) %in% key(pdata), , drop = FALSE]
    if (nrow(miss) > 0) {
        empty <- pdata[rep(NA_integer_, nrow(miss)), , drop = FALSE]
        for (v in vars) {
            empty[[v]] <- if (is.factor(pdata[[v]])) {
                factor(miss[[v]], levels = levels(pdata[[v]]))
            } else {
                miss[[v]]
            }
        }
        pdata <- rbind(pdata, empty)
    }
    pdata <- .as_df(pdata)
    pdata$symbol <- .p_symbol(pdata$padj)
    lim <- max(abs(pdata$NES), na.rm = TRUE)
    pal <- pi3_palettes()$diverging
    g <- ggplot(pdata, aes(x = contrast, y = label)) +
        geom_tile(aes(fill = NES), color = "white",
                           linewidth = 0.4) +
        geom_text(
            aes(label = symbol), size = 3.5, vjust = 0.75
        ) +
        scale_fill_gradient2(
            low = pal[["low"]], mid = pal[["mid"]], high = pal[["high"]],
            midpoint = 0, limits = c(-lim, lim), na.value = "gray85"
        ) +
        scale_x_discrete(expand = c(0, 0)) +
        scale_y_discrete(expand = c(0, 0)) +
        theme_minimal() +
        theme(
            panel.grid = element_blank(),
            strip.background = element_rect(fill = "gray95",
                                                     color = NA),
            axis.text.x = element_text(angle = 45, hjust = 1)
        ) +
        labs(
            x = NULL, y = NULL, title = title,
            subtitle = "Padj: * < 0.05, ** < 0.01, *** < 0.001"
        )
    if (length(facet) > 0) {
        g <- g + facet_grid(~ dataset, scales = "free_x",
                                     space = "free_x")
    }
    g
}
