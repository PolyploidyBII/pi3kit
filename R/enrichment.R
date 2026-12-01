
#' Split a tidy data frame into groups
#'
#' Returns a list with `groups` (list of data frames) and `meta` (data
#' frame with one row per group and the `by` columns).
#' @noRd
.split_by <- function(x, by) {
    miss <- setdiff(by, colnames(x))
    if (length(miss) > 0) {
        stop("Columns not found in 'x': ", paste(miss, collapse = ", "),
             call. = FALSE)
    }
    x <- as.data.frame(x)
    gi <- .group_index(x, by)
    list(groups = lapply(gi$index, function(i) x[i, , drop = FALSE]),
         meta = gi$keys)
}

#' Run an enrichment function on each element of a list and combine
#' @noRd
.run_each <- function(items, meta, fun) {
    res <- lapply(seq_along(items), function(i) {
        df <- fun(items[[i]], i)
        if (is.null(df) || nrow(df) == 0) return(NULL)
        cbind(meta[rep(i, nrow(df)), , drop = FALSE], df)
    })
    res <- do.call(rbind, res)
    if (!is.null(res)) rownames(res) <- NULL
    res
}

#' Empty enrichment result
#' @importFrom stats setNames
#' @noRd
.empty_result <- function(meta_cols, cols) {
    all_cols <- c(meta_cols, cols)
    setNames(data.frame(matrix(nrow = 0, ncol = length(all_cols))), all_cols)
}

#' Overrepresentation analysis
#'
#' Runs [clusterProfiler::enricher()] for sets of features, e.g., up- and
#' down-regulated features in each contrast.
#'
#' @param x Either a tidy data frame of DE/DA statistics (as returned by
#'   [fit_deseq2()] or the `stats` element of [fit_limma()] output), or a
#'   named list of character vectors (feature IDs). For data frames,
#'   features are split by the `by` columns and by direction
#'   (`direction_col`), and 'Unchanged' features are not used as sets.
#' @param t2g Data frame with term-to-feature mappings (columns: term,
#'   feature).
#' @param t2n Optional data frame with term-to-name mappings (columns:
#'   term, name).
#' @param universe Background features. If `NULL` (default; only for data
#'   frames), all features in each group of `by` (i.e., all tested
#'   features) are used. Otherwise, a character vector (used for all sets)
#'   or, if `x` is a list, a list of character vectors with the same names
#'   as `x`.
#' @param by (Data frames only) Names of the columns defining groups of
#'   results, e.g., `"contrast"`, or `c("dataset", "contrast")` for
#'   combined results from multiple data sets. Use `NULL` for a single
#'   group.
#' @param direction_col (Data frames only) Name of the column with
#'   directions ('Up', 'Down', or 'Unchanged'), e.g., `"regulation"` or
#'   `"regulation_fc"`.
#' @param min_size,max_size Minimum and maximum term sizes.
#'
#' @return A data frame with one row per set and tested term (no P-value
#'   cut-off), with columns:
#'   - If `x` is a data frame: the `by` columns (same types as in `x`)
#'     and `direction` (character; 'Up' or 'Down'). If `x` is a list:
#'     `set` (character; list names).
#'   - `term` (character): term ID.
#'   - `name` (character): term name (from `t2n`; the term ID if `t2n` is
#'     `NULL`).
#'   - `GeneRatio` (character): number of features in the set annotated
#'     to the term / number of features in the set annotated to any term
#'     (e.g., '15/120').
#'   - `BgRatio` (character): same as `GeneRatio`, for the universe.
#'   - `pval` (numeric): P-value of the hypergeometric test.
#'   - `padj` (numeric): Benjamini-Hochberg adjusted P-value (within set).
#'   - `features` (character): features in the set annotated to the term,
#'     separated by '/'.
#'   - `n` (integer): number of features in `features`.
#'
#' @importFrom clusterProfiler enricher
#' @export
#' @examples
#' t2g <- data.frame(term = rep(c("T1", "T2"), each = 10),
#'     feature = c(letters[1:10], letters[11:20]))
#'
#' # From a list of sets
#' sets <- list(Up = letters[1:8], Down = letters[11:13])
#' run_ora(sets, t2g = t2g, universe = letters, min_size = 2)
#'
#' # From a table of DE statistics
#' stats <- data.frame(feature = letters, contrast = "A",
#'     regulation = rep(c("Up", "Unchanged"), c(8, 18)))
#' run_ora(stats, t2g = t2g, min_size = 2)
run_ora <- function(x, t2g, t2n = NULL, universe = NULL, by = "contrast",
                    direction_col = "regulation", min_size = 5,
                    max_size = 500) {
    if (is.data.frame(x)) {
        sp <- .split_by(x, by)
        univ <- lapply(sp$groups, function(g) unique(as.character(g$feature)))
        sets <- list(); meta <- list(); us <- list()
        for (i in seq_along(sp$groups)) {
            g <- sp$groups[[i]]
            for (d in c("Up", "Down")) {
                f <- unique(as.character(g$feature[g[[direction_col]] %in% d]))
                if (length(f) == 0) next
                sets <- c(sets, list(f))
                us <- c(us, list(if (is.null(universe)) univ[[i]] else
                    universe))
                meta <- c(meta, list(cbind(sp$meta[i, , drop = FALSE],
                                           direction = d)))
            }
        }
        meta <- if (length(meta) > 0) do.call(rbind, meta) else
            cbind(sp$meta[0, , drop = FALSE], direction = character())
    } else {
        if (is.null(universe)) {
            stop("'universe' is required when 'x' is a list.", call. = FALSE)
        }
        sets <- x[lengths(x) > 0]
        us <- if (is.list(universe)) universe[names(sets)] else
            rep(list(universe), length(sets))
        meta <- data.frame(set = names(sets))
    }
    res <- .run_each(sets, meta, function(s, i) {
        e <- suppressMessages(enricher(
            gene = s, universe = us[[i]], TERM2GENE = t2g,
            TERM2NAME = if (is.null(t2n)) NA else t2n,
            minGSSize = min_size, maxGSSize = max_size,
            pvalueCutoff = 1, qvalueCutoff = 1
        ))
        if (is.null(e)) return(NULL)
        df <- as.data.frame(e)
        if (nrow(df) == 0) return(NULL)
        data.frame(
            term = df$ID, name = df$Description, GeneRatio = df$GeneRatio,
            BgRatio = df$BgRatio, pval = df$pvalue, padj = df$p.adjust,
            features = df$geneID, n = df$Count
        )
    })
    if (is.null(res)) {
        return(.empty_result(colnames(meta), c(
            "term", "name", "GeneRatio", "BgRatio", "pval", "padj",
            "features", "n"
        )))
    }
    .as_df(res)
}

#' Rank-based enrichment analysis (GSEA)
#'
#' Runs [clusterProfiler::GSEA()] (fgsea method) on features ranked by a
#' statistic (e.g., moderated t or Wald statistics), for each contrast.
#'
#' @param x Either a tidy data frame of DE/DA statistics (as returned by
#'   [fit_deseq2()] or the `stats` element of [fit_limma()] output), or a
#'   named list of named numeric vectors (ranking statistics, named by
#'   feature ID). Data frames are split by the `by` columns, and must have
#'   unique features within each group.
#' @inheritParams run_ora
#' @param stat_col (Data frames only) Name of the column with ranking
#'   statistics.
#' @param seed Random seed (for reproducible permutation P-values).
#'
#' @return A data frame with one row per ranked list and tested term (no
#'   P-value cut-off), with columns:
#'   - If `x` is a data frame: the `by` columns (same types as in `x`).
#'     If `x` is a list: `set` (character; list names).
#'   - `term` (character): term ID.
#'   - `name` (character): term name (from `t2n`; the term ID if `t2n` is
#'     `NULL`).
#'   - `size` (integer): number of ranked features annotated to the term.
#'   - `NES` (numeric): normalized enrichment score (positive: enriched
#'     at the top of the ranking, i.e., high statistics).
#'   - `pval` (numeric): permutation P-value.
#'   - `padj` (numeric): Benjamini-Hochberg adjusted P-value (within
#'     ranked list).
#'   - `core_features` (character): leading-edge features, separated by
#'     '/'.
#'
#' @importFrom clusterProfiler GSEA
#' @importFrom stats setNames
#' @importFrom withr with_seed
#' @export
#' @examples
#' set.seed(1)
#' x <- stats::setNames(rnorm(200), paste0("g", 1:200))
#' x[1:20] <- x[1:20] + 3
#' t2g <- data.frame(term = rep(c("T1", "T2"), each = 20),
#'     feature = paste0("g", c(1:20, 101:120)))
#'
#' # From a table of DE statistics
#' stats <- data.frame(feature = names(x), contrast = "A", stat = x)
#' run_gsea(stats, t2g = t2g)
#'
#' # From a list of ranked statistics
#' run_gsea(list(A = x), t2g = t2g)
run_gsea <- function(x, t2g, t2n = NULL, by = "contrast", stat_col = "stat",
                     min_size = 5, max_size = 500, seed = 123) {
    if (is.data.frame(x)) {
        sp <- .split_by(x, by)
        ranked <- lapply(sp$groups, function(g) {
            if (anyDuplicated(g$feature)) {
                stop("Features must be unique within each group of 'by'.",
                     call. = FALSE)
            }
            setNames(g[[stat_col]], g$feature)
        })
        meta <- sp$meta
    } else {
        ranked <- x
        meta <- data.frame(set = names(x))
    }
    res <- .run_each(ranked, meta, function(r, i) {
        r <- sort(r[!is.na(r)], decreasing = TRUE)
        gsea <- function() {
            suppressWarnings(GSEA(
                geneList = r, TERM2GENE = t2g,
                TERM2NAME = if (is.null(t2n)) NA else t2n,
                minGSSize = min_size, maxGSSize = max_size, pvalueCutoff = 1,
                eps = 0, seed = FALSE, verbose = FALSE
            ))
        }
        e <- tryCatch(with_seed(seed, gsea()), error = function(e) NULL)
        if (is.null(e)) return(NULL)
        df <- as.data.frame(e)
        if (nrow(df) == 0) return(NULL)
        data.frame(
            term = df$ID, name = df$Description, size = df$setSize,
            NES = df$NES, pval = df$pvalue, padj = df$p.adjust,
            core_features = df$core_enrichment
        )
    })
    if (is.null(res)) {
        return(.empty_result(colnames(meta), c(
            "term", "name", "size", "NES", "pval", "padj", "core_features"
        )))
    }
    .as_df(res)
}

#' Remove redundant enriched terms
#'
#' Within each group (e.g., data set and contrast), terms are sorted by
#' P-value, and a term is removed if its feature set has Jaccard similarity
#' at least `threshold` with a more significant term that was kept.
#'
#' @param res A data frame of enrichment results with columns `term` and
#'   `pval` (see [run_ora()] and [run_gsea()]).
#' @param t2g Data frame with term-to-feature mappings (columns: term,
#'   feature).
#' @param threshold Jaccard similarity threshold.
#' @param group_vars Columns defining groups of results (columns not
#'   present in `res` are ignored).
#'
#' @return `res` (as a data frame, with the same columns) without redundant
#'   terms, sorted by P-value within groups.
#'
#' @export
#' @examples
#' t2g <- data.frame(term = rep(c("T1", "T2", "T3"), each = 4),
#'     feature = c("a", "b", "c", "d", "a", "b", "c", "e", "x", "y", "z", "w"))
#' res <- data.frame(dataset = "x", contrast = "A",
#'     term = c("T1", "T2", "T3"), pval = c(0.001, 0.01, 0.02))
#' reduce_redundancy(res, t2g, threshold = 0.5)
reduce_redundancy <- function(res, t2g, threshold = 0.7,
                              group_vars = c("set", "dataset", "contrast",
                                             "direction")) {
    tsets <- split(as.character(t2g[[2]]), as.character(t2g[[1]]))
    jaccard <- function(a, b) {
        length(intersect(a, b)) / length(union(a, b))
    }
    group_vars <- intersect(group_vars, colnames(res))
    res <- as.data.frame(res)
    gi <- .group_index(res, group_vars)
    keep_rows <- lapply(gi$index, function(i) {
        i <- i[order(res$pval[i])]
        keep <- character(0)
        for (t in res$term[i]) {
            red <- vapply(keep, function(k) {
                jaccard(tsets[[t]], tsets[[k]]) >= threshold
            }, logical(1))
            if (!any(red)) keep <- c(keep, t)
        }
        i[res$term[i] %in% keep]
    })
    .as_df(res[unlist(keep_rows), , drop = FALSE])
}

#' Self-contained gene/metabolite set tests with limma::fry
#'
#' Tests whether features in each set change together, using the same
#' design, contrasts, and sample weights as [fit_limma()]. Only features
#' without missing values are used.
#'
#' @inheritParams fit_limma
#' @param t2g Data frame with term-to-feature mappings (columns: term,
#'   feature).
#' @param t2n Optional data frame with term-to-name mappings (columns:
#'   term, name).
#' @param min_size,max_size Minimum and maximum set sizes (after
#'   intersecting with features without missing values).
#'
#' @return A data frame with one row per term and contrast, sorted by contrast
#'   and P-value, with columns:
#'   - `term` (character): term ID.
#'   - `contrast` (factor): contrast name, with levels in the order of
#'     `contrasts`.
#'   - `size` (integer): number of features in the set (after removing
#'     features with missing values).
#'   - `direction` (character): 'Up' or 'Down', the net direction of
#'     change of the set.
#'   - `pval` (numeric): P-value of the [limma::fry()] test.
#'   - `padj` (numeric): Benjamini-Hochberg adjusted P-value (within
#'     contrast).
#'   - `name` (character): term name (only if `t2n` is given).
#'
#' @importFrom limma fry
#' @importFrom stats complete.cases p.adjust setNames
#' @export
#' @examples
#' se <- sim_se(prop_na = 0)
#' t2g <- data.frame(term = rep(c("DA", "random"), each = 20),
#'     feature = rownames(se)[c(1:20, 201:220)])
#' fry_sets(se, c(All = "(T1 + T2) / 2 - (D1 + D2) / 2"), t2g = t2g)
fry_sets <- function(se, contrasts, t2g, t2n = NULL, assay = 1,
                     group_col = "group", weights = "group",
                     block_cols = NULL, min_size = 3, max_size = 500,
                     trend = TRUE, robust = TRUE) {
    y <- .get_assay(se, assay)
    design <- make_design(se, group_col, block_cols)
    cmat <- make_contrast_matrix(contrasts, design)
    w <- if (is.numeric(weights)) weights else
        estimate_weights(se, design, strategy = weights, assay = assay)
    ok <- complete.cases(y)
    y <- y[ok, , drop = FALSE]
    idx <- lapply(split(as.character(t2g[[2]]), as.character(t2g[[1]])),
                  function(k) intersect(k, rownames(y)))
    idx <- idx[lengths(idx) >= min_size & lengths(idx) <= max_size]
    if (length(idx) == 0) {
        return(data.frame(
            term = character(), contrast = character(), size = integer(),
            direction = character(), pval = numeric(), padj = numeric()
        ))
    }
    wm <- matrix(w, nrow = nrow(y), ncol = ncol(y), byrow = TRUE)
    res <- lapply(colnames(cmat), function(x) {
        fr <- fry(
            y, index = idx, design = design, contrast = cmat[, x],
            weights = wm, trend = trend, robust = robust, sort = "none"
        )
        data.frame(
            contrast = x, term = rownames(fr), size = fr$NGenes,
            direction = fr$Direction, pval = fr$PValue,
            padj = p.adjust(fr$PValue, "BH")
        )
    })
    res <- do.call(rbind, res)
    if (!is.null(t2n)) {
        t2n <- setNames(as.data.frame(t2n)[, seq_len(2)],
                               c("term", "name"))
        res <- merge(res, unique(t2n), by = "term", all.x = TRUE, sort = FALSE)
    }
    res$contrast <- factor(res$contrast, levels = colnames(cmat))
    .as_df(res[order(res$contrast, res$pval), ])
}

#' Table of NES values per contrast for the top enriched terms
#'
#' Each cell shows the NES and a symbol for adjusted P-values (* < 0.05,
#' ** < 0.01, *** < 0.001). Terms are ranked by their largest absolute NES
#' among significant contrasts.
#'
#' @param gsea GSEA results for a single data set and database (see
#'   [run_gsea()]).
#' @param contrasts Optional contrast names (columns), in order.
#' @param top_n Maximum number of terms.
#' @param alpha Cut-off for adjusted P-values.
#'
#' @return A data frame with one row per term (sorted by decreasing
#'   absolute NES), with columns:
#'   - `term` (character): term name (column `name` of `gsea`).
#'   - One column per contrast (character), named after the contrast,
#'     with NES values (2 decimals) followed by significance symbols, or
#'     '-' if the term was not tested in the contrast.
#'
#' @export
#' @examples
#' gsea <- data.frame(term = c("t1", "t1", "t2"), name = c("A", "A", "B"),
#'     contrast = c("c1", "c2", "c1"), NES = c(2, 1.5, -1.8),
#'     padj = c(0.001, 0.2, 0.01))
#' nes_table(gsea)
nes_table <- function(gsea, contrasts = NULL, top_n = 50, alpha = 0.05) {

    if (is.null(contrasts)) contrasts <- unique(as.character(gsea$contrast))
    gsea <- as.data.frame(gsea)
    sig <- gsea[!is.na(gsea$padj) & gsea$padj < alpha, , drop = FALSE]
    # top terms by largest absolute NES among significant contrasts
    max_nes <- vapply(split(abs(sig$NES), sig$term), max, numeric(1))
    max_nes <- max_nes[order(-max_nes, names(max_nes), method = "radix")]
    max_nes <- max_nes[seq_len(min(top_n, length(max_nes)))]
    d <- gsea[gsea$term %in% names(max_nes), , drop = FALSE]
    d$max_nes <- unname(max_nes[d$term])
    d$value <- paste0(sprintf("%.2f", d$NES), .p_symbol(d$padj))
    d$contrast <- factor(as.character(d$contrast), levels = contrasts)
    d <- d[!is.na(d$contrast), , drop = FALSE]
    d <- d[order(-d$max_nes, d$name, d$contrast, method = "radix"), ]
    terms <- unique(d$name)
    tab <- matrix("-", nrow = length(terms), ncol = length(contrasts),
                  dimnames = list(NULL, contrasts))
    tab[cbind(match(d$name, terms), as.integer(d$contrast))] <- d$value
    out <- data.frame(term = terms, tab, check.names = FALSE)

    out
}
