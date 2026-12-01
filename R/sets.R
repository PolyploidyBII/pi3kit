
#' Build a named list of sets
#'
#' Creates sets of items (e.g., features or pathways) per contrast and,
#' optionally, direction.
#'
#' @param df A data frame with one row per item and contrast.
#' @param id Name of the column with item IDs.
#' @param contrast,direction Names of the columns with contrasts and
#'   directions ('Up'/'Down').
#' @param directional Logical. If `TRUE`, sets are defined by contrast and
#'   direction (e.g., 'T1 vs D1_up'); otherwise, by contrast only.
#' @param prefix Optional prefix for set names (e.g., 'Proteome').
#'
#' @return A named list of character vectors.
#'
#' @export
#' @examples
#' df <- data.frame(
#'     feature = c("a", "b", "a", "c"), contrast = c("A", "A", "B", "B"),
#'     direction = c("Up", "Down", "Up", "Up")
#' )
#' make_sets(df, "feature")
#' make_sets(df, "feature", directional = FALSE)
make_sets <- function(df, id, contrast = "contrast", direction = "direction",
                      directional = TRUE, prefix = NULL) {
    if (nrow(df) == 0) return(list())
    lab <- as.character(df[[contrast]])
    if (directional) lab <- paste0(lab, "_", tolower(df[[direction]]))
    if (!is.null(prefix)) lab <- paste(prefix, lab, sep = "_")
    lapply(split(as.character(df[[id]]), lab), unique)
}

#' Order of set names
#'
#' @param contrasts Contrast names, in the desired order.
#' @param directional Logical indicating whether set names include
#'   directions (see [make_sets()]).
#' @param prefix Optional prefix(es) of set names.
#'
#' @return A character vector of set names.
#'
#' @export
#' @examples
#' set_order(c("A", "B"))
set_order <- function(contrasts, directional = TRUE, prefix = NULL) {
    s <- if (directional) {
        as.vector(rbind(paste0(contrasts, "_up"), paste0(contrasts, "_down")))
    } else {
        contrasts
    }
    if (!is.null(prefix)) s <- as.vector(t(outer(prefix, s, paste, sep = "_")))
    s
}

#' Identify terms significant in multiple contrasts
#'
#' Counts, for each item (e.g., feature or pathway) and, optionally,
#' direction, the number of contrasts in which it is significant, overall
#' and per set of contrasts (e.g., all tetraploid lines vs the same diploid
#' line).
#'
#' @param df A data frame with significant items only, with one row per
#'   item and contrast, and columns `contrast` and `direction` (if
#'   `directional = TRUE`).
#' @param id_cols Names of the columns identifying items.
#' @param contrast_sets Optional named character vector mapping contrasts
#'   (names) to sets (values), e.g., `c("T1 vs D1" = "Ref: D1")`. Only
#'   contrasts in `contrast_sets` are used. If `NULL`, all contrasts are
#'   used and only total counts are returned.
#' @param direction Name of the column with directions.
#' @param directional Logical indicating whether to count items separately
#'   by direction.
#'
#' @return A data frame with one row per item (and direction), sorted by
#'   decreasing counts, with columns:
#'   - The `id_cols` (character).
#'   - `direction` (character; only if `directional = TRUE`): direction.
#'   - `n_<set>` (integer; one column per set, only if `contrast_sets` is
#'     given): number of contrasts of the set in which the item is
#'     significant.
#'   - `n_contrasts` (integer): total number of contrasts in which the item
#'     is significant.
#'   - `contrasts` (character): contrasts in which the item is
#'     significant, separated by ', ' (with directions, e.g.,
#'     'A:Up, B:Down', if `directional = FALSE`).
#'
#' @export
#' @examples
#' df <- data.frame(
#'     feature = c("a", "a", "a", "b"),
#'     contrast = c("T1 vs D1", "T2 vs D1", "T1 vs D2", "T1 vs D1"),
#'     direction = "Up"
#' )
#' sets <- c("T1 vs D1" = "D1", "T2 vs D1" = "D1", "T1 vs D2" = "D2")
#' shared_across_contrasts(df, "feature", contrast_sets = sets)
shared_across_contrasts <- function(df, id_cols, contrast_sets = NULL,
                                    direction = "direction",
                                    directional = TRUE) {
    df <- as.data.frame(df)
    df$contrast <- as.character(df$contrast)
    if (!is.null(contrast_sets)) {
        df <- df[df$contrast %in% names(contrast_sets), , drop = FALSE]
        df$.set <- unname(contrast_sets[df$contrast])
        set_levels <- unique(unname(contrast_sets))
    } else {
        set_levels <- character(0)
    }
    grp <- if (directional) c(id_cols, direction) else id_cols
    lab <- if (directional) df$contrast else
        paste0(df$contrast, ":", df[[direction]])
    df$.lab <- lab
    key <- interaction(df[, grp, drop = FALSE], drop = TRUE, sep = "\r")
    res <- lapply(split(df, key), function(d) {
        out <- d[1, grp, drop = FALSE]
        for (s in set_levels) {
            out[[paste0("n_", make.names(s))]] <-
                length(unique(d$contrast[d$.set == s]))
        }
        out$n_contrasts <- length(unique(d$contrast))
        out$contrasts <- paste(unique(d$.lab), collapse = ", ")
        out
    })
    res <- do.call(rbind, res)
    rownames(res) <- NULL
    ncols <- grep("^n_", colnames(res), value = TRUE)
    nset <- setdiff(ncols, "n_contrasts")
    ord <- if (length(nset) > 0) {
        order(-do.call(pmax, res[nset]), -res$n_contrasts)
    } else {
        order(-res$n_contrasts)
    }
    .as_df(res[ord, , drop = FALSE])
}

#' Terms consistently enriched across contrasts of the same set
#'
#' Finds terms significant with the same sign of NES in at least `min_n`
#' contrasts of the same set (e.g., in >= 3 tetraploid lines relative to
#' the same diploid line).
#'
#' @param gsea A data frame of GSEA results (see [run_gsea()]).
#' @param contrast_sets Named character vector mapping contrasts to sets
#'   (see [shared_across_contrasts()]).
#' @param min_n Minimum number of contrasts in a set.
#' @param alpha Cut-off for adjusted P-values.
#' @param id_cols Columns identifying terms (and data sets).
#'
#' @return A data frame with one row per term and direction (only terms
#'   passing `min_n` in at least one set), sorted by decreasing number of
#'   contrasts and absolute mean NES, with columns:
#'   - The `id_cols` present in `gsea` (character).
#'   - `direction` (character): 'Up' (NES > 0) or 'Down' (NES < 0).
#'   - `n_<set>` (integer; one column per set): number of contrasts of the
#'     set in which the term is significant.
#'   - `n_contrasts` (integer): total number of contrasts in which the
#'     term is significant.
#'   - `contrasts` (character): contrasts in which the term is
#'     significant, separated by ', '.
#'   - `sets` (character): sets in which the term passes `min_n`,
#'     separated by ', '.
#'   - `mean_NES` (numeric): mean NES across significant contrasts.
#'
#' @importFrom stats aggregate
#' @export
#' @examples
#' gsea <- data.frame(
#'     dataset = "x", term = "t1", name = "Term 1",
#'     contrast = c("T1 vs D1", "T2 vs D1"), NES = c(2, 1.8),
#'     padj = c(0.01, 0.02)
#' )
#' shared_terms(gsea, c("T1 vs D1" = "D1", "T2 vs D1" = "D1"), min_n = 2)
shared_terms <- function(gsea, contrast_sets, min_n = 3, alpha = 0.05,
                         id_cols = c("dataset", "term", "name")) {
    id_cols <- intersect(id_cols, colnames(gsea))
    sig <- gsea[gsea$padj < alpha & !is.na(gsea$padj), , drop = FALSE]
    sig$direction <- ifelse(sig$NES > 0, "Up", "Down")
    res <- shared_across_contrasts(sig, id_cols, contrast_sets)
    nset <- setdiff(grep("^n_", colnames(res), value = TRUE), "n_contrasts")
    pass <- as.matrix(res[nset]) >= min_n
    res$sets <- apply(pass, 1, function(p) {
        paste(unique(unname(contrast_sets))[p], collapse = ", ")
    })
    nes <- aggregate(
        sig["NES"], by = sig[c(id_cols, "direction")], FUN = mean
    )
    names(nes)[names(nes) == "NES"] <- "mean_NES"
    res <- merge(res[rowSums(pass) > 0, , drop = FALSE], nes,
                 by = c(id_cols, "direction"))
    .as_df(res[order(-res$n_contrasts, -abs(res$mean_NES)), ])
}
