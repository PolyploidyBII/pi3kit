
# Metabolomics helpers ----

#' Group features with the same compound annotation into analytes
#'
#' For each compound annotation, features are grouped with MsFeatures if
#' they have similar retention times (chained grouping, i.e., features
#' within `diff_rt` of any group member) and, within these groups,
#' correlated abundances across samples (Pearson's r >= `min_cor`). Each
#' feature group is a putative analyte (e.g., adducts and in-source
#' fragments of the same chromatographic peak).
#'
#' @param se A `SummarizedExperiment` object with rowData columns `rt`,
#'   `compound_key` (compound identifier, e.g., InChIKey), and
#'   `annot_level` (`"none"` for unannotated features).
#' @param assay Assay name or index (log-scale abundances).
#' @param diff_rt Maximum retention time difference (same unit as `rt`).
#' @param min_cor Minimum correlation of abundances.
#'
#' @return A data frame with one row per annotated feature, with columns:
#'   - `feature` (character): feature ID.
#'   - `feature_group` (character): feature group ID, as
#'     '<compound_key>_<RT group>.<abundance group>'.
#'
#' @importFrom MsCoreUtils group
#' @importFrom SummarizedExperiment rowData
#' @export
#' @examples
#' if (requireNamespace("MsFeatures", quietly = TRUE)) {
#'     data(ms_ath)
#'     se <- ms_ath[["metab_pos"]]
#'     SummarizedExperiment::assay(se) <- log2(SummarizedExperiment::assay(se))
#'     fg <- group_by_compound(se[seq_len(300), ])
#'     head(fg)
#' }
group_by_compound <- function(se, assay = 1, diff_rt = 0.1, min_cor = 0.7) {
    .require("MsFeatures", "group features")
    rd <- rowData(se)
    m <- .get_assay(se, assay)
    ann <- which(rd$annot_level != "none" & !is.na(rd$compound_key))
    by_cpd <- split(ann, rd$compound_key[ann])
    res <- lapply(names(by_cpd), function(k) {
        idx <- by_cpd[[k]]
        idx <- idx[order(rd$rt[idx])]
        g_rt <- MsFeatures::groupFeatures(
            rd$rt[idx], MsFeatures::SimilarRtimeParam(
                diffRt = diff_rt, groupFun = group
            )
        )
        g <- character(length(idx))
        for (j in unique(g_rt)) {
            sel <- which(g_rt == j)
            g_ab <- if (length(sel) == 1) 1L else {
                MsFeatures::groupFeatures(
                    m[idx[sel], , drop = FALSE],
                    MsFeatures::AbundanceSimilarityParam(threshold = min_cor)
                )
            }
            g[sel] <- paste0(j, ".", g_ab)
        }
        data.frame(feature = rownames(se)[idx],
                   feature_group = paste0(k, "_", g))
    })
    .as_df(do.call(rbind, res))
}

#' Collapse annotated features to compound entities
#'
#' An entity is a compound annotation within a feature group (see
#' [group_by_compound()]). If a compound is supported by MS2 in at least
#' one feature group, feature groups with only MS1-level annotations for
#' the same compound are discarded. Within each entity, the feature
#' annotated at the MS2 level is kept (if any), followed by the most
#' abundant one. Compounds annotated in more than one feature group (i.e.,
#' more than one chromatographic peak) are flagged as ambiguous. None of
#' these choices depend on DA results.
#'
#' @param da_stats Feature-level DA statistics with columns `feature`,
#'   `contrast`, `compound_key`, `annot_level` (`"MS2"`, `"MS1"`, or
#'   `"none"`), `AveExpr`, and `rt` (optionally, `dataset`).
#' @param feature_groups Output of [group_by_compound()].
#'
#' @return A data frame with one row per entity and contrast (the
#'   representative feature of each entity), with all columns of
#'   `da_stats` plus:
#'   - `feature_group` (character): feature group (from `feature_groups`).
#'   - `n_features` (integer): number of features in the entity.
#'   - `n_peaks` (integer): number of entities (chromatographic peaks) for
#'     the same compound.
#'   - `ambiguous` (logical): whether the compound has more than one
#'     entity.
#'   - `entity_key` (character): entity ID (`compound_key`, followed by
#'     '#<peak number>', ordered by retention time, for ambiguous
#'     compounds).
#'
#' @importFrom stats ave
#' @export
#' @examples
#' da <- data.frame(
#'     feature = c("f1", "f2", "f3"), contrast = "A",
#'     compound_key = c("K1", "K1", "K1"), annot_level = c("MS2", "MS1", "MS1"),
#'     AveExpr = c(10, 12, 9), rt = c(1, 1.02, 5), logFC = c(1, 1.1, -1)
#' )
#' fg <- data.frame(feature = c("f1", "f2", "f3"),
#'     feature_group = c("K1_1.1", "K1_1.1", "K1_2.1"))
#' collapse_to_entities(da, fg)
collapse_to_entities <- function(da_stats, feature_groups) {
    grp <- intersect(c("dataset", "contrast"), colnames(da_stats))
    d <- as.data.frame(da_stats)
    d <- d[!is.na(d$annot_level) & d$annot_level != "none" &
               !is.na(d$compound_key), , drop = FALSE]
    fg <- as.data.frame(feature_groups)
    d$feature_group <- fg$feature_group[match(d$feature, fg$feature)]
    key <- function(cols) do.call(paste, c(unname(as.list(d[cols])),
                                           sep = "\r"))
    any_by <- function(x, k) as.logical(ave(x, k, FUN = any))
    # drop MS1-only feature groups of compounds with MS2 support
    is_ms2 <- d$annot_level == "MS2"
    cpd_key <- key(c(grp, "compound_key"))
    grp_key <- key(c(grp, "compound_key", "feature_group"))
    keep <- !any_by(is_ms2, cpd_key) | any_by(is_ms2, grp_key)
    d <- d[keep, , drop = FALSE]
    grp_key <- grp_key[keep]
    d$n_features <- as.integer(ave(seq_along(grp_key), grp_key,
                                   FUN = length))
    # representative feature: MS2-annotated, then most abundant
    o <- order(d$annot_level != "MS2", -d$AveExpr)
    d <- d[o, , drop = FALSE]
    d <- d[!duplicated(grp_key[o]), , drop = FALSE]
    # entities ordered by retention time within compounds
    o <- do.call(order, c(unname(as.list(d[c(grp, "compound_key")])),
                          list(d$rt, d$feature_group), method = "radix"))
    d <- d[o, , drop = FALSE]
    cpd_key <- key(c(grp, "compound_key"))
    d$n_peaks <- as.integer(ave(seq_along(cpd_key), cpd_key, FUN = length))
    d$ambiguous <- d$n_peaks > 1
    peak <- ave(seq_along(cpd_key), cpd_key, FUN = seq_along)
    d$entity_key <- ifelse(d$ambiguous, paste0(d$compound_key, "#", peak),
                           d$compound_key)
    .as_df(d)
}

#' Merge entity-level statistics from positive and negative ionization modes
#'
#' For compounds detected in both modes, entities are taken from a single
#' mode: the mode with MS2-level support (if any), then the mode with fewer
#' peaks (less ambiguous), then the mode with the most abundant feature.
#' This choice does not depend on DA results, and it is the same for all
#' contrasts.
#'
#' @param compound_stats Entity-level statistics (see
#'   [collapse_to_entities()]) with columns `dataset`, `compound_key`,
#'   `entity_key`, `annot_level`, and `AveExpr`.
#' @param datasets Data sets (e.g., positive and negative modes) to merge.
#' @param merged_name Name of the merged data set.
#'
#' @return A data frame with the rows of `compound_stats` for the
#'   selected mode of each compound (one row per entity and contrast),
#'   with the same columns as `compound_stats`, except that:
#'   - `dataset` (character) is `merged_name`.
#'   - `mode` (character; added) is the original data set (e.g., 'pos' or
#'     'neg').
#'
#' @export
#' @examples
#' cs <- data.frame(dataset = c("pos", "neg", "neg"),
#'     compound_key = c("K1", "K1", "K2"), entity_key = c("K1", "K1", "K2"),
#'     annot_level = c("MS1", "MS2", "MS1"), AveExpr = c(10, 8, 9),
#'     contrast = "A")
#' merge_modes(cs, datasets = c("pos", "neg"))
merge_modes <- function(compound_stats, datasets,
                        merged_name = "merged") {
    cs <- as.data.frame(compound_stats)
    cs <- cs[cs$dataset %in% datasets, , drop = FALSE]
    # one mode per compound: MS2 support, fewer peaks, most abundant
    gi <- .group_index(cs, c("compound_key", "dataset"))
    best <- gi$keys
    best$ms2 <- vapply(gi$index, function(i) {
        any(cs$annot_level[i] == "MS2")
    }, logical(1))
    best$n_peaks <- vapply(gi$index, function(i) {
        length(unique(cs$entity_key[i]))
    }, integer(1))
    best$max_expr <- vapply(gi$index, function(i) max(cs$AveExpr[i]),
                            numeric(1))
    best <- best[order(best$compound_key, !best$ms2, best$n_peaks,
                       -best$max_expr, method = "radix"), ]
    best <- best[!duplicated(best$compound_key), ]
    keep <- paste(cs$compound_key, cs$dataset, sep = "\r") %in%
        paste(best$compound_key, best$dataset, sep = "\r")
    cs <- cs[keep, , drop = FALSE]
    cs$mode <- as.character(cs$dataset)
    cs$dataset <- merged_name
    .as_df(cs)
}

#' Expand compound-level sets to entities
#'
#' @param t2g Data frame with columns `term` and `compound_key`.
#' @param entities Data frame with columns `compound_key` and `entity_key`.
#'
#' @return A data frame with one row per term and entity, with columns:
#'   - `term` (same type as in `t2g`): term ID.
#'   - `entity_key` (same type as in `entities`): entity ID.
#'
#' @export
#' @examples
#' t2g <- data.frame(term = "P1", compound_key = c("K1", "K2"))
#' ent <- data.frame(compound_key = c("K1", "K1"),
#'     entity_key = c("K1#1", "K1#2"))
#' expand_to_entities(t2g, ent)
expand_to_entities <- function(t2g, entities) {
    ent <- unique(as.data.frame(entities)[, c("compound_key", "entity_key")])
    res <- .inner_join(as.data.frame(t2g)[, c("term", "compound_key")], ent,
                       by = "compound_key")
    .as_df(unique(res[, c("term", "entity_key")]))
}

#' Match features between two data sets by m/z and retention time
#'
#' For each feature in `x`, the closest feature in `y` (in retention time)
#' within `ppm` and `drt` is selected, and only mutual best matches are
#' kept. Useful to compare data sets processed with different software
#' from the same raw files.
#'
#' @param x,y Data frames with columns `feature`, `mz`, and `rt`.
#' @param ppm Maximum m/z difference (parts per million).
#' @param drt Maximum retention time difference.
#'
#' @return A data frame with one row per pair of matched features, with
#'   columns:
#'   - `feature_x` (character): feature ID in `x`.
#'   - `feature_y` (character): feature ID in `y`.
#'
#' @export
#' @examples
#' x <- data.frame(feature = c("a", "b"), mz = c(100, 200), rt = c(1, 2))
#' y <- data.frame(feature = c("A", "B"), mz = c(100.0005, 300),
#'     rt = c(1.05, 2))
#' match_features(x, y)
match_features <- function(x, y, ppm = 10, drt = 0.1) {
    best <- function(a, b) {
        b <- b[order(b$mz), ]
        lo <- findInterval(a$mz * (1 - ppm * 1e-6), b$mz) + 1
        hi <- findInterval(a$mz * (1 + ppm * 1e-6), b$mz)
        vapply(seq_len(nrow(a)), function(i) {
            if (lo[i] > hi[i]) return(NA_character_)
            j <- lo[i]:hi[i]
            d <- abs(b$rt[j] - a$rt[i])
            if (min(d) > drt) return(NA_character_)
            as.character(b$feature[j[which.min(d)]])
        }, character(1))
    }
    xy <- data.frame(feature_x = as.character(x$feature),
                     feature_y = best(x, y))
    yx <- data.frame(feature_y = as.character(y$feature),
                     feature_x = best(y, x))
    .as_df(merge(
        xy[!is.na(xy$feature_y), ], yx[!is.na(yx$feature_x), ],
        by = c("feature_x", "feature_y")
    ))
}

#' Map compounds to BioCyc compound IDs
#'
#' Compounds are matched by PubChem CID, InChIKey skeleton (first block,
#' since BioCyc stores compounds in their physiological charge state), or
#' KEGG compound ID.
#'
#' @param compounds Data frame with columns `compound_key`, `cid`,
#'   `inchikey`, and `kegg` (multiple KEGG IDs separated by ';').
#' @param xrefs Compound cross-references, with columns `id`, `pubchem`,
#'   `inchikey_block1`, and `kegg` (e.g., element `compounds` of
#'   `pi3db::get_cyc()` output).
#'
#' @return A data frame with one row per matched compound and BioCyc
#'   compound, with columns:
#'   - `compound_key` (character): compound ID (from `compounds`).
#'   - `biocyc_id` (character): BioCyc compound ID (column `id` of
#'     `xrefs`).
#'
#' @importFrom stats setNames
#' @export
#' @examples
#' cpd <- data.frame(compound_key = c("K1", "K2"), cid = c(5950, NA),
#'     inchikey = c(NA, "ONIBWKKTOPOVIA-UHFFFAOYSA-N"), kegg = c(NA, "C00148"))
#' xrefs <- data.frame(id = c("L-ALPHA-ALANINE", "PRO"),
#'     pubchem = c("5950", NA), inchikey_block1 = c(NA, "ONIBWKKTOPOVIA"),
#'     kegg = c("C00041", "C00148"))
#' map_to_biocyc(cpd, xrefs)
map_to_biocyc <- function(compounds, xrefs) {
    cpd <- unique(as.data.frame(compounds)[, c("compound_key", "cid",
                                                "inchikey", "kegg")])
    xrefs <- as.data.frame(xrefs)
    match_by <- function(keys, col) {
        x <- data.frame(compound_key = cpd$compound_key, key = keys)
        x <- x[!is.na(x$key), , drop = FALSE]
        y <- xrefs[!is.na(xrefs[[col]]), c("id", col)]
        names(y) <- c("id", "key")
        .inner_join(x, y, by = "key")[, c("compound_key", "id")]
    }
    # KEGG: one row per KEGG ID (multiple IDs separated by ';')
    kegg <- strsplit(cpd$kegg, ";", fixed = TRUE)
    kegg[is.na(cpd$kegg)] <- list(NA_character_)
    by_kegg <- .inner_join(
        data.frame(compound_key = rep(cpd$compound_key, lengths(kegg)),
                   key = unlist(kegg))[!is.na(unlist(kegg)), ],
        setNames(xrefs[!is.na(xrefs$kegg), c("id", "kegg")], c("id", "key")),
        by = "key"
    )[, c("compound_key", "id")]
    res <- rbind(
        match_by(as.character(cpd$cid), "pubchem"),
        match_by(substr(cpd$inchikey, 1, 14), "inchikey_block1"),
        by_kegg
    )
    res <- unique(res)
    .as_df(data.frame(compound_key = res$compound_key, biocyc_id = res$id))
}
