
#' Reference-based median normalization factors
#'
#' For each sample, the factor is the median difference between its
#' log-scale values and a reference profile (the feature-wise median
#' across samples), computed over features observed in that sample. On the
#' log scale, this is equivalent to probabilistic quotient normalization
#' (PQN) with the median profile as reference. In contrast to median
#' centering, it is not biased when samples differ in depth (in low-depth
#' samples, only abundant features are detected, so median centering would
#' shift these samples downwards).
#'
#' @param m A numeric matrix of log-scale abundances (features x samples).
#'
#' @return A named numeric vector of normalization factors (one per
#'   sample), to be subtracted from `m`.
#'
#' @importFrom matrixStats colMedians rowMedians
#' @importFrom stats setNames
#' @noRd
.ref_median_factors <- function(m) {
    ref <- rowMedians(m, na.rm = TRUE)
    f <- colMedians(m - ref, na.rm = TRUE)
    setNames(f, colnames(m))
}

#' Reference-based median normalization (log-scale PQN)
#'
#' Subtracts normalization factors computed with .ref_median_factors()
#' from log-scale abundances.
#'
#' @param object A numeric matrix, `SummarizedExperiment`, or `QFeatures`
#'   object, with log-scale abundances.
#' @param assay Assay name or index (for `SummarizedExperiment` objects).
#' @param i,name For `QFeatures` objects: the set to normalize, and the
#'   name of the new (normalized) set, which is linked to `i`.
#'
#' @return An object of the same class as `object`, with normalized
#'   values. For `SummarizedExperiment` objects, normalization factors are
#'   stored in colData column `norm_factor`.
#'
#' @importFrom SummarizedExperiment assay "assay<-"
#' @noRd
.normalize_ref_median <- function(object, assay = 1, i = NULL, name = NULL) {
    if (is.matrix(object)) {
        return(sweep(object, 2, .ref_median_factors(object), "-"))
    }
    if (is(object, "QFeatures")) {
        if (is.null(i) || is.null(name)) {
            stop("'i' and 'name' are required for QFeatures objects.")
        }
        se <- object[[i]]
        assay(se, 1) <- .normalize_ref_median(
            .get_assay(se, 1)
        )
        return(.add_linked_assay(object, se, from = i, name = name))
    }
    m <- .get_assay(object, assay)
    f <- .ref_median_factors(m)
    assay(object, assay) <- sweep(m, 2, f, "-")
    object$norm_factor <- f
    object
}

#' Normalize MS data in a QFeatures object
#'
#' Normalizes log-scale abundances with reference-based median
#' normalization (`method = "ref_median"`), or with [QFeatures::normalize()]
#' (all other methods, e.g., `"center.median"`; see
#' [MsCoreUtils::normalizeMethods()]).
#'
#' In reference-based median normalization, the normalization factor of
#' each sample is the median difference between its log-scale values and
#' a reference profile (the feature-wise median across samples), computed
#' over features observed in that sample. Factors are subtracted from
#' log-scale values. On the log scale, this is equivalent to probabilistic
#' quotient normalization (PQN) with the median profile as reference. In
#' contrast to median centering, it is not biased when samples differ in
#' depth (in low-depth samples, only abundant features are detected, so
#' median centering would shift these samples downwards).
#'
#' @param qf A `QFeatures` object.
#' @param i Name(s) of the set(s) to normalize (log-scale data).
#' @param name Name(s) of the new set(s).
#' @param method Normalization method.
#'
#' @return A `QFeatures` object with additional (linked) sets.
#'
#' @importFrom QFeatures normalize
#' @export
#' @examples
#' data(ms_ath)
#' qf <- QFeatures::zeroIsNA(ms_ath, i = "protein")
#' qf <- QFeatures::logTransform(qf, base = 2, i = "protein",
#'     name = "protein_log")
#' qf <- normalize_ms(qf, i = "protein_log", name = "protein_norm")
#' qf
normalize_ms <- function(qf, i, name, method = "ref_median") {
    stopifnot(length(i) == length(name))
    if (method == "ref_median") {
        for (k in seq_along(i)) {
            qf <- .normalize_ref_median(qf, i = i[k], name = name[k])
        }
        return(qf)
    }
    normalize(qf, i = i, name = name, method = method)
}


# Normalization: RNA-seq data ----

#' Add size factors to a SummarizedExperiment object
#'
#' Size factors are stored in the colData column `sizeFactor`, which is
#' used by DESeq2 (see [fit_deseq2()]).
#'
#' Methods:
#' \describe{
#'   \item{ratio}{DESeq2's median-of-ratios method, using non-spike-in
#'     features (normalization by library size).}
#'   \item{spikein}{Median-of-ratios using spike-in features only
#'     (normalization by cell number/volume). Since polyploid cells usually
#'     have more transcripts per cell, this method keeps differences in
#'     transcriptome size, which library-size normalization removes.}
#'   \item{deconvolution}{Pooling and deconvolution
#'     ([scuttle::pooledSizeFactors()]), with optional `clusters`.}
#' }
#'
#' @param se A `SummarizedExperiment` object with a count assay.
#' @param method Size factor estimation method (see Details).
#' @param spikein_pattern Regular expression matching spike-in feature IDs.
#' @param remove_spikeins Logical indicating whether to remove spike-in
#'   features from the returned object.
#' @param clusters For `method = "deconvolution"`: optional vector of
#'   sample clusters (e.g., groups).
#' @param assay Name or index of the count assay.
#'
#' @return A `SummarizedExperiment` object with size factors in the colData
#'   column `sizeFactor`.
#'
#' @importFrom DESeq2 estimateSizeFactorsForMatrix
#' @importFrom stats setNames
#' @export
#' @examples
#' data(rnaseq_ath)
#' se <- rnaseq_ath[, rnaseq_ath$spike_in]
#' se <- add_size_factors(se, method = "spikein")
#' head(se$sizeFactor)
add_size_factors <- function(se, method = c("ratio", "spikein",
                                            "deconvolution"),
                             spikein_pattern = "^ERCC",
                             remove_spikeins = TRUE, clusters = NULL,
                             assay = "counts") {
    method <- match.arg(method)
    m <- .get_assay(se, assay)
    is_si <- grepl(spikein_pattern, rownames(m))
    if (method == "spikein" && !any(is_si)) {
        stop("No spike-in features match '", spikein_pattern, "'.",
             call. = FALSE)
    }
    sf <- switch(
        method,
        ratio = estimateSizeFactorsForMatrix(m[!is_si, ,
                                                       drop = FALSE]),
        spikein = estimateSizeFactorsForMatrix(m[is_si, ,
                                                         drop = FALSE]),
        deconvolution = {
            .require("scuttle", "use deconvolution size factors")
            scuttle::pooledSizeFactors(m[!is_si, , drop = FALSE],
                                       clusters = clusters)
        }
    )
    se$sizeFactor <- setNames(as.numeric(sf), colnames(se))
    if (remove_spikeins) se <- se[!is_si, ]
    se
}

#' Create library size- and spike-in-normalized RNA-seq data sets
#'
#' In PI3 RNA-seq analyses, data are analyzed in two separate
#' `SummarizedExperiment` objects: one normalized by library size, and one
#' normalized by cell number (using spike-in controls). They are kept as
#' separate objects (and not as assays of the same object) because
#' spike-ins do not always work for all samples, so the spike-in data set
#' usually has fewer samples.
#'
#' @param se A `SummarizedExperiment` object with raw counts, including
#'   spike-in features.
#' @param spikein_col Name of a logical colData column indicating samples
#'   with reliable spike-ins. If `NULL`, all samples are used.
#' @param spikein_pattern Regular expression matching spike-in feature IDs.
#' @param libsize_method Method for library size normalization (`"ratio"`
#'   or `"deconvolution"`; see [add_size_factors()]).
#' @param ... Additional arguments passed to [add_size_factors()].
#'
#' @return A `SimpleList` with elements `libsize` and `spikein`
#'   (`SummarizedExperiment` objects with size factors and without
#'   spike-in features).
#'
#' @importFrom S4Vectors SimpleList
#' @export
#' @examples
#' data(rnaseq_ath)
#' se_list <- split_rnaseq_normalizations(rnaseq_ath)
#' se_list
split_rnaseq_normalizations <- function(se, spikein_col = "spike_in",
                                        spikein_pattern = "^ERCC",
                                        libsize_method = "ratio", ...) {
    keep <- rep(TRUE, ncol(se))
    if (!is.null(spikein_col)) {
        .check_coldata_cols(se, spikein_col)
        keep <- as.logical(se[[spikein_col]])
        keep[is.na(keep)] <- FALSE
    }
    SimpleList(
        libsize = add_size_factors(
            se, method = libsize_method,
            spikein_pattern = spikein_pattern, ...
        ),
        spikein = add_size_factors(
            se[, keep], method = "spikein",
            spikein_pattern = spikein_pattern, ...
        )
    )
}
