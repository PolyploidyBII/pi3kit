
# limma sample weights ----

#' Estimate limma sample weights
#'
#' Sample weights are estimated with [limma::arrayWeights()] (REML), with
#' one of the following strategies: `"none"` (all weights = 1),
#' `"sample"` (one variance parameter per sample), or the name of a colData
#' column (one variance parameter per level of that variable, e.g.,
#' `"group"` or `"ploidy"`).
#'
#' Group-level weights are useful when groups (e.g., ploidy levels or
#' lines) differ in within-group variability, which is common in MS data
#' of polyploids.
#'
#' @param se A `SummarizedExperiment` object with log-scale abundances.
#' @param design A design matrix (see .make_design()).
#' @param strategy Weighting strategy (see Description).
#' @param assay Assay name or index.
#'
#' @return A named numeric vector of sample weights.
#'
#' @importFrom limma arrayWeights
#' @importFrom stats setNames
#' @noRd
.estimate_weights <- function(se, design, strategy = "group", assay = 1) {
    m <- .get_assay(se, assay)
    w <- if (identical(strategy, "none")) {
        rep(1, ncol(m))
    } else if (identical(strategy, "sample")) {
        arrayWeights(m, design)
    } else {
        arrayWeights(m, design, var.group = .get_factor(se, strategy))
    }
    setNames(as.numeric(w), colnames(m))
}

#' Pooled within-group variances
#' @noRd
.pooled_var <- function(m, group, keep) {
    ss <- 0
    df <- 0
    for (g in unique(group[keep])) {
        x <- m[, group == g, drop = FALSE]
        ss <- ss + rowSums((x - rowMeans(x, na.rm = TRUE))^2, na.rm = TRUE)
        df <- df + pmax(rowSums(!is.na(x)) - 1, 0)
    }
    ifelse(df > 0, ss / df, NA_real_)
}

#' Check heterogeneity of variances across ploidy levels and groups
#'
#' Estimates REML sample weights with one variance parameter per ploidy
#' level and per group, and computes feature-wise log2 ratios of pooled
#' within-group variances between two ploidy levels. Weights far from 1
#' and variance ratios far from 0 suggest that group-level weights should
#' be used (see [compare_weights()] for a formal comparison).
#'
#' @param se A `SummarizedExperiment` object with log-scale abundances.
#' @param assay Assay name or index.
#' @param group_col,ploidy_col Names of the colData columns with groups
#'   and ploidy levels.
#' @param test,ref Ploidy levels for variance ratios (`test` / `ref`).
#'   Default: last and first levels.
#'
#' @return A list with elements `weights_ploidy` and `weights_group`
#'   (mean sample weights per ploidy level and group), and `log2_var_ratio`
#'   (feature-wise log2 variance ratios).
#'
#' @importFrom limma arrayWeights
#' @importFrom stats setNames
#' @importFrom utils tail
#' @export
#' @examples
#' se <- sim_se()
#' chk <- check_weights(se)
#' chk$weights_group
#' median(chk$log2_var_ratio, na.rm = TRUE)
check_weights <- function(se, assay = 1, group_col = "group",
                          ploidy_col = "ploidy", test = NULL, ref = NULL) {
    m <- .get_assay(se, assay)
    group <- .get_factor(se, group_col)
    ploidy <- .get_factor(se, ploidy_col)
    if (is.null(test)) test <- tail(levels(ploidy), 1)
    if (is.null(ref)) ref <- levels(ploidy)[1]
    design <- .make_design(se, group_col)

    w_ploidy <- arrayWeights(m, design, var.group = ploidy)
    w_group <- arrayWeights(m, design, var.group = group)
    vr <- .pooled_var(m, group, ploidy == test) /
        .pooled_var(m, group, ploidy == ref)

    list(
        weights_ploidy = tapply(w_ploidy, ploidy, mean),
        weights_group = tapply(w_group, group, mean),
        log2_var_ratio = setNames(log2(vr), rownames(m))
    )
}

#' Feature-wise REML log-likelihood of weighted linear models
#'
#' For each feature (using observed values only), the model is
#' y ~ N(Xb, s2 / w), with s2 profiled out. Since weights are shared
#' across features, log-likelihoods can be summed across features and
#' compared between weighting strategies with AIC/BIC.
#'
#' @param m A numeric matrix (features x samples).
#' @param design A design matrix.
#' @param w A numeric vector of sample weights.
#'
#' @return A numeric vector of log-likelihoods (one per feature; `NA` for
#'   features without residual degrees of freedom).
#'
#' @importFrom stats lm.wfit
#' @noRd
.reml_loglik <- function(m, design, w) {
    vapply(seq_len(nrow(m)), function(i) {
        o <- !is.na(m[i, ])
        X <- design[o, , drop = FALSE]
        X <- X[, colSums(abs(X)) > 0, drop = FALSE]
        y <- m[i, o]
        wi <- w[o]
        n <- length(y)
        if (n == 0) return(NA_real_)
        f <- lm.wfit(X, y, wi)
        p <- f$rank
        if (n - p < 1) return(NA_real_)
        X <- X[, f$qr$pivot[seq_len(p)], drop = FALSE]
        s2 <- sum(wi * f$residuals^2) / (n - p)
        logdet <- as.numeric(determinant(crossprod(X * sqrt(wi)))$modulus)
        -0.5 * ((n - p) * (log(2 * pi * s2) + 1) - sum(log(wi)) + logdet)
    }, numeric(1))
}

#' Splits of replicates into two halves
#'
#' @param n Number of replicates.
#'
#' @return A list of integer vectors with indices of the first half (for
#'   n = 3: 1 vs 2 replicates; for n = 4: 2 vs 2 replicates, without
#'   mirrored splits).
#'
#' @importFrom utils combn
#' @noRd
.replicate_splits <- function(n) {
    if (n < 2) return(list())
    sp <- combn(n, floor(n / 2), simplify = FALSE)
    if (n %% 2 == 0) sp <- sp[vapply(sp, function(x) 1 %in% x, logical(1))]
    sp
}

#' Default null-contrast P-values with weighted limma models
#' @importFrom limma contrasts.fit lmFit
#' @noRd
.null_pvals_limma <- function(se2, assay, w, block_cols, trend, robust) {
    m <- .get_assay(se2, assay)
    d <- .make_design(se2, ".null_group", block_cols)
    fit <- withCallingHandlers(
        lmFit(m, d, weights = w),
        warning = function(w) {
            if (grepl("Partial NA coefficients", conditionMessage(w))) {
                invokeRestart("muffleWarning")
            }
        }
    )
    cm <- .make_contrast_matrix(c(AvsB = "A - B"), d)
    fit <- .ebayes(contrasts.fit(fit, cm), trend = trend,
                   robust = robust)
    fit$p.value[, 1]
}

#' Calibration of P-values under the null hypothesis
#'
#' Each group is split into all possible pairs of halves of its
#' replicates (e.g., for 3 replicates: 1 vs 2-3, 2 vs 1-3, and 3 vs 1-2);
#' the two halves are coded as separate groups ('A'
#' and 'B'), and A vs B is tested (null contrasts, since replicates come
#' from the same group). With a well-specified model, the proportion of
#' P < `alpha` (false positive rate, FPR) should be close to `alpha` in
#' every group.
#'
#' @param se A `SummarizedExperiment` object with log-scale abundances.
#' @param assay Assay name or index.
#' @param weights Numeric vector of sample weights used by the default
#'   limma models (ignored if `fun` is given). Default: no weights.
#' @param group_col Name of the colData column with groups.
#' @param block_cols Optional blocking variables (fixed effects).
#' @param alpha Nominal significance level.
#' @param trend,robust Passed to [limma::eBayes()].
#' @param fun Optional function taking a `SummarizedExperiment` object with
#'   a factor `.null_group` in its colData and returning P-values for A vs
#'   B (to calibrate other models, e.g., msqrob2).
#'
#' @return A data frame with one row per group and replicate split, with
#'   columns:
#'   - `group` (character): group.
#'   - `split` (integer): split index.
#'   - `n_tested` (integer): number of features with P-values.
#'   - `fpr` (numeric): proportion of P-values < `alpha` (false positive
#'     rate).
#'
#' @export
#' @examples
#' se <- sim_se()
#' cal <- null_calibration(se)
#' tapply(cal$fpr, cal$group, mean)
null_calibration <- function(se, assay = 1, weights = NULL,
                             group_col = "group", block_cols = NULL,
                             alpha = 0.05, trend = TRUE, robust = TRUE,
                             fun = NULL) {
    group <- .get_factor(se, group_col)
    g <- as.character(group)
    if (is.null(weights)) weights <- rep(1, ncol(se))
    if (is.null(fun)) {
        fun <- function(se2) {
            .null_pvals_limma(se2, assay, weights, block_cols, trend, robust)
        }
    }
    res <- lapply(levels(group), function(G) {
        idx <- which(g == G)
        splits <- .replicate_splits(length(idx))
        lapply(seq_along(splits), function(k) {
            g2 <- g
            g2[idx[splits[[k]]]] <- "A"
            g2[idx[-splits[[k]]]] <- "B"
            se2 <- se
            se2$.null_group <- factor(g2)
            p <- fun(se2)
            data.frame(
                group = G, split = k, n_tested = sum(!is.na(p)),
                fpr = mean(p < alpha, na.rm = TRUE)
            )
        })
    })
    .as_df(do.call(rbind, unlist(res, recursive = FALSE)))
}

#' Compare limma weighting strategies
#'
#' Strategies are compared with model fit and calibration of P-values
#' under the null hypothesis (see [null_calibration()]). Model fit is the
#' REML log-likelihood of feature-wise weighted linear models
#' (y ~ N(Xb, s2 / w), using observed values only, with s2 profiled out),
#' summed across features. Since weights are shared across features, AIC
#' and BIC penalize each strategy for its number of variance parameters
#' (BIC uses the number of features as sample size).
#'
#' @param se A `SummarizedExperiment` object with log-scale abundances.
#' @param strategies Weighting strategies (see the `weights` argument of
#'   [fit_limma()]).
#' @param assay Assay name or index.
#' @param group_col Name of the colData column with groups.
#' @param block_cols Optional blocking variables (fixed effects).
#' @param alpha Nominal significance level for calibration.
#'
#' @return A list with elements:
#'   - `summary`: a data frame with one row per strategy, with columns:
#'     - `strategy` (factor): weighting strategy, with levels in the order
#'       of `strategies`.
#'     - `loglik` (numeric): REML log-likelihood summed across features.
#'     - `n_par` (numeric): number of variance parameters of the weights.
#'     - `AIC`, `BIC` (numeric): Akaike and Bayesian information criteria.
#'     - `dBIC` (numeric): BIC difference to the best (lowest BIC)
#'       strategy.
#'     - `fpr_min`, `fpr_max` (numeric): minimum and maximum false
#'       positive rates across groups, under the null (see
#'       [null_calibration()]).
#'     - `calibration_error` (numeric): mean |FPR - `alpha`| across
#'       groups.
#'   - `calibration`: a data frame with the output of [null_calibration()] for
#'     each strategy, plus column `strategy` (character).
#'   - `weights`: a named list of numeric vectors (sample weights per
#'     strategy).
#'
#' @export
#' @examples
#' se <- sim_se()
#' cw <- compare_weights(se, strategies = c("none", "ploidy", "group"))
#' cw$summary
compare_weights <- function(se, strategies = c("none", "ploidy", "group",
                                               "sample"),
                            assay = 1, group_col = "group",
                            block_cols = NULL, alpha = 0.05) {
    m <- .get_assay(se, assay)
    design <- .make_design(se, group_col, block_cols)
    n_par <- vapply(strategies, function(s) {
        if (s == "none") return(0)
        if (s == "sample") return(ncol(m) - 1)
        nlevels(.get_factor(se, s)) - 1
    }, numeric(1))

    res <- lapply(strategies, function(s) {
        w <- .estimate_weights(se, design, strategy = s, assay = assay)
        ll <- sum(.reml_loglik(m, design, w), na.rm = TRUE)
        cal <- null_calibration(
            se, assay = assay, weights = w, group_col = group_col,
            block_cols = block_cols, alpha = alpha
        )
        cal$strategy <- s
        fit <- data.frame(
            strategy = s, loglik = ll, n_par = n_par[[s]],
            AIC = -2 * ll + 2 * n_par[[s]],
            BIC = -2 * ll + n_par[[s]] * log(nrow(m))
        )
        list(fit = fit, calibration = cal, weights = w)
    })
    names(res) <- strategies

    cal <- .as_df(do.call(rbind, lapply(res, `[[`, "calibration")))
    # mean FPR per strategy and group, then summaries across groups
    fpr <- tapply(cal$fpr, list(cal$strategy, cal$group), mean)
    summary <- .as_df(do.call(rbind, lapply(res, `[[`, "fit")))
    summary$dBIC <- summary$BIC - min(summary$BIC)
    f <- fpr[summary$strategy, , drop = FALSE]
    summary$fpr_min <- apply(f, 1, min, na.rm = TRUE)
    summary$fpr_max <- apply(f, 1, max, na.rm = TRUE)
    summary$calibration_error <- apply(abs(f - alpha), 1, mean, na.rm = TRUE)
    summary$strategy <- factor(summary$strategy, levels = strategies)

    list(
        summary = summary, calibration = cal,
        weights = lapply(res, `[[`, "weights")
    )
}
