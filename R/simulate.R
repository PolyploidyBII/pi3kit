
# Simulated data ----

#' Simulate MS-like log-abundance data
#'
#' Simulates log2 abundances for a design with diploid and tetraploid
#' lines (groups nested in ploidy levels), with differentially abundant
#' features, group-specific variances, and missing values (more likely
#' for low-abundance features). Useful for examples and tests.
#'
#' @param n_features Number of features.
#' @param groups Named character vector mapping groups to ploidy levels.
#' @param n_reps Number of replicates per group.
#' @param prop_da Proportion of features with ploidy effects.
#' @param sd_group Named numeric vector of within-group SDs (recycled).
#' @param prop_na Approximate proportion of missing values.
#' @param seed Random seed.
#'
#' @return A `SummarizedExperiment` object with assay `intensity` (log2
#'   abundances) and colData columns `group`, `ploidy`, and `rep_block`.
#'   Features with true ploidy effects are flagged in rowData column
#'   `is_da`.
#'
#' @importFrom withr with_seed
#' @export
#' @examples
#' se <- sim_se()
#' se
sim_se <- function(n_features = 300,
                   groups = c(D1 = "2x", D2 = "2x", T1 = "4x", T2 = "4x"),
                   n_reps = 3, prop_da = 0.2, sd_group = c(0.3, 0.3, 0.6,
                                                           0.3),
                   prop_na = 0.05, seed = 123) {
    with_seed(seed, .sim_se(n_features, groups, n_reps, prop_da,
                                   sd_group, prop_na))
}

#' @importFrom S4Vectors DataFrame
#' @importFrom stats plogis quantile rnorm runif
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @noRd
.sim_se <- function(n_features, groups, n_reps, prop_da, sd_group,
                    prop_na) {
    ng <- length(groups)
    sd_group <- rep_len(sd_group, ng)
    group <- factor(rep(names(groups), each = n_reps), levels = names(groups))
    ploidy <- factor(unname(groups[as.character(group)]),
                     levels = unique(groups))
    base <- rnorm(n_features, mean = 20, sd = 2)
    is_da <- seq_len(n_features) <= round(n_features * prop_da)
    eff <- ifelse(is_da, sample(c(-1.5, 1.5), n_features, TRUE), 0)
    tet <- as.numeric(ploidy != levels(ploidy)[1])
    sds <- sd_group[as.integer(group)]
    m <- outer(base, rep(1, length(group))) + outer(eff, tet) +
        matrix(rnorm(n_features * length(group)), n_features) *
        outer(rep(1, n_features), sds)
    p_na <- plogis(-(m - quantile(m, prop_na)) * 2)
    m[matrix(runif(length(m)), nrow(m)) < p_na] <- NA
    smp <- paste0(group, "_", rep(seq_len(n_reps), ng))
    dimnames(m) <- list(sprintf("F%04d", seq_len(n_features)), smp)
    cd <- DataFrame(
        group = group, ploidy = ploidy,
        rep_block = factor(paste0("R", rep(seq_len(n_reps), ng))),
        row.names = smp
    )
    SummarizedExperiment(
        assays = list(intensity = m), colData = cd,
        rowData = DataFrame(is_da = is_da, row.names = rownames(m))
    )
}
