# Small simulated data sets used across tests
se_sim <- sim_se(n_features = 200, prop_na = 0.1)
# Features observed in all groups (avoids 'Partial NA coefficients' warnings)
nobs_sim <- .n_obs_by_group(SummarizedExperiment::assay(se_sim), se_sim$group)
se_sim <- se_sim[rowSums(nobs_sim == 0) == 0, ]
cons_sim <- c(
    pairwise_contrasts(levels(se_sim$group), ref = "D1"),
    ploidy_contrast(se_sim, test = "4x", ref = "2x")
)

# Simulated counts with spike-ins
sim_counts <- function(seed = 1) {
    set.seed(seed)
    n <- 300
    ns <- 8
    cd <- S4Vectors::DataFrame(
        group = factor(rep(c("A2x", "A4x"), each = 4)),
        spike_in = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE),
        row.names = paste0("s", seq_len(ns))
    )
    mu <- rexp(n, 1 / 200)
    depth <- c(1, 1.5, 0.8, 1.2, 1, 1.3, 0.9, 1.1)
    m <- matrix(rpois(n * ns, outer(mu, depth)), n,
                dimnames = list(paste0("G", seq_len(n)), rownames(cd)))
    ercc <- matrix(rpois(20 * ns, outer(rexp(20, 1 / 100), depth / 2)), 20,
                   dimnames = list(sprintf("ERCC-%05d", 1:20), rownames(cd)))
    SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = rbind(m, ercc)), colData = cd
    )
}
