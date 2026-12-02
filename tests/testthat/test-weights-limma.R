test_that("weights are estimated with all strategies", {
    d <- .make_design(se_sim)
    expect_equal(unname(.estimate_weights(se_sim, d, "none")), rep(1, 12))
    wg <- .estimate_weights(se_sim, d, "group")
    expect_length(wg, 12)
    # T1 was simulated with a larger SD, so it should get lower weights
    expect_lt(mean(wg[se_sim$group == "T1"]), mean(wg[se_sim$group == "D1"]))
    expect_length(.estimate_weights(se_sim, d, "sample"), 12)
})

test_that("check_weights and compare_weights return expected structures", {
    chk <- check_weights(se_sim)
    expect_named(chk, c("weights_ploidy", "weights_group", "log2_var_ratio"))
    expect_length(chk$weights_group, 4)
    cw <- compare_weights(se_sim, strategies = c("none", "group"))
    expect_equal(nrow(cw$summary), 2)
    expect_true(all(c("BIC", "dBIC", "calibration_error") %in%
                        names(cw$summary)))
    expect_true(all(cw$calibration$fpr >= 0 & cw$calibration$fpr <= 1))
})

test_that("reml_loglik and replicate_splits behave", {
    m <- SummarizedExperiment::assay(se_sim)
    ll <- .reml_loglik(m, .make_design(se_sim), rep(1, 12))
    expect_length(ll, nrow(m))
    expect_length(.replicate_splits(3), 3)
    expect_length(.replicate_splits(4), 3)
    expect_length(.replicate_splits(1), 0)
})

test_that("fit_limma returns the common tidy schema", {
    res <- fit_limma(se_sim, cons_sim, weights = "group")
    cols <- c("feature", "contrast", "logFC", "AveExpr", "stat", "pval",
              "padj", "regulation", "regulation_fc", "da_class")
    expect_s3_class(res, "data.frame")
    expect_true(all(cols %in% names(res)))
    expect_equal(levels(res$contrast), names(cons_sim))
    # Simulated DA features are recovered in the pooled contrast
    all <- res[res$contrast == "All", ]
    is_da <- SummarizedExperiment::rowData(se_sim)[all$feature, "is_da"]
    expect_gt(mean(all$regulation[is_da] != "Unchanged"), 0.8)
    expect_lt(mean(all$regulation[!is_da] != "Unchanged"), 0.1)
    res2 <- fit_limma(se_sim, cons_sim, min_obs = 3, dup_block = "rep_block",
                      weights = "none")
    expect_lte(nrow(res2), nrow(res))
    expect_equal(nrow(count_da(res)), length(cons_sim))
})

test_that("add_da_classes handles NAs and cut-offs", {
    df <- data.frame(logFC = c(2, 0.2, -1, 0, 3),
                     padj = c(0.01, 0.01, 0.01, 1, NA))
    out <- .add_da_classes(df)
    expect_equal(out$regulation, c("Up", "Up", "Down", "Unchanged",
                                   "Unchanged"))
    expect_equal(as.character(out$da_class),
                 c("Up (P + FC)", "Up (P; small FC)", "Down (P + FC)",
                   "Unchanged", "Unchanged"))
})
