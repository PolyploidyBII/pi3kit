# Regression test against the original ArabidopsisMS analyses (only run
# where the project folder is available)
test_that("fit_limma reproduces ArabidopsisMS proteomics results", {
    p <- file.path(test_path(), "..", "..", "..", "ArabidopsisMS",
                   "products", "result_files")
    skip_if_not(file.exists(file.path(p, "prot_qf.rds")))
    skip_on_cran()
    qf <- readRDS(file.path(p, "prot_qf.rds"))
    old <- readRDS(file.path(p, "prot_da_stats.rds"))
    se <- qf[["DIANN_norm"]]
    lv <- c(D1 = "Diploid_1", D2 = "Diploid_2", T1 = "Tetraploid_1",
            T2 = "Tetraploid_2", T3 = "Tetraploid_3")
    cons <- c(
        pairwise_contrasts(lv, ref = lv[c("D1", "D2")],
                           labels = stats::setNames(names(lv), lv)),
        "D2 vs D1" = "Diploid_2 - Diploid_1",
        pairwise_contrasts(lv[3:5], labels = stats::setNames(names(lv), lv)),
        ploidy_contrast(se, "Tetraploid", "Diploid")
    )
    res <- suppressWarnings(fit_limma(se, cons, weights = "group"))
    old <- old[old$dataset == "DIANN", ]
    m <- merge(res, old, by = c("feature", "contrast"))
    expect_gt(nrow(m), 0.95 * nrow(old))
    expect_equal(m$logFC.x, m$logFC.y, tolerance = 1e-6)
    expect_equal(m$pval.x, m$pval.y, tolerance = 1e-6)
})
