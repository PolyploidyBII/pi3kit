test_that("fit_deseq2 returns the common tidy schema", {
    se <- add_size_factors(sim_counts(), method = "ratio")
    res <- fit_deseq2(se, pairwise_contrasts(c("A2x", "A4x")))
    expect_s3_class(res, "data.frame")
    expect_true(all(c("feature", "logFC", "stat", "padj", "da_class") %in%
                        names(res)))
    expect_false(anyNA(res$pval))
    # Same results as the standard DESeq2 workflow with a factor design
    dds <- DESeq2::DESeqDataSet(se, design = ~ group)
    dds <- DESeq2::DESeq(dds, quiet = TRUE)
    r <- DESeq2::results(dds, contrast = c("group", "A4x", "A2x"))
    r <- r[res$feature, ]
    expect_equal(res$logFC, r$log2FoldChange, tolerance = 1e-6)
    expect_equal(res$pval, r$pvalue, tolerance = 1e-6)
})

test_that("test_detection uses on/off rules and exact tests", {
    se <- sim_se(prop_na = 0.25)
    dd <- test_detection(se, cons_sim, min_n = 2)
    pw <- dd[dd$contrast == "T1 vs D1", ]
    expect_true(all(is.na(pw$pval)))
    g <- pw[pw$detection == "Gained", ]
    expect_true(all(g$n_det_test >= 2 & g$n_det_ref == 0))
    al <- dd[dd$contrast == "All", ]
    expect_false(all(is.na(al$pval)))
    se$lineage <- rep(c("L1", "L2", "L1", "L2"), each = 3)
    dd2 <- test_detection(se, cons_sim["All"], strata = "lineage")
    expect_equal(nrow(dd2), nrow(al))
})
