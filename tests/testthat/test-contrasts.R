test_that("make_design creates cell-means designs", {
    d <- .make_design(se_sim)
    expect_equal(colnames(d), c("D1", "D2", "T1", "T2"))
    expect_equal(nrow(d), ncol(se_sim))
    d2 <- .make_design(se_sim, block_cols = "rep_block")
    expect_equal(ncol(d2), 4 + 2)
    expect_error(.make_design(se_sim, "nope"), "not found")
})

test_that("contrast matrices are built from expressions", {
    cm <- .make_contrast_matrix(cons_sim, .make_design(se_sim))
    expect_equal(colnames(cm), names(cons_sim))
    expect_equal(unname(cm[, "All"]), c(-0.5, -0.5, 0.5, 0.5))
    expect_equal(unname(colSums(cm)), rep(0, ncol(cm)))
    expect_equal(.contrast_groups(cm, "T1 vs D1"),
                 list(test = "T1", ref = "D1"))
    expect_equal(.contrast_groups(cm, "All")$test, c("T1", "T2"))
})

test_that("non-syntactic group names are supported", {
    lv <- c("2x_2C", "4x_2C", "2x_4C")
    cm <- .make_contrast_matrix(pairwise_contrasts(lv, ref = "2x_2C"), lv)
    expect_equal(colnames(cm), c("4x_2C vs 2x_2C", "2x_4C vs 2x_2C"))
    expect_equal(unname(cm[, 1]), c(-1, 1, 0))
    expect_equal(.contrast_groups(cm, "2x_4C vs 2x_2C")$test, "2x_4C")
})

test_that("pairwise and ploidy contrasts have expected names", {
    expect_length(pairwise_contrasts(c("a", "b", "c")), 3)
    pc <- pairwise_contrasts(c("D", "T"), labels = c(D = "Dip", T = "Tet"))
    expect_equal(names(pc), "Tet vs Dip")
    expect_named(ploidy_contrast(se_sim, "4x", "2x", name = "Pooled"),
                 "Pooled")
})
