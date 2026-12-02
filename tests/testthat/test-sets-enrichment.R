test_that("make_sets and set_order are consistent", {
    df <- data.frame(feature = c("a", "b", "a"), contrast = c("A", "A", "B"),
                     direction = c("Up", "Down", "Up"))
    s <- .make_sets(df, "feature")
    expect_setequal(names(s), c("A_up", "A_down", "B_up"))
    expect_true(all(names(s) %in% .set_order(c("A", "B"))))
    expect_equal(.make_sets(df[0, ], "feature"), list())
    expect_equal(.set_order("A", prefix = "P"), c("P_A_up", "P_A_down"))
})

test_that("shared_across_contrasts counts per set", {
    df <- data.frame(
        feature = c("a", "a", "a", "b"),
        contrast = c("T1 vs D1", "T2 vs D1", "T1 vs D2", "T1 vs D1"),
        direction = "Up"
    )
    sets <- c("T1 vs D1" = "D1", "T2 vs D1" = "D1", "T1 vs D2" = "D2")
    res <- shared_across_contrasts(df, "feature", sets)
    expect_equal(res$feature, c("a", "b"))
    expect_equal(res$n_D1, c(2, 1))
    expect_equal(res$n_contrasts, c(3, 1))
    nd <- shared_across_contrasts(df, "feature", directional = FALSE)
    expect_match(nd$contrasts[1], "T1 vs D1:Up")
})

test_that("ORA, GSEA, redundancy and fry work on toy data", {
    t2g <- data.frame(term = rep(c("T1", "T2"), each = 10),
                      feature = c(letters[1:10], letters[11:20]))
    ora <- run_ora(list(A_up = letters[1:8]), universe = letters,
                   t2g = t2g, min_size = 2)
    expect_equal(ora$term[which.min(ora$pval)], "T1")
    expect_equal(unique(ora$set), "A_up")
    expect_error(run_ora(list(A = letters[1:8]), t2g = t2g), "universe")
    st <- data.frame(
        feature = rep(letters, 2), contrast = rep(c("A", "B"), each = 26),
        regulation = c(rep(c("Up", "Unchanged"), c(8, 18)),
                       rep(c("Down", "Unchanged"), c(3, 23)))
    )
    ora_df <- run_ora(st, t2g = t2g, min_size = 2)
    expect_equal(names(ora_df)[1:2], c("contrast", "direction"))
    expect_equal(unique(paste(ora_df$contrast, ora_df$direction)),
                 c("A Up", "B Down"))
    expect_equal(ora_df$pval[ora_df$contrast == "A"],
                 ora$pval, tolerance = 1e-12)
    set.seed(1)
    x <- stats::setNames(rnorm(200), paste0("g", 1:200))
    x[1:20] <- x[1:20] + 3
    t2g2 <- data.frame(term = rep(c("S1", "S2"), each = 20),
                       feature = paste0("g", c(1:20, 101:120)))
    g1 <- run_gsea(list(A = x), t2g = t2g2)
    g2 <- run_gsea(list(A = x), t2g = t2g2)
    expect_equal(g1, g2)
    expect_gt(g1$NES[g1$term == "S1"], 0)
    g3 <- run_gsea(data.frame(feature = names(x), contrast = "A", stat = x),
                   t2g = t2g2)
    expect_equal(g3$NES, g1$NES)
    expect_equal(names(g3)[1], "contrast")
    expect_error(run_gsea(data.frame(feature = "a", stat = 1), t2g2),
                 "not found")
    t2g3 <- data.frame(term = rep(c("T1", "T2", "T3"), each = 4),
                       feature = c("a", "b", "c", "d", "a", "b", "c", "e",
                                   "x", "y", "z", "w"))
    res <- data.frame(dataset = "x", contrast = "A",
                      term = c("T1", "T2", "T3"), pval = c(0.001, 0.01, 0.02))
    expect_equal(reduce_redundancy(res, t2g3, 0.5)$term, c("T1", "T3"))
    se <- sim_se(prop_na = 0)
    t2g4 <- data.frame(term = rep(c("DA", "random"), each = 20),
                       feature = rownames(se)[c(1:20, 201:220)])
    fr <- fry_sets(se, c(All = "(T1 + T2) / 2 - (D1 + D2) / 2"), t2g4)
    expect_lt(fr$pval[fr$term == "DA"], fr$pval[fr$term == "random"])
})

test_that("nes_table, shared_terms and plot_nes work", {
    gsea <- data.frame(
        dataset = "x", term = c("t1", "t1", "t2", "t2"),
        name = c("A", "A", "B", "B"), contrast = c("c1", "c2", "c1", "c2"),
        NES = c(2, 1.5, -1.8, -0.5), pval = c(1e-4, 0.01, 1e-3, 0.5),
        padj = c(0.001, 0.04, 0.01, 0.6)
    )
    nt <- nes_table(gsea)
    expect_equal(nt$term, c("A", "B"))
    expect_equal(nt$c2[2], "-0.50")
    st <- shared_terms(gsea, c(c1 = "R", c2 = "R"), min_n = 2)
    expect_equal(st$term, "t1")
    expect_s3_class(plot_nes(gsea), "ggplot")
})
