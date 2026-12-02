test_that("keep_by_group counts observations per group", {
    m <- matrix(c(1, NA, NA, 2, 3, 4, NA, NA, NA, NA, 1, 2), nrow = 2)
    expect_equal(.keep_by_group(m, rep(c("A", "B"), each = 3), 2),
                 c(TRUE, TRUE))
    expect_equal(.keep_by_group(m, rep(c("A", "B"), each = 3), 3),
                 c(FALSE, FALSE))
})

test_that("filter_by_group works on SE and QFeatures", {
    f <- filter_by_group(se_sim, min_n = 3)
    expect_lte(nrow(f), nrow(se_sim))
    qf <- QFeatures::QFeatures(list(x = se_sim),
                               colData = SummarizedExperiment::colData(se_sim))
    qf <- filter_by_group(qf, min_n = 3, i = "x", name = "y")
    expect_equal(nrow(qf[["y"]]), nrow(f))
    expect_error(filter_by_group(qf, i = "x"), "required")
})

test_that("reference median normalization equals log-scale PQN", {
    m <- SummarizedExperiment::assay(se_sim)
    pqn_log <- function(m) {
        ref <- matrixStats::rowMedians(m, na.rm = TRUE)
        f <- matrixStats::colMedians(m - ref, na.rm = TRUE)
        sweep(m, 2, f, "-")
    }
    expect_equal(.normalize_ref_median(m), pqn_log(m))
    se <- .normalize_ref_median(se_sim)
    expect_true("norm_factor" %in% names(SummarizedExperiment::colData(se)))
    m2 <- m
    m2[, 1] <- m2[, 1] + 2
    expect_equal(unname(.ref_median_factors(m2)[1] - .ref_median_factors(m)[1]),
                 2, tolerance = 0.2)
})

test_that("normalize_ms adds linked sets", {
    qf <- QFeatures::QFeatures(list(x = se_sim),
                               colData = SummarizedExperiment::colData(se_sim))
    qf <- normalize_ms(qf, "x", "x_norm")
    qf <- normalize_ms(qf, "x", "x_med", method = "center.median")
    expect_true(all(c("x_norm", "x_med") %in% names(qf)))
})

test_that("size factors and RNA-seq normalization splits", {
    se <- sim_counts()
    sf <- add_size_factors(se, method = "ratio")
    expect_equal(nrow(sf), 300)
    expect_true(all(sf$sizeFactor > 0))
    si <- add_size_factors(se, method = "spikein")
    expect_false(isTRUE(all.equal(si$sizeFactor, sf$sizeFactor)))
    expect_error(add_size_factors(se[1:10, ], method = "spikein"), "spike-in")
    sp <- split_rnaseq_normalizations(se)
    expect_named(sp, c("libsize", "spikein"))
    expect_equal(ncol(sp$spikein), 7)
    expect_false(any(grepl("^ERCC", rownames(sp$spikein))))
    expect_equal(nrow(filter_low_counts(se, min_count = 1e6)), 0)
})
