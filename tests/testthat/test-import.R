test_that("make_ms_se matches samples to colData", {
    mat <- matrix(1:6, nrow = 2, dimnames = list(NULL, c("s2", "s1", "s3")))
    cd <- data.frame(sample_id = c("s1", "s2", "s3"), g = c("A", "A", "B"))
    se <- .make_ms_se(mat, data.frame(`Protein Group` = c("P1", "P2"),
                                     check.names = FALSE), cd,
                     feature_ids = c("P1", "P2"))
    expect_equal(SummarizedExperiment::assay(se)[, "s1"], c(P1 = 3, P2 = 4))
    expect_true("protein_group" %in%
                    names(SummarizedExperiment::rowData(se)))
    cd$sample_id[1] <- "zz"
    expect_error(.make_ms_se(mat, NULL, cd, feature_ids = c("a", "b")),
                 "not found")
})

test_that("DIA-NN and MS-DIAL fixtures are read", {
    f <- system.file("extdata", "diann_pg_matrix.tsv", package = "pi3kit")
    se <- read_diann_matrix(f, sample_pattern = "Prot\\.(\\d+)\\.wiff$")
    expect_equal(dim(se), c(30L, 12L))
    expect_equal(colnames(se)[1], "01")
    se2 <- read_diann_matrix(f)
    expect_equal(colnames(se2)[1], "Ara. polyploidy Prot.01")
    f2 <- system.file("extdata", "msdial_pos.tsv", package = "pi3kit")
    ms <- read_msdial(f2, sample_pattern = "met\\.(\\d+)$", prefix = "pos")
    expect_equal(ncol(ms), 12)
    rd <- SummarizedExperiment::rowData(ms)
    expect_true(all(c("rt", "mz") %in% names(rd)))
    expect_match(rownames(ms)[1], "^pos_")
    expect_equal(clean_library_name("L-Serine (HR NIST) [Smart Confirmation]"),
                 "L-Serine")
    expect_equal(.clean_names("Average Rt(min)"), "average_rt_min")
})
