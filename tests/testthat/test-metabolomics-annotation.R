test_that("entities are collapsed and modes merged", {
    da <- data.frame(
        feature = c("f1", "f2", "f3", "f4"), contrast = "A",
        compound_key = c("K1", "K1", "K1", "K2"),
        annot_level = c("MS2", "MS1", "MS1", "MS1"),
        AveExpr = c(10, 12, 9, 5), rt = c(1, 1.02, 5, 3)
    )
    fg <- data.frame(feature = c("f1", "f2", "f3", "f4"),
                     feature_group = c("K1_1.1", "K1_1.1", "K1_2.1", "K2_1.1"))
    ent <- collapse_to_entities(da, fg)
    # K1: MS2-supported group kept, MS1-only peak discarded
    expect_equal(sort(ent$entity_key), c("K1", "K2"))
    expect_equal(ent$feature[ent$compound_key == "K1"], "f1")
    cs <- data.frame(dataset = c("pos", "neg", "neg"),
                     compound_key = c("K1", "K1", "K2"),
                     entity_key = c("K1", "K1", "K2"),
                     annot_level = c("MS1", "MS2", "MS1"),
                     AveExpr = c(10, 8, 9), contrast = "A")
    mm <- merge_modes(cs, c("pos", "neg"))
    expect_equal(mm$mode, c("neg", "neg"))
    t2g <- data.frame(term = "P1", compound_key = c("K1", "K2"))
    expect_equal(nrow(expand_to_entities(t2g, ent)), 2)
})

test_that("match_features keeps mutual best matches", {
    x <- data.frame(feature = c("a", "b"), mz = c(100, 200), rt = c(1, 2))
    y <- data.frame(feature = c("A", "B", "C"), mz = c(100.0005, 300, 100.0004),
                    rt = c(1.05, 2, 1.5))
    m <- match_features(x, y)
    expect_equal(m$feature_x, "a")
    expect_equal(m$feature_y, "A")
})

test_that("map_to_biocyc matches by CID, InChIKey block, and KEGG", {
    cpd <- data.frame(compound_key = c("K1", "K2", "K3"),
                      cid = c(5950, NA, NA),
                      inchikey = c(NA, "ONIBWKKTOPOVIA-UHFFFAOYSA-N", NA),
                      kegg = c(NA, NA, "C00001;C00148"))
    xr <- data.frame(id = c("ALA", "PRO"), pubchem = c("5950", NA),
                     inchikey_block1 = c(NA, "ONIBWKKTOPOVIA"),
                     kegg = c("C00041", "C00148"))
    res <- map_to_biocyc(cpd, xr)
    expect_equal(res$biocyc_id[order(res$compound_key)], c("ALA", "PRO", "PRO"))
})

test_that("map_uniprot_to_genes maps protein groups to genes", {
    groups <- data.frame(pg = c("P1;P2", "P3"), ids = c("P1;P2", "P3;P4"),
                         genes = c("AT1G01010", NA))
    conv <- data.frame(uniprot = "P4", gene = "AT1G01020")
    mp <- map_uniprot_to_genes(groups, conv, "pg", "ids", "genes",
                               "AT[1-5CM]G\\d{5}")
    expect_equal(mp$gene, c("AT1G01010", "AT1G01020"))
    expect_equal(mp$source, c("genes", "ids"))
})
