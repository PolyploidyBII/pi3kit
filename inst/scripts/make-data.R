#' Code used to create the example data sets in `data/` and the reader
#' fixtures in `inst/extdata/`.
#'
#' Run from the package root with:
#'
#'     ulimit -v 6000000; R_MAX_VSIZE=4Gb Rscript inst/scripts/make-data.R
#'
#' (memory-capped; large objects are loaded one at a time and freed with
#' gc()). Sources:
#'
#' - MS data: ArabidopsisMS project (PI3; A. thaliana diploid and
#'   colchicine-induced tetraploid lines, ZenoTOF; proteomics with DIA-NN,
#'   metabolomics with MS-DIAL), expected at `../ArabidopsisMS`. Only the
#'   diploid not exposed to colchicine (D1 in the project, renamed to D)
#'   and the three tetraploid lines (T1-T3) are included; the
#'   colchicine-exposed diploid (D2; samples 04-06) is removed.
#' - RNA-seq data: TranscriptomicsTraining project (PI3; 3' tag RNA-seq of
#'   A. thaliana genotypes 'C' and 'E' at different ploidy levels, with
#'   ERCC spike-ins), salmon output on Zenodo (record 22938731).
#' - MapMan gene sets: pi3db data package (GitHub: PolyploidyBII/pi3db).
#'

suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(QFeatures)
})
pkgload::load_all(".", quiet = TRUE)

p_ms <- normalizePath("../ArabidopsisMS")
stopifnot(dir.exists(p_ms))


# Samples to keep (D1 and T1-T3; D2 is removed) and their new names
drop_ids <- c("04", "05", "06")
keep_samples <- function(se) {
    se <- se[, !colData(se)$sample_id %in% drop_ids]
    a <- assay(se)
    se <- se[rowSums(!is.na(a) & a != 0) > 0, ] # detected in kept samples
    colnames(se) <- sub("^D1_", "D_", colnames(se))
    se
}

# 1) ms_ath: QFeatures object with raw MS data -----------------------------
prot <- readRDS(file.path(p_ms, "products", "result_files", "prot_qf.rds"))
cd <- colData(prot)[, c("sample_id", "ploidy", "line", "group", "rep_block")]
se_prot <- getWithColData(prot, "DIANN_raw")
rowData(se_prot) <- rowData(se_prot)[, c(
    "protein_names", "genes", "agi", "symbol", "description"
)]
se_prot <- keep_samples(se_prot)
colData(se_prot) <- NULL
rm(prot); invisible(gc())

cd <- cd[!cd$sample_id %in% drop_ids, ]
rownames(cd) <- sub("^D1_", "D_", rownames(cd))
cd$line <- factor(sub("^D1$", "D", cd$line), levels = c("D", "T1", "T2", "T3"))
cd$group <- factor(sub("^Diploid_1$", "Diploid", cd$group),
                   levels = c("Diploid", paste0("Tetraploid_", 1:3)))
cd$ploidy <- droplevels(cd$ploidy)
cd$rep_block <- droplevels(cd$rep_block)

metab <- readRDS(file.path(p_ms, "products", "result_files", "metab_qf.rds"))
metab_cols <- c(
    "rt", "mz", "metabolite_name", "adduct", "formula", "ontology",
    "inchikey", "compound_name", "annot_level", "cid", "kegg",
    "compound_key"
)
get_metab <- function(x) {
    se <- getWithColData(metab, x)
    se <- se[rowData(se)$annot_level != "none", ] # annotated features only
    rowData(se) <- rowData(se)[, metab_cols]
    se <- keep_samples(se)
    colData(se) <- NULL
    se
}
se_pos <- get_metab("MSDIAL_pos_raw")
se_neg <- get_metab("MSDIAL_neg_raw")
rm(metab); invisible(gc())

ms_ath <- QFeatures(
    list(protein = se_prot, metab_pos = se_pos, metab_neg = se_neg),
    colData = cd
)
save(ms_ath, file = "data/ms_ath.rda", compress = "xz")


# 2) ath_mapman: MapMan gene sets ------------------------------------------
# From the pi3db data package (GitHub: PolyploidyBII/pi3db)
mm <- pi3db::get_mapman("ath")
ath_mapman <- list(t2g = mm$t2g, t2n = mm$t2n[, c("term", "name")])
rm(mm)
save(ath_mapman, file = "data/ath_mapman.rda", compress = "xz")


# 3) Reader fixtures (first 30 features; D2 samples removed) ----------------
dn <- readxl::read_xlsx(
    file.path(p_ms, "data", "proteomics", "DIA-NN.xlsx"), n_max = 30,
    .name_repair = "minimal"
)
names(dn) <- sub(".*\\\\", "", names(dn)) # keep file names only
dn <- dn[, !grepl("Prot\\.(04|05|06)\\.wiff$", names(dn))]
utils::write.table(dn, "inst/extdata/diann_pg_matrix.tsv", sep = "\t",
                   row.names = FALSE, quote = FALSE, na = "")

md <- readxl::read_xlsx(
    file.path(p_ms, "data", "metabolomics", "MSDial_ pos.xlsx"),
    col_names = FALSE, n_max = 35, .name_repair = "minimal"
)
# Header row with column names is the 5th row (rows 1-4: sample metadata)
hdr <- unlist(md[5, ])
md <- md[, !hdr %in% paste0("Ara. polyploidy met.", drop_ids)]
hdr <- unlist(md[5, ])
smp <- grep("^Ara\\. polyploidy met\\.", hdr)
avg <- which(unlist(md[4, ]) %in% c("Average", "Stdev"))
vals <- apply(md[-(1:5), smp], 2, as.numeric)
md[-(1:5), avg[1]] <- as.character(rowMeans(vals))
md[-(1:5), avg[2]] <- as.character(apply(vals, 1, stats::sd))
utils::write.table(md, "inst/extdata/msdial_pos.tsv", sep = "\t",
                   row.names = FALSE, col.names = FALSE, quote = FALSE,
                   na = "")


# 4) rnaseq_ath: gene-level counts with ERCC spike-ins ----------------------
# Preferred route: salmon output from Zenodo (requires tximeta, rplaza, and
# access to Zenodo). If Zenodo cannot be reached, a fallback object is
# built from the processed objects of the TranscriptomicsTraining project
# (no ERCC rows; spike-in size factors from the original analysis are
# stored in metadata(rnaseq_ath)$spikein_size_factors).
build_rnaseq_zenodo <- function() {
    dl_dir <- file.path(tempdir(), "zenodo")
    dir.create(dl_dir, showWarnings = FALSE)
    zen <- "https://zenodo.org/records/22938731/files/"
    zip <- file.path(dl_dir, "star_salmon.zip")
    utils::download.file(paste0(zen, "star_salmon.zip?download=1"), zip,
                         mode = "wb")
    utils::unzip(zip, exdir = dl_dir)
    coldata <- utils::read.delim(paste0(zen,
                                        "sample_metadata.tsv?download=1"))
    qfiles <- list.files(file.path(dl_dir, "star_salmon"),
                         pattern = "\\.sf$", recursive = TRUE,
                         full.names = TRUE)
    cd_rna <- merge(
        data.frame(files = qfiles, names = basename(dirname(qfiles))),
        coldata, by.x = "names", by.y = "sample"
    )
    se_tx <- tximeta::tximeta(cd_rna, skipMeta = TRUE)
    tx2gene <- rplaza::get_id_conversions("ath")
    tx2gene <- tx2gene[tx2gene$alt_id_type == "tid", ]
    tx2gene <- data.frame(txid = tx2gene$alt_id,
                          geneid = tx2gene$original_id)
    ercc <- grep("^ERCC", rownames(se_tx), value = TRUE)
    tx2gene <- rbind(tx2gene, data.frame(txid = ercc,
                                         geneid = sub("_gene", "", ercc)))
    # 3' tag RNA-seq: no transcript length correction
    se <- tximeta::summarizeToGene(
        se_tx, tx2gene = tx2gene, countsFromAbundance = "no",
        skipRanges = TRUE
    )
    rm(se_tx); invisible(gc())
    counts <- round(assay(se, "counts"))
    list(counts = counts[rowSums(counts) > 0, ],
         coldata = as.data.frame(colData(se)), sf = NULL)
}

build_rnaseq_local <- function() {
    p_tt <- normalizePath("../TranscriptomicsTraining/products/results")
    lib <- readRDS(file.path(p_tt, "se_deseq2.rds"))
    si <- readRDS(file.path(p_tt, "se_spikein.rds"))
    genes <- union(rownames(lib), rownames(si))
    counts <- matrix(0, length(genes), ncol(lib),
                     dimnames = list(genes, colnames(lib)))
    counts[rownames(lib), ] <- assay(lib, "counts")
    counts[rownames(si), colnames(si)] <- assay(si, "counts")
    list(counts = counts, coldata = as.data.frame(colData(lib)),
         sf = si$sizeFactor[match(colnames(lib), colnames(si))])
}

rna <- tryCatch(build_rnaseq_zenodo(), error = function(e) {
    message("Zenodo route failed (", conditionMessage(e), "); ",
            "building fallback object from local files.")
    build_rnaseq_local()
})
storage.mode(rna$counts) <- "integer"
rnaseq_ath <- SummarizedExperiment(
    assays = list(counts = rna$counts),
    colData = S4Vectors::DataFrame(
        genotype = factor(rna$coldata$genotype),
        ploidy = factor(rna$coldata$ploidy),
        genotype_ploidy = factor(rna$coldata$genotype_ploidy),
        spike_in = as.logical(rna$coldata$spike_in),
        row.names = rownames(rna$coldata)
    )
)
if (!is.null(rna$sf)) {
    metadata(rnaseq_ath)$spikein_size_factors <- stats::setNames(
        rna$sf, colnames(rnaseq_ath)
    )
}
save(rnaseq_ath, file = "data/rnaseq_ath.rda", compress = "xz")
