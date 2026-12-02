
# Import of MS data ----

#' Read a delimited or Excel table
#' @importFrom utils read.table
#' @noRd
.read_table <- function(file, skip = 0, sheet = 1, na = c("", "NA")) {
    if (grepl("\\.xlsx?$", file, ignore.case = TRUE)) {
        .require("readxl", "read Excel files")
        df <- readxl::read_excel(file, sheet = sheet, skip = skip, na = na,
                                 .name_repair = "minimal")
        return(as.data.frame(df, check.names = FALSE))
    }
    sep <- if (grepl("\\.csv(\\.gz)?$", file, ignore.case = TRUE)) "," else
        "\t"
    read.table(file, sep = sep, header = TRUE, skip = skip,
                      na.strings = na, check.names = FALSE, quote = "\"",
                      comment.char = "", stringsAsFactors = FALSE)
}

#' Sample IDs from column names or run names
#' @noRd
.extract_ids <- function(x, pattern) {
    m <- regmatches(x, regexec(pattern, x, perl = TRUE))
    vapply(seq_along(x), function(i) {
        if (length(m[[i]]) > 1) return(m[[i]][2])
        b <- basename(gsub("\\\\", "/", x[i]))
        sub("\\.[^.]+$", "", b)
    }, character(1))
}

#' Create a SummarizedExperiment object from an abundance matrix
#'
#' Combines an abundance matrix, feature metadata, and sample metadata
#' into a `SummarizedExperiment` object. Columns of the abundance matrix
#' are matched to rows of `coldata` by sample IDs, and reordered to follow
#' `coldata`.
#'
#' @param mat Abundance matrix or data frame (features x samples).
#' @param rowdata Data frame of feature metadata (one row per feature).
#'   Column names are cleaned with .clean_names().
#' @param coldata Optional data frame of sample metadata. If `NULL`, a
#'   data frame with sample IDs only is created.
#' @param sample_ids Sample IDs of the columns of `mat`.
#' @param feature_ids Feature IDs (row names).
#' @param sample_id_col Column of `coldata` with sample IDs.
#' @param assay_name Name of the assay.
#'
#' @return A `SummarizedExperiment` object. Column names are the row
#'   names of `coldata` (if any) or sample IDs.
#'
#' @importFrom S4Vectors DataFrame
#' @importFrom stats setNames
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @noRd
.make_ms_se <- function(mat, rowdata = NULL, coldata = NULL,
                       sample_ids = colnames(mat),
                       feature_ids = rownames(mat),
                       sample_id_col = "sample_id",
                       assay_name = "intensity") {
    mat <- as.data.frame(mat, check.names = FALSE)
    mat <- vapply(mat, function(x) suppressWarnings(as.numeric(x)),
                  numeric(nrow(mat)))
    mat <- matrix(mat, ncol = length(sample_ids))
    sample_ids <- as.character(sample_ids)
    if (is.null(coldata)) {
        coldata <- data.frame(sample_id = sample_ids, row.names = sample_ids)
        names(coldata) <- sample_id_col
    }
    coldata <- as.data.frame(coldata)
    if (!sample_id_col %in% names(coldata)) {
        stop("Column '", sample_id_col, "' not found in 'coldata'.",
             call. = FALSE)
    }
    idx <- match(as.character(coldata[[sample_id_col]]), sample_ids)
    if (anyNA(idx)) {
        stop("Samples in 'coldata' not found in the data: ",
             paste(coldata[[sample_id_col]][is.na(idx)], collapse = ", "),
             call. = FALSE)
    }
    mat <- mat[, idx, drop = FALSE]
    rn <- rownames(coldata)
    if (is.null(rn) || identical(rn, as.character(seq_len(nrow(coldata))))) {
        rn <- as.character(coldata[[sample_id_col]])
    }
    rownames(coldata) <- rn
    if (is.null(feature_ids)) {
        feature_ids <- sprintf("F%05d", seq_len(nrow(mat)))
    }
    if (anyDuplicated(feature_ids)) {
        stop("Feature IDs must be unique.", call. = FALSE)
    }
    dimnames(mat) <- list(as.character(feature_ids), rn)
    if (is.null(rowdata)) rowdata <- data.frame(row.names = rownames(mat))
    rowdata <- as.data.frame(rowdata, check.names = FALSE)
    names(rowdata) <- make.unique(.clean_names(names(rowdata)), sep = "_")
    rownames(rowdata) <- rownames(mat)
    SummarizedExperiment(
        assays = setNames(list(mat), assay_name),
        rowData = DataFrame(rowdata, check.names = FALSE),
        colData = DataFrame(coldata, check.names = FALSE)
    )
}

#' Read an abundance table in wide format
#'
#' Generic reader for tables with one row per feature, feature metadata
#' columns, and one abundance column per sample (as exported by most MS
#' software). Sample columns are detected with `sample_pattern`; if it
#' contains a capture group, the group is used as sample ID; otherwise,
#' sample IDs are the base names of column names without extensions.
#'
#' @param file Path to a delimited text (TSV, CSV) or Excel file.
#' @param sample_pattern Regular expression (Perl-compatible) matching
#'   sample columns.
#' @param coldata Optional data frame of sample metadata, with sample IDs
#'   in column `sample_id_col`. Sample columns are matched to rows of
#'   `coldata` by sample ID, and reordered to follow `coldata`. If `NULL`,
#'   a data frame with sample IDs only is created.
#' @param id_col Optional column with feature IDs. If `NULL`, IDs are row
#'   numbers.
#' @param prefix Optional prefix for feature IDs (e.g., `"pos"`).
#' @param meta_cols Feature metadata columns. Default: all columns that
#'   are not sample columns.
#' @param skip Number of lines to skip before the header.
#' @param sheet Sheet (Excel files).
#' @param na Strings interpreted as missing values.
#' @param sample_id_col Column of `coldata` with sample IDs.
#' @param assay_name Name of the assay.
#'
#' @return A `SummarizedExperiment` object with abundances in assay
#'   `assay_name`, cleaned feature metadata column names in rowData
#'   (lower case, with underscores), and `coldata` in colData. Column names
#'   are the row names of `coldata` (if any) or sample IDs.
#'
#' @export
#' @examples
#' f <- system.file("extdata", "diann_pg_matrix.tsv", package = "pi3kit")
#' se <- read_ms_table(f, sample_pattern = "Prot\\.(\\d+)\\.wiff$",
#'     id_col = "Protein.Group")
#' se
read_ms_table <- function(file, sample_pattern, coldata = NULL,
                          id_col = NULL, prefix = NULL, meta_cols = NULL,
                          skip = 0, sheet = 1, na = c("", "NA"),
                          sample_id_col = "sample_id",
                          assay_name = "intensity") {
    dat <- .read_table(file, skip = skip, sheet = sheet, na = na)
    scols <- grep(sample_pattern, names(dat), perl = TRUE)
    if (length(scols) == 0) {
        stop("No columns match 'sample_pattern'.", call. = FALSE)
    }
    ids <- .extract_ids(names(dat)[scols], sample_pattern)
    if (is.null(meta_cols)) meta_cols <- names(dat)[-scols]
    fid <- if (is.null(id_col)) seq_len(nrow(dat)) else dat[[id_col]]
    if (is.null(id_col)) fid <- sprintf("%05d", fid)
    if (!is.null(prefix)) fid <- paste(prefix, fid, sep = "_")
    .make_ms_se(
        dat[, scols, drop = FALSE], dat[, meta_cols, drop = FALSE],
        coldata = coldata, sample_ids = ids, feature_ids = fid,
        sample_id_col = sample_id_col, assay_name = assay_name
    )
}

#' Read DIA-NN matrices
#'
#' Reads DIA-NN output matrices (e.g., `report.pg_matrix.tsv`,
#' `report.pr_matrix.tsv`, or Excel exports of them), in which sample
#' columns are raw file paths.
#'
#' @inheritParams read_ms_table
#' @param id_col Column with feature IDs (`"Protein.Group"` for protein
#'   group matrices; `"Precursor.Id"` for precursor matrices).
#'
#' @param ... Additional arguments passed to [read_ms_table()].
#' @return A `SummarizedExperiment` object (see [read_ms_table()]).
#'
#' @export
#' @examples
#' f <- system.file("extdata", "diann_pg_matrix.tsv", package = "pi3kit")
#' read_diann_matrix(f, sample_pattern = "Prot\\.(\\d+)\\.wiff$")
read_diann_matrix <- function(file, coldata = NULL,
                              sample_pattern = "\\.(?:d|raw|wiff|mzML|dia)$",
                              id_col = "Protein.Group",
                              sample_id_col = "sample_id", ...) {
    read_ms_table(file, sample_pattern = sample_pattern, coldata = coldata,
                  id_col = id_col, sample_id_col = sample_id_col, ...)
}

#' Read precursor quantities from a DIA-NN main report
#'
#' Precursors are filtered with the same criteria used by DIA-NN for its
#' matrices (run-specific precursor q-value and global protein group
#' q-value <= `qvalue`). Un-normalized quantities (`Precursor.Quantity`)
#' are used by default, so that normalization can be done in R.
#'
#' @param file Path to the main report (`report.parquet`, or `report.tsv`
#'   for DIA-NN < 2.0).
#' @param coldata Optional data frame of sample metadata, with sample IDs
#'   in column `sample_id_col`.
#' @param qvalue Q-value cut-off.
#' @param quantity Quantity column.
#' @param run_pattern Optional regular expression with a capture group to
#'   extract sample IDs from run names. Default: run names are used.
#' @param sample_id_col Column of `coldata` with sample IDs.
#'
#' @return A `SummarizedExperiment` object (precursors x runs), with
#'   precursor and protein group information in rowData.
#'
#' @export
#' @examples
#' \dontrun{
#' se <- read_diann_report("report.parquet")
#' }
read_diann_report <- function(file, coldata = NULL, qvalue = 0.01,
                              quantity = "Precursor.Quantity",
                              run_pattern = NULL,
                              sample_id_col = "sample_id") {
    cols <- c("Run", "Precursor.Id", "Modified.Sequence",
              "Stripped.Sequence", "Precursor.Charge", "Protein.Group",
              "Protein.Ids", "Protein.Names", "Genes", "Proteotypic",
              quantity, "Q.Value", "Lib.PG.Q.Value")
    if (grepl("\\.parquet$", file)) {
        .require("arrow", "read parquet files")
        d <- as.data.frame(arrow::read_parquet(file, col_select = cols))
    } else {
        d <- .read_table(file)[, cols]
    }
    d <- d[d$Q.Value <= qvalue & d$Lib.PG.Q.Value <= qvalue, , drop = FALSE]
    runs <- unique(d$Run)
    ids <- if (is.null(run_pattern)) runs else .extract_ids(runs,
                                                             run_pattern)
    prec <- unique(d$Precursor.Id)
    mat <- matrix(NA_real_, nrow = length(prec), ncol = length(runs),
                  dimnames = list(prec, runs))
    mat[cbind(match(d$Precursor.Id, prec), match(d$Run, runs))] <-
        d[[quantity]]
    rd <- d[!duplicated(d$Precursor.Id), setdiff(cols, c(
        "Run", quantity, "Q.Value", "Lib.PG.Q.Value"
    ))]
    rd <- rd[match(prec, rd$Precursor.Id), ]
    .make_ms_se(mat, rd, coldata = coldata, sample_ids = ids,
               feature_ids = prec, sample_id_col = sample_id_col)
}

#' Read MS-DIAL alignment tables
#'
#' MS-DIAL alignment exports have metadata rows (class, file type,
#' injection order, batch) above the header (`skip = 4`), and empty
#' annotations encoded as 'null'. Summary columns (e.g., average and SD)
#' are excluded if they do not match `sample_pattern`.
#'
#' @inheritParams read_ms_table
#'
#' @param ... Additional arguments passed to [read_ms_table()].
#' @return A `SummarizedExperiment` object (see [read_ms_table()]), with
#'   feature IDs '<prefix>_<Alignment ID>'.
#'
#' @export
#' @examples
#' f <- system.file("extdata", "msdial_pos.tsv", package = "pi3kit")
#' se <- read_msdial(f, sample_pattern = "met\\.(\\d+)$", prefix = "pos")
#' head(SummarizedExperiment::rowData(se)[, c("rt", "mz", "metabolite_name")])
read_msdial <- function(file, sample_pattern, coldata = NULL,
                        prefix = NULL, skip = 4,
                        sample_id_col = "sample_id", ...) {
    read_ms_table(
        file, sample_pattern = sample_pattern, coldata = coldata,
        id_col = "Alignment ID", prefix = prefix, skip = skip,
        na = c("", "NA", "null"), sample_id_col = sample_id_col, ...
    ) |>
        .rename_rowdata(c(average_rt_min = "rt", average_mz = "mz"))
}

#' Rename rowData columns if present
#' @importFrom SummarizedExperiment rowData "rowData<-"
#' @noRd
.rename_rowdata <- function(se, map) {
    rd <- rowData(se)
    hit <- names(map) %in% colnames(rd)
    colnames(rd)[match(names(map)[hit], colnames(rd))] <- map[hit]
    rowData(se) <- rd
    se
}

#' Read Compound Discoverer results
#'
#' @inheritParams read_ms_table
#'
#' @param ... Additional arguments passed to [read_ms_table()].
#' @return A `SummarizedExperiment` object (see [read_ms_table()]).
#'
#' @export
#' @examples
#' \dontrun{
#' se <- read_compound_discoverer("CD.xlsx", prefix = "cd")
#' }
read_compound_discoverer <- function(file, coldata = NULL,
                                     sample_pattern = "^Group Area: (.+)$",
                                     prefix = "cd", sheet = "Compounds",
                                     sample_id_col = "sample_id", ...) {
    read_ms_table(file, sample_pattern = sample_pattern, coldata = coldata,
                  prefix = prefix, sheet = sheet,
                  sample_id_col = sample_id_col, ...)
}

#' Read Proteome Discoverer protein tables
#'
#' @inheritParams read_ms_table
#'
#' @param ... Additional arguments passed to [read_ms_table()].
#' @return A `SummarizedExperiment` object (see [read_ms_table()]).
#'
#' @export
#' @examples
#' \dontrun{
#' se <- read_pd("PD_proteins.xlsx")
#' }
read_pd <- function(file, coldata = NULL,
                    sample_pattern = "^Abundance: (F\\d+)",
                    id_col = "Accession", sample_id_col = "sample_id",
                    ...) {
    read_ms_table(file, sample_pattern = sample_pattern, coldata = coldata,
                  id_col = id_col, sample_id_col = sample_id_col, ...)
}

#' Remove library suffixes from SCIEX OS library hits
#'
#' @param x Character vector of library hits.
#'
#' @return A character vector of compound names.
#'
#' @export
#' @examples
#' clean_library_name("L-Serine (HR NIST) [Smart Confirmation]")
clean_library_name <- function(x) {
    x <- sub("\\s*\\[[^]]*\\]$", "", x)
    trimws(sub("\\s*\\([^()]*NIST[^()]*\\)$", "", x))
}

#' Read SCIEX OS (Analytics) results
#'
#' Results are in long format (one row per component and sample). Only
#' quantifier ions are used (qualifiers are other ions of the same
#' components). Library hits are assigned per sample, so each component is
#' annotated with the hit with the highest library score across samples.
#'
#' @param file Path to the SCIEX OS results table (Excel or TSV).
#' @param sample_pattern Regular expression with a capture group to
#'   extract sample IDs from the 'Sample Name' column.
#' @param coldata Optional data frame of sample metadata.
#' @param prefix Prefix of feature IDs.
#' @param sample_id_col Column of `coldata` with sample IDs.
#'
#' @return A `SummarizedExperiment` object (see [read_ms_table()]), with
#'   rowData columns `component`, `mz`, `rt`, `expected_rt`, `adduct`,
#'   `library_score`, and `library_hit`.
#'
#' @export
#' @examples
#' \dontrun{
#' se <- read_sciex("Analytics_pos.xlsx", "met\\.(\\d+)$", prefix = "pos")
#' }
read_sciex <- function(file, sample_pattern, coldata = NULL,
                       prefix = "sciex", sample_id_col = "sample_id") {
    dat <- .read_table(file, na = c("", "N/A", "NA"))
    dat <- dat[dat[["Component Type"]] == "Quantifiers", , drop = FALSE]
    dat$snum <- .extract_ids(dat[["Sample Name"]], sample_pattern)
    comp <- split(dat, dat[["Component Name"]])
    rd <- do.call(rbind, lapply(names(comp), function(k) {
        d <- comp[[k]]
        sc <- suppressWarnings(as.numeric(d[["Library Score"]]))
        data.frame(
            component = k, mz = d[["Precursor Mass"]][1],
            rt = mean(as.numeric(d[["Retention Time"]]), na.rm = TRUE),
            expected_rt = d[["Expected RT"]][1],
            adduct = d[["Adduct / Charge"]][1],
            library_score = if (all(is.na(sc))) NA_real_ else max(sc,
                                                                  na.rm = TRUE),
            library_hit = if (all(is.na(sc))) NA_character_ else
                d[["Library Hit"]][which.max(sc)]
        )
    }))
    rd <- rd[order(rd$mz, rd$rt), ]
    ids <- unique(dat$snum)
    mat <- matrix(NA_real_, nrow(rd), length(ids))
    mat[cbind(match(dat[["Component Name"]], rd$component),
              match(dat$snum, ids))] <- as.numeric(dat$Area)
    .make_ms_se(mat, rd, coldata = coldata, sample_ids = ids,
               feature_ids = sprintf("%s_%04d", prefix, seq_len(nrow(rd))),
               sample_id_col = sample_id_col)
}

#' Map protein groups to genes
#'
#' Maps protein groups (e.g., from DIA-NN) to gene IDs using (i) gene IDs
#' matching `gene_pattern` in a gene column (if given), (ii) UniProt-to-gene
#' conversions for the leading accessions of each group, and (iii) for
#' groups not mapped otherwise, all accessions in the group.
#'
#' @param groups A data frame with protein groups (one per row).
#' @param conv A data frame with columns `uniprot` and `gene`
#'   (UniProt-to-gene conversions, e.g., from PLAZA with
#'   `rplaza::get_id_conversions()`).
#' @param group_col Column with protein group IDs (leading accessions,
#'   separated by `sep`).
#' @param ids_col Optional column with all accessions of each group.
#' @param genes_col Optional column with gene names/IDs.
#' @param gene_pattern Regular expression to extract gene IDs from
#'   `genes_col` (after conversion to upper case).
#' @param sep Separator of accessions.
#'
#' @return A data frame with one row per protein group and gene, with columns:
#'   - `protein_group` (character): protein group ID (from `group_col`).
#'   - `gene` (character): gene ID.
#'   - `source` (character): column used for the mapping (`genes_col`,
#'     `group_col`, or `ids_col`).
#'
#' @export
#' @examples
#' groups <- data.frame(pg = c("P1;P2", "P3"), ids = c("P1;P2", "P3;P4"),
#'     genes = c("AT1G01010", NA))
#' conv <- data.frame(uniprot = "P4", gene = "AT1G01020")
#' map_uniprot_to_genes(groups, conv, group_col = "pg", ids_col = "ids",
#'     genes_col = "genes", gene_pattern = "AT[1-5CM]G\\d{5}")
map_uniprot_to_genes <- function(groups, conv, group_col = "Protein.Group",
                                 ids_col = NULL, genes_col = NULL,
                                 gene_pattern = NULL, sep = ";") {
    groups <- as.data.frame(groups)
    conv <- unique(as.data.frame(conv)[, c("uniprot", "gene")])
    from_acc <- function(col, src, pg) {
        sub <- groups[groups[[group_col]] %in% pg, , drop = FALSE]
        acc <- strsplit(as.character(sub[[col]]), sep, fixed = TRUE)
        df <- data.frame(protein_group = rep(sub[[group_col]], lengths(acc)),
                         uniprot = unlist(acc))
        df <- merge(df, conv, by = "uniprot")
        if (nrow(df) == 0) return(NULL)
        data.frame(protein_group = df$protein_group, gene = df$gene,
                   source = src)
    }
    res <- NULL
    if (!is.null(genes_col) && !is.null(gene_pattern)) {
        g <- regmatches(toupper(groups[[genes_col]]),
                        gregexpr(gene_pattern, toupper(groups[[genes_col]])))
        res <- data.frame(protein_group = rep(groups[[group_col]],
                                              lengths(g)),
                          gene = unlist(g), source = rep(genes_col,
                                                         sum(lengths(g))))
    }
    res <- rbind(res, from_acc(group_col, group_col, groups[[group_col]]))
    if (!is.null(ids_col)) {
        left <- setdiff(groups[[group_col]], res$protein_group)
        res <- rbind(res, from_acc(ids_col, ids_col, left))
    }
    res <- res[!duplicated(res[, c("protein_group", "gene")]), ]
    rownames(res) <- NULL
    .as_df(res)
}
