
#' Example MS data: proteome and metabolome of A. thaliana polyploids
#'
#' Raw abundances of protein groups (DIA-NN) and annotated metabolic
#' features (MS-DIAL; positive and negative ionization modes) of
#' *Arabidopsis thaliana* rosettes from a diploid line (D; not exposed to
#' colchicine) and three independent colchicine-induced tetraploid lines
#' (T1-T3), with three replicates each (ZenoTOF 7600). Zeros indicate
#' missing values. This is a subset of the original data set, which also
#' includes a colchicine-exposed diploid line.
#'
#' @format A `QFeatures` object with 12 samples and three sets:
#' \describe{
#'   \item{protein}{3243 protein groups. rowData: protein_names, genes,
#'     agi (AGI code), symbol, description.}
#'   \item{metab_pos, metab_neg}{Annotated features (positive and negative
#'     modes). rowData: rt (min), mz, metabolite_name, adduct, formula,
#'     ontology (compound class), inchikey, compound_name, annot_level
#'     ('MS1' or 'MS2'), cid (PubChem), kegg, compound_key (compound
#'     identifier used to group features).}
#' }
#' colData columns: sample_id, ploidy ('Diploid', 'Tetraploid'), line
#' (D, T1-T3), group ('Diploid', 'Tetraploid_1' to 'Tetraploid_3'),
#' rep_block (Petri dish).
#'
#' @source PI3 consortium (ArabidopsisMS project). See
#'   `system.file("scripts", "make-data.R", package = "pi3kit")`.
#'
#' @usage data(ms_ath)
#' @examples
#' data(ms_ath)
#' ms_ath
"ms_ath"

#' Example RNA-seq data: transcriptome of A. thaliana polyploids
#'
#' Gene-level counts (3' tag RNA-seq; salmon quantification summarized to
#' genes with tximeta) of *Arabidopsis thaliana* from two genotypes (C and
#' E) at different ploidy levels, including ERCC spike-in controls. The
#' colData column `spike_in` indicates samples with reliable spike-ins.
#'
#' @format A `SummarizedExperiment` object with assay `counts` (genes and
#'   ERCC spike-ins x samples) and colData columns genotype, ploidy,
#'   genotype_ploidy, and spike_in.
#'
#' @source PI3 consortium (TranscriptomicsTraining project; Zenodo record
#'   22938731). See
#'   `system.file("scripts", "make-data.R", package = "pi3kit")`.
#'
#' @usage data(rnaseq_ath)
#' @examples
#' data(rnaseq_ath)
#' rnaseq_ath
"rnaseq_ath"

#' MapMan gene sets for A. thaliana
#'
#' MapMan bins of *A. thaliana* genes (AGI codes) from PLAZA Dicots 5.0,
#' propagated to parent bins, in the format used by enrichment functions
#' (see [run_gsea()] and [run_ora()]). Annotation for this and other
#' species and databases is available in the pi3db data package.
#'
#' @format A list with elements `t2g` (data frame with columns term and
#'   gene) and `t2n` (data frame with columns term and name).
#'
#' @source PLAZA Dicots 5.0, from `pi3db::get_mapman("ath")`. See
#'   `system.file("scripts", "make-data.R", package = "pi3kit")`.
#'
#' @usage data(ath_mapman)
#' @examples
#' data(ath_mapman)
#' head(ath_mapman$t2g)
"ath_mapman"
