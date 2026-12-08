# Example MS data: proteome and metabolome of A. thaliana polyploids

Raw abundances of protein groups (DIA-NN) and annotated metabolic
features (MS-DIAL; positive and negative ionization modes) of
*Arabidopsis thaliana* rosettes from a diploid line (D; not exposed to
colchicine) and three independent colchicine-induced tetraploid lines
(T1-T3), with three replicates each (ZenoTOF 7600). Zeros indicate
missing values. This is a subset of the original data set, which also
includes a colchicine-exposed diploid line.

## Usage

``` r
data(ms_ath)
```

## Format

A `QFeatures` object with 12 samples and three sets:

- protein:

  3243 protein groups. rowData: protein_names, genes, agi (AGI code),
  symbol, description.

- metab_pos, metab_neg:

  Annotated features (positive and negative modes). rowData: rt (min),
  mz, metabolite_name, adduct, formula, ontology (compound class),
  inchikey, compound_name, annot_level ('MS1' or 'MS2'), cid (PubChem),
  kegg, compound_key (compound identifier used to group features).

colData columns: sample_id, ploidy ('Diploid', 'Tetraploid'), line (D,
T1-T3), group ('Diploid', 'Tetraploid_1' to 'Tetraploid_3'), rep_block
(Petri dish).

## Source

PI3 consortium (ArabidopsisMS project). See
`system.file("scripts", "make-data.R", package = "pi3kit")`.

## Examples

``` r
data(ms_ath)
ms_ath
#> An instance of class QFeatures (type: bulk) with 3 sets:
#> 
#>  [1] protein: SummarizedExperiment with 3243 rows and 12 columns 
#>  [2] metab_pos: SummarizedExperiment with 10463 rows and 12 columns 
#>  [3] metab_neg: SummarizedExperiment with 7567 rows and 12 columns 
```
