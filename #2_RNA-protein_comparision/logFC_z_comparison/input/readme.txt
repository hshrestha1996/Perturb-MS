INPUT DATA: Perturb-MS vs Perturb-seq concordance on the logFC_z scale
======================================================================

Required files
--------------

1. shared_genes_z_delta_zwide_v1.0.1.csv
   Matched protein and RNA responses to each knockout (KO), one row per gene.
   Columns: protein_accession, gene, then for each KO:
     RNA_z_<KO>       Perturb-seq log2 fold change vs NTC, z-scored (logFC_z)
     Protein_z_<KO>   Perturb-MS logFC_z
     Delta_z_<KO>     Protein_z - RNA_z
   Genes are already matched between the two modalities; missing values are
   allowed. The script checks that Delta_z equals Protein_z - RNA_z.

2. COG_categories.csv
   eggNOG-style functional annotation. Columns: Gene, COG_category (one or
   more single-letter COG codes, e.g., "EPT"), and Description.


Optional files (subfolder optional/)
------------------------------------
None of these were used for the manuscript analysis. When a file is placed in
input/optional/, the matching section of scripts/01_scProtein_scRNA_v2.3.0.R
uses it; when it is absent, the section falls back to a default or is
skipped.

optional/KO_function_classes.csv     columns: KO, class
    Used in 00 (KO classes). Without it: KO_CLASS_LIST in config.R.
optional/KO_strength.csv             columns: KO + any numeric strength
                                     measures (e.g., energy distance, number
                                     of DE genes, knockout efficiency)
    Used in 01 (concordance vs perturbation strength). Without it: strength
    is computed from the logFC_z values.
optional/CORUM_complexes.csv         columns: complex, gene
    Used in 05 (module annotation, group coherence) and 06 (complex plot).
    Without it: COG classes only; complex plot skipped.
optional/protein_half_life.csv       columns: gene, half_life
    Used in 06 (per-gene r by half-life quintile). Without it: plot skipped.
optional/splithalf_z_wide.csv        columns: gene, Protein_zA_<KO>,
                                     Protein_zB_<KO>, RNA_zA_<KO>,
                                     RNA_zB_<KO>
    Used in 08 (noise ceiling, Spearman-Brown corrected). Without it: noise
    ceiling skipped. To build it, split the cells of each KO (and the NTC
    cells) into two random halves per modality, recompute logFC_z for each
    half, and save one column per half and KO.


Expected folder layout
----------------------

input/
  shared_genes_z_delta_zwide_v1.0.1.csv
  COG_categories.csv
  optional/                        (optional files, see above)


MD5 checksums of the files used for the manuscript
--------------------------------------------------

b31120d7c0d19d75f96dc740550ce111  shared_genes_z_delta_zwide_v1.0.1.csv
1b1f6cfef1de14bb5495949028f6d535  COG_categories.csv
