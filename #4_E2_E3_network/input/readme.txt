INPUT DATA: E2 -> E3 -> substrate network analysis
==================================================

Study data
----------

1. perturb_SCP_1017_allKO_75MV_limma_ttest_v2.0.0_wide.csv   steps 1-10
   Single-KO Perturb-MS (single-cell proteomics of CRISPR KOs): limma
   statistics of each KO vs non-targeting control (NTC) cells. First column
   = UniProt accession. Layout: see "DE table layout" below.

2. scRNA_limma_correct_log2FC_WIDE_75MV_rmENSG_v1.0.0_formatted.csv
                                                              step 6, Part 10
   Perturb-seq (scRNA-seq of the same CRISPR KOs): limma statistics of each
   KO vs NTC. First column = gene symbol. Same layout as file 1
   (scripts/format_perturbseq_table.py shows how the columns were renamed).
   Set RNA_DE_FILE: null in the parameter file to skip this evidence.

3. merged_DE_double_KO.csv                                    step 7
   Double-KO Perturb-MS: limma statistics per "<KO>_double" comparison vs
   NTC. First column = UniProt accession. Same layout as file 1.
   Set DKO_DE_FILE: null in the parameter file to skip this evidence.

4. Protein_annotation.csv                                     step 1
   UniProt accession to gene symbol and protein description. Columns:
   protein, gene, description. E3 ligases are proteins whose description
   contains "E3" as a word.

5. Bulk_Hela_proteome_SP19_norm_sta_v1.0.1.xlsx               Part 9, optional
   Bulk HeLa Perturb-MS (triplicates). Read only when USE_BULK: true (it was
   false for the manuscript analysis). Columns used: "Accession" and, per KO,
   "Comp<N>_Log2Fold(<KO>/NTC)", "Comp<N>_p-value", and "Comp<N>_FDR".


Public reference files (STRING v12.0, Homo sapiens)
---------------------------------------------------

6. 9606.protein.links.detailed.v12.0.txt                      step 2
   STRING protein-protein links with combined score (870 MB).

7. 9606.protein.info.v12.0.txt                                step 2
   STRING protein ID to preferred gene name.

Download both into input/ and check their MD5 with:

  python scripts/download_string.py --all

Source: https://string-db.org (version 12.0; Szklarczyk et al., Nucleic
Acids Res. 51, D638-D646, 2023). The optional aliases file
9606.protein.aliases.v12.0.txt rescues proteins whose gene symbol is not a
STRING name; it was not used for the manuscript analysis.


DE table layout (files 1-3)
---------------------------

The first column holds the row identifier. Each KO has seven columns, named
"<statistic>__DE_limma_with_NA_<KO>_vs_NTC", for example
"log2FC__DE_limma_with_NA_ATG3_vs_NTC":

  N_valid_NTC, N_valid_<KO>   number of NTC / KO cells in which the feature
                              was quantified
  Mean_NTC, Mean_<KO>         mean abundance (expression) in NTC / KO cells
  log2FC                      log2 fold change, KO vs NTC
  P.Value                     limma P-value
  FDR                         Benjamini-Hochberg adjusted P-value

KO names ending in "_homolog" or "_ND" refer to the gene without the suffix
(for example, UBE2W_ND is the UBE2W KO).


Expected folder layout
----------------------

input/
  perturb_SCP_1017_allKO_75MV_limma_ttest_v2.0.0_wide.csv
  scRNA_limma_correct_log2FC_WIDE_75MV_rmENSG_v1.0.0_formatted.csv
  merged_DE_double_KO.csv
  Protein_annotation.csv
  Bulk_Hela_proteome_SP19_norm_sta_v1.0.1.xlsx      (optional)
  9606.protein.links.detailed.v12.0.txt
  9606.protein.info.v12.0.txt


MD5 checksums of the files used for the manuscript
--------------------------------------------------
(run_manifest.json in each run folder also records the size and MD5 of every
input the run read.)

0364a3479ead8c96c8eb1fcd60b8bf20  perturb_SCP_1017_allKO_75MV_limma_ttest_v2.0.0_wide.csv
7f9abac7b60ab3f82ce72339b7b6e348  scRNA_limma_correct_log2FC_WIDE_75MV_rmENSG_v1.0.0_formatted.csv
9e7bc916e1f5cfe15f68fbfcbd7c4030  merged_DE_double_KO.csv
5c5d13e54bb91edd9a9df01f6b906bd5  Protein_annotation.csv
90f70d9cb68544a39cddf3ae53e5d53b  Bulk_Hela_proteome_SP19_norm_sta_v1.0.1.xlsx
f88de149fc6d7c11c7b9319668c3f62a  9606.protein.links.detailed.v12.0.txt
8be60606c43cfca37de883131425ca9e  9606.protein.info.v12.0.txt
