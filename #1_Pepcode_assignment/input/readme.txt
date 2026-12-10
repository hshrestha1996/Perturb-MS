INPUT DATA: Pepcode assignment
==============================

Required files
--------------

1. barcode_intensity_median_normalized.csv          used by scripts 01, 02, 03
   Median-normalized intensities of the peptide barcodes.
   - Rows: barcodes. First column "ID"; barcode IDs end in "AR" (other rows
     are ignored).
   - Columns: one per single-cell sample.
   - Empty value = not detected.
   This file is the barcode rows of raw/proteindf_raw_mediannormalizedv2.csv,
   copied unchanged by scripts/00_extract_barcode_input.py.

2. barcode_matrix_peptide.csv                       used by scripts 01, 02, 03
   Barcode annotation. The first column is the row ID; the next four columns
   are used: EG.PrecursorId, Barcode_Num, Target_gene, and PG.Genes.
   Target_gene is "b1_<GENE>" or "b2_<GENE>" (two barcodes per gene), or
   "NTC" for non-targeting controls.

3. Perturb_MS_SCP_meta_v0.1.1.csv                   used by scripts 01, 02
   Sample sheet, one row per sample. Columns used:
   - Samples_ori (second column): the sample column name in files 1 and 4.
   - LC/MS_analyze_order: global injection order (unique across plates).
   - Plates: plate number.

4. problematic_barcode.csv                          used by script 02
   Carry-over-prone barcodes that are removed before QC. Only the first
   column (barcode ID) is used. scripts/01_detect_carryover_barcodes.py
   regenerates this file.

5. uniprotkb_Human_AND_reviewed_true_AND_m_2026_02_09_gene_to_Accession.csv
                                                    used by script 04
   Gene symbol to UniProt accession, columns "Gene" and "Accession". Made
   from a UniProtKB export of reviewed human entries (downloaded 2026-02-09).


Large tables (subfolder raw/)
-----------------------------

6. raw/proteindf_raw_mediannormalizedv2.csv         used by script 00 only
   Full median-normalized protein table, including the barcode rows.
   First column "ID" (protein or barcode); one column per sample.

7. raw/Platecorrected_proteindatav4.csv             used by script 04 only
   Plate-corrected proteome. One row per sample (first column = sample name)
   and one column per UniProt accession. Sample names use "." in place of
   "[", "]", "-", and spaces.


Expected folder layout
----------------------

input/
  barcode_intensity_median_normalized.csv
  barcode_matrix_peptide.csv
  Perturb_MS_SCP_meta_v0.1.1.csv
  problematic_barcode.csv
  uniprotkb_Human_AND_reviewed_true_AND_m_2026_02_09_gene_to_Accession.csv
  raw/
    proteindf_raw_mediannormalizedv2.csv
    Platecorrected_proteindatav4.csv


MD5 checksums of the files used for the manuscript
--------------------------------------------------

077f4372d9d7cc23e206e7fdadcbe3f6  barcode_intensity_median_normalized.csv
3e4ab56483256b223298077f5f053552  barcode_matrix_peptide.csv
d2d3b471d78e82f08b6550d696ec5fda  Perturb_MS_SCP_meta_v0.1.1.csv
2da1dfea7779f07d6b3b442e43587900  problematic_barcode.csv
434c811b33a39825ae75ab681388a93f  uniprotkb_Human_AND_reviewed_true_AND_m_2026_02_09_gene_to_Accession.csv
c406a7bb6504bc909ed53e208a52f481  raw/proteindf_raw_mediannormalizedv2.csv
b5cc5fa5c99836adbe947b371c889fc8  raw/Platecorrected_proteindatav4.csv
