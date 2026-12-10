INPUT DATA: Cell-cycle phase assignment and knockout impact
===========================================================

Step 1: Perturb-MS (single-cell proteomics)       subfolder input/protein/
----------------------------------------------------------------------------

protein/perturb_SCP_prot_target_min_coreccted_cellFilter_rescued_1017_v1.0.0.csv
   Protein x cell matrix. First column "Protein" (UniProt accession); one
   column per cell; log-scale intensities; missing values as NA.

protein/meta_for_DE_after_cell_filter_960_plus_rescued_1017cells_v1.0.0.csv
   Cell annotation, one row per cell. Columns:
   - samples: cell ID (= column name in the matrix)
   - target_gene: KO target ("NTC" = non-targeting control)
   - rescue_method: "2virus" for rescued cells, "#N/A" otherwise


Step 2: Perturb-seq (scRNA-seq)                   subfolder input/rna/
----------------------------------------------------------------------------

rna/expr_logscaled_rna_13kcell.csv   (1.6 GB)
   Gene x cell matrix, log-normalized (used as is; rna_input = "lognorm" in
   config/identify_RNA.R). First column = gene symbol; one column per cell.

rna/meta_scRNAseq_13863_v1.0.csv
   Cell annotation, one row per cell. Columns:
   - samples: cell ID (= column name in the matrix)
   - target_gene: KO target ("NTC" = non-targeting control)
   - group: sgRNA sub-library, as a "b1_" or "b2_" prefix to the target


Reference files                                   subfolder input/reference/
----------------------------------------------------------------------------

reference/uniprotkb_Human_AND_model_organism_9606_2026_10_01.csv   (step 1)
   UniProtKB export of reviewed human entries (downloaded 2026-10-01 from
   https://www.uniprot.org). The columns "Entry" and "Gene Names (primary)"
   map accessions to gene symbols. A new download works, but its MD5 will
   differ from checksums.md5 because UniProt is updated regularly.

reference/HeLa_cell_cycle_controls.xlsx   (documentation only)
   Published G0/G1, S, and G2/M fractions of untreated asynchronous HeLa
   cells (propidium iodide flow cytometry), with references. It is the
   source of the FACS fractions (facs_ntc) in config/identify_*.R and is not
   read by the code.

The cell-cycle marker lists come from Seurat (cc.genes.updated.2019) and need
no file.


Step 3
------
Step 3 needs no file in input/. It reads the per-cell phase calls written by
steps 1 and 2:
  output/cell_cycle_SCP_v5.0.0/cell_phase_SCP_v5.0.0.csv
  output/cell_cycle_RNA_v5.0.2/cell_phase_RNA_v5.0.2.csv


Expected folder layout
----------------------

input/
  checksums.md5
  protein/
    perturb_SCP_prot_target_min_coreccted_cellFilter_rescued_1017_v1.0.0.csv
    meta_for_DE_after_cell_filter_960_plus_rescued_1017cells_v1.0.0.csv
  rna/
    expr_logscaled_rna_13kcell.csv
    meta_scRNAseq_13863_v1.0.csv
  reference/
    uniprotkb_Human_AND_model_organism_9606_2026_10_01.csv
    HeLa_cell_cycle_controls.xlsx


MD5 checksums of the files used for the manuscript
--------------------------------------------------

Listed in checksums.md5 (this folder). "Rscript run_all.R" checks the files
against it before it starts; you can also run:

  md5sum -c input/checksums.md5
