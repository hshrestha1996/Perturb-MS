OUTPUT: Cell-cycle phase assignment and knockout impact
=======================================================

This folder is filled when you run the pipeline, with the input files in
place (see input/readme.txt):

  Rscript run_all.R                            steps 1, 2, and 3 in order
  Rscript scripts/01_cell_cycle_phase_SCP.R    -> output/cell_cycle_SCP_v5.0.0/
  Rscript scripts/02_cell_cycle_phase_RNA.R    -> output/cell_cycle_RNA_v5.0.2/
  Rscript scripts/03_cell_cycle_KO_impact.R    -> output/cell_cycle_KO_impact_v5.0.0_PanelD_mod/

Step 3 reads the per-cell phase calls of steps 1 and 2, so run those first.
The folder names come from version_tag in config/*.R; change the tag when you
change a setting so that earlier results are not overwritten.

Every output folder holds:
  - figures as PDF and 600-dpi PNG (same base name)
  - a *_sourcedata_*.csv file for every plotted panel
  - *_caption.txt (draft figure legends) and methods_draft_*.txt (draft
    methods text), with the numbers of the run filled in
  - sessionInfo_*.txt (R and package versions)

"<tag>" below is SCP_v5.0.0 (step 1) or RNA_v5.0.2 (step 2).


Steps 1 and 2: phase assignment
cell_cycle_SCP_v5.0.0/ (protein) and cell_cycle_RNA_v5.0.2/ (RNA)
-----------------------------------------------------------------

cell_phase_<tag>.csv
    per-cell phase call (Phase: G1, S, or G2M), NTC-standardized scores
    (s.score, g2m.score), Seurat-rule call, raw module scores, and features
    detected. Step 3 reads this file.
cc_markers_used.csv
    final S and G2/M marker lists after the coherence QC
Table_phase_fractions_<tag>.csv
    phase fractions per group and the calibrated cut-offs
Fig1_phase_assignment_<tag>, Figv2_phase_assignment_<tag>
    score plane with the decision rule, NTC and UBE2L3 cells, phase
    fractions, and score tests (two layouts); *_stats.csv holds the test
    results and *_sourcedata_bootstrap.csv the bootstrap draws
Fig2_heldout_validation_SCP_v5.0.0, FigS3_progression_SCP_v5.0.0
    held-out protein validation (protein only)
Fig3_KO_screen_<tag>, FigS4_KO_screen_QC_<tag>, TableS6_KO_screen_<tag>.csv
    every KO vs NTC (phase composition and score shift), with the pseudo-KO
    negative control
FigS1_marker_QC_<tag>, TableS1_marker_QC_<tag>.csv
    marker coherence QC
FigS2_robustness_<tag>, TableS2-TableS5_*_<tag>.csv
    robustness: FACS gating, control-feature seeds, detection depth, and the
    Seurat rule vs this approach


Step 3: KO impact across RNA and protein
cell_cycle_KO_impact_v5.0.0_PanelD_mod/
-----------------------------------------------------------------

Fig4_KO_cell_cycle_impact_*
    KO impact across RNA and protein (panels a-e); *_dRefMinusKO shows
    panel d as reference minus KO
Fig4a_*
    add-on panels: global change per KO (Cohen's w and total variation
    distance), top KOs in the protein data
Fig4d_RNA_vs_protein_G1_RefMinusKO_*
    add-on panel: change in G1 fraction, RNA vs protein
FigS5_KO_impact_QC_*
    reference check, NTC sensitivity, and test calibration
FigS6_KO_composition_all_*
    phase composition of every KO
TableS7_KO_impact_by_modality_and_reference.csv
    impact and G1/S index per KO, modality, and reference group
TableS7_KO_impact_combined.csv
    combined impact across modalities
TableS7_KO_impact_RNA_sublibraries.csv
    replication across the two sgRNA sub-libraries (RNA)
TableS7_KO_global_change_weighted_and_any.csv
    global change statistics per KO
methods_draft_KO_impact.txt, sessionInfo_KO_impact.txt


Notes for comparing runs
------------------------
- All random steps use fixed seeds. Other versions of Seurat or of R's random
  number generator can change module scores and phase calls; renv.lock
  records the versions used for the manuscript.
- CSV and TXT files written on Windows end lines with CRLF; on Linux and
  macOS, R writes LF.
- PDFs always differ in their embedded creation date.
- KO labels placed by ggrepel (Fig 3a and Fig 4) may sit in slightly
  different places on another computer.
