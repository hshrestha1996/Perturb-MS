OUTPUT: Pepcode assignment
==========================

The results are not included in this repository because the study is not yet
published. This folder is filled when you run the scripts (run them from the
repository root, with the input files in place; see input/readme.txt):

  python scripts/01_detect_carryover_barcodes.py   -> output/01_carryover_detection/
  python scripts/02_pepcode_assignment.py          -> output/02_pepcode_assignment/
  python scripts/03_parameter_sweep.py             -> output/03_parameter_sweep/
  python scripts/04_ko_validation.py               -> output/04_ko_validation/

Script 04 reads the assignment table written by script 02, so run 02 first.
Each script writes a tables/ folder (CSV) and a figures/ folder (PNG/PDF).
Output folders are set under "output:" in params/pipeline_params.yaml.


01_carryover_detection/   (provenance of input/problematic_barcode.csv)
---------------------------------------------------------------------------
tables/problematic_barcode.csv          barcodes flagged as carry-over-prone
                                        (detected in >= 3 consecutive
                                        injection pairs); should equal
                                        input/problematic_barcode.csv
tables/consecutive_detection_counts.csv per barcode: ID, has_consecutive_runs,
                                        n_consecutive_pairs
figures/carryover_barcode_traces.pdf    intensity of the flagged barcodes
                                        along the injection order


02_pepcode_assignment/   (main pipeline)
----------------------------------------
run_summary.json   intensity cut-off, barcode and sample counts, assignment
                   and KO-class counts, all parameters, and Python/package
                   versions

tables/ (one file per step; matrices = barcodes x samples)
  step1_barcode_log2.csv              log2 barcode intensities
  step2_barcode_log2_qc.csv           after carry-over cleanup and the
                                      intensity cut-off
  step3_modality_tests.csv            per barcode: dip test statistic and P,
                                      Ashman's D, bimodality calls
  step3_bimodal_peak_separation.csv   bimodal barcodes: peak means, SDs, and
                                      separation (log2)
  step3_barcode_null_model.csv        per barcode: model (unimodal/bimodal),
                                      fitted mean, fitted SD, clipped SD
  step4_barcode_zscore.csv            z-scaled barcode matrix
  step5_barcode_zscore_assigned.csv   final z matrix after noise and delta-z
                                      filtering
  step5_perturbation_assignment.csv   per sample: assigned KO gene(s) and
                                      assignment class (no KO, 1 KO, 2 KO,
                                      > 2 KO)
  step5_assignment_summary.csv        number of samples per assignment class
  step6_ko_gene_classes.csv           per sample: perturbations, KO genes,
                                      KO class (single, double, NTC only,
                                      multi, unassigned)
  step6_barcode_vs_ko_class.csv       cross-table of barcode class vs KO class

figures/ (named by step)
  step1_*, step2a_*, step2b_*, step2c_*   barcodes per cell, detections per
                                          plate, intensity histogram with the
                                          cut-off
  step3_*                                 density (KDE) plots and Gaussian
                                          fits of unimodal, bimodal, and
                                          rescued barcodes; SD before and
                                          after clipping; peak separation
  step5_*                                 assignment categories, barcodes per
                                          cell, detections per plate after
                                          assignment
  step6_barcode_class_vs_ko_class.png     barcode class vs KO class


03_parameter_sweep/   (supplementary: threshold sensitivity)
-------------------------------------------------------------
tables/parameter_sweep_counts.csv     samples per class (noKO, 1KO, 2KO,
                                      >2KO) for each noise and delta-z
                                      threshold
figures/parameter_sweep_heatmap.png   the same counts as heatmaps


04_ko_validation/   (target-protein depletion in single-KO samples)
-------------------------------------------------------------------
tables/single_KO_samples_target_abundance.csv  per single-KO sample: target
                                               gene, accession, target
                                               abundance, proteome mean and
                                               SD, NTC mean
tables/E2_Log2FC_target_vs_KO_nofilteration.csv  per target gene: log2FC of
                                               the target protein vs the NTC
                                               mean, all single-KO samples
tables/E2_Log2FC_target_vs_KO_filtered.csv     the same, only samples whose
                                               target lies below the sample's
                                               proteome mean
tables/replicates_per_target_gene_filtered.csv samples per target gene after
                                               filtering
figures/target_KO_log2FC.png                   bar chart of target log2FC per
                                               gene (filtered samples)
figures/target_KO_replicates.png               bar chart of samples per target
                                               gene (filtered samples)
figures/target_vs_proteome_mean.png            pie chart: share of single-KO
                                               samples whose target lies below
                                               or above the proteome mean
