OUTPUT: Perturb-MS vs Perturb-seq concordance on the logFC_z scale
==================================================================

This folder is filled when you run the scripts, with the input files in
place (see input/readme.txt):

  Rscript scripts/01_scProtein_scRNA_v2.3.0.R     (approximately 3 min)
  Rscript scripts/02_lollipop_MS_vs_seq.R         (run after script 01)

Both scripts write to output/MS_vs_seq_correlation_v2.3.0/ (COR_OUTDIR in
config.R). Use --config my_config.R --outdir output/my_run to try other
settings without overwriting a run. Tables are CSV or TSV; figures are PDF.


MS_vs_seq_correlation_v2.3.0/
-----------------------------
Correlation_MS_vs_seq_stats.csv          per KO: Pearson r and p, Spearman rho
Correlation_MS_vs_seq_perKO.pdf          per-KO density scatter grid, protein
                                         vs RNA logFC_z
Correlation_perKO_rbarv2.pdf             bar chart of r per KO
Per_KO_MS_seq_concordance_lollipop*.pdf  per-KO lollipop plots (script 02)

COG_stratified/
  COG_correlation_statsv2.csv            r per KO x COG class (BH adjusted)
  COG_correlation_summary_byCategory.csv per-class summary across KOs
  COG_heatmap_category_key*.csv          category keys for the heatmaps
  COG_correlation_allKO_gridv2.pdf       bar grid, all KOs
  COG_correlation_heatmap*.pdf           KO x COG heatmaps (all KOs; grouped
                                         subset set by COG_GROUPED_HEATMAP_KO)
  COG_correlation_meanByCategory.pdf     mean r per class

COG_stratified/per_KO/
  COG_corr_<KO>.pdf                      one COG bar chart per KO
                                         (COG_PERKO = TRUE)

COG_stratified/function_dependence/
  FunctionDependence_KOxClass_excess_r.csv  excess r over random gene sets
  FunctionDependence_byClass.csv            per-class test (BH q)
  FunctionDependence_globalTest.tsv         global heterogeneity test
  FunctionDependence_perKO_sharedPattern.csv  leave-one-KO-out shared pattern
  FunctionDependence_panelA/B/C_*.pdf, FunctionDependence_mainFigure.pdf

extensions_v2.3.0/
  00_KO_classes/           KO_class_assignment.csv; r by perturbed-gene class
  01_strength/             KO_strength_and_residual_r.csv; r vs perturbation
                           strength; strength-corrected residual r
  02_decomposition/        decomposition_perKO.csv, proteinOnly_direction_perKO.csv;
                           concordant, opposite, protein-only, and RNA-only
                           changes per KO
  03_on_target/            onTarget_perKO.csv; on-target knockout check
  04_KO_similarity/        KOpair_similarity.csv; KO x KO similarity per
                           modality (Mantel test, dendrograms, heatmap)
  05_module_preservation/  module_membership.csv, module_preservation_stats.csv,
                           module_overlap_jaccard.csv, module_eigengenes_perKO.csv,
                           group_coherence_prot_vs_rna.csv; module preservation
                           (Zsummary), overlap, eigengenes, group coherence
  06_gene_level/           perGene_r_acrossKOs.csv; per-gene RNA-protein r
                           across KOs
  07_substrates/           proteinOnly_features_allKO.csv; expected substrates
                           and top discordant features
  08_specificity_noise/    KO_specificity.csv; KO specificity of the
                           concordance (noise ceiling if splithalf_z_wide.csv
                           is supplied)
  09_summary/              KO_summary_table.csv, key_stats.tsv (headline
                           statistics), KO dashboard, BOX1/BOX2 assembled
                           panels


Notes
-----
- ggrepel stops its label search after 0.5 s, so label positions in crowded
  plots (for example in 05_module_preservation/) can vary between runs and
  computers. Points, axes, and statistics do not change.
- ggplot2 4.x prints warnings about the deprecated geom_errorbarh() and about
  vectorized element_text() colours; they do not affect the results.
