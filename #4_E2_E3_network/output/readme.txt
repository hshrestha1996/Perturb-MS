OUTPUT: E2 -> E3 -> substrate network analysis
==============================================

This folder is filled when you run the pipeline from the repository root,
with the input files in place (see input/readme.txt):

  python scripts/run_network_analysis.py

The full run takes about 7 min on a desktop computer. Each run writes one
folder:

  output/<OUT_ROOT>/<YYYY-MM-DD>_STRING<score>_<settings-id>/

OUT_ROOT is set in params/network_params.yaml (results_PPI150v7.0.1 for the
manuscript analysis). The settings ID is a short hash of every analysis
setting, so runs with different settings never overwrite each other. Use
--output-dir <folder> to write elsewhere. On Windows, keep the path short:
the longest output file adds about 120 characters to it.

Tables are CSV (large long-format tables are .csv.gz). Figures are PDF with
editable text. Network node IDs are "<KO>:<gene>".


Files in the run folder
-----------------------
run_manifest.json   settings, settings ID, input sizes and MD5s, counts,
                    run times, and Python/package versions
outputs_index.csv   every file written, with a description and, for tables,
                    the numbers of rows and columns


01_proteomics_QC/
  KO_list.csv                        KOs analysed: gene symbol, DUB flag,
                                     numbers of KO and NTC cells
  protein_annotation_used.csv        every quantified protein: gene symbol,
                                     description, E3 flag, exogenous flag
  proteomics_single_KO_long.csv.gz   one row per protein and KO: signed
                                     -log10 P, log2FC, P, FDR, fraction of
                                     cells quantified, flags
  QC_knockdown_protein.csv           each KO gene's own protein in its own KO
  QC_positive_controls.csv           known accumulating proteins per KO (raw
                                     statistics)
  QC_exogenous_proteins.csv          reporter, Cas9, and selection marker in
                                     every KO (never called as hits)

02_STRING/
  STRING_protein_mapping.csv              protein -> STRING name, and how it
                                          was matched
  STRING_edges_KO_E3_partners.csv.gz      every STRING edge (combined score
                                          >= cut-off) touching a KO gene or
                                          an E3; the network uses only these
  STRING_edges_between_KO_and_E3_genes.csv  edges joining two KO/E3 genes
  E3_STRING_degree.csv                    share of detected proteins each E3
                                          is linked to

03_layer1_E2_to_E3/
  E3_hits.csv                        layer 1: E3 ligases higher in the KO
  E3_hit_counts_vs_chance.csv        E3 hits per KO at several P cut-offs,
                                     with the chance expectation
  E3_signed_log10P_matrix.csv        all quantified E3s x KOs, signed
                                     -log10(P)
  fig_E3_hubs.pdf                    E3 hits per KO (hub panels)

04_layer2_E2_to_substrate/
  substrate_hits.csv                 layer 2: non-E3 proteins higher in the KO
  substrate_hit_counts_vs_chance.csv hits per KO at several cut-offs, with the
                                     chance expectation
  substrate_summary_by_KO.csv        hits per KO, with or without a STRING
                                     link to the KO, top hits
  substrate_hits_recurrence.csv      number of KOs in which each protein is a
                                     hit
  DUB_substrate_hits.csv             DUB KOs: proteins lower in the KO
  fig_substrate_hubs.pdf, fig_DUB_substrate_hubs.pdf   hub panels

05_layer3_network/
  network_substrates.csv             layer 3: substrate hits linked (STRING)
                                     to the KO and/or its E3 hits; E3 links,
                                     home E3, ranks
  fig_network_{rings,E3mediated,tree}_{allKOs,UBE2L3}.pdf
                                     network views: KO -> E3 ring ->
                                     substrate ring; E3-mediated links only;
                                     tree. All KOs, and the UBE2L3 KO

06_evidence_PerturbSeq/   (evidence 1: is the change also seen in the RNA?)
  QC_knockdown_RNA.csv               each KO gene's own RNA in its own KO
  PerturbSeq_long_proteome_genes.csv.gz  Perturb-seq statistics for every
                                     proteome gene in every KO
  E3_hits_RNA.csv, substrate_hits_RNA.csv, network_substrates_RNA.csv,
  DUB_substrate_hits_RNA.csv         hit tables + Perturb-seq call
  RNA_call_summary.csv               nodes per Perturb-seq call and layer
  fig_*_RNA.pdf, fig_network_*.pdf   hub panels and network views with the
                                     Perturb-seq ring (green = RNA not
                                     changed, red = RNA changed like the
                                     protein)

07_evidence_doubleKO/   (evidence 2: does the change repeat in the double-KO
                         screen?)
  doubleKO_comparisons.csv           double-KO comparison used for each KO:
                                     availability, cells, knockdown
  doubleKO_long_single_KO_proteins.csv.gz  double-KO statistics for every
                                     single-KO protein
  E3_hits_evidence.csv, substrate_hits_evidence.csv,
  network_substrates_evidence.csv, DUB_substrate_hits_evidence.csv
                                     hit tables + all evidence + number of
                                     lines of evidence
  evidence_summary.csv               nodes per evidence level and layer
  fig_*_evidence.pdf, fig_network_*.pdf  node size = lines of evidence
                                     (*_noRing.pdf: without the RNA ring)

08_final_tables/
  candidate_chains.csv               every KO -> E3 -> substrate chain with
                                     the evidence for both nodes, ranked
                                     (main candidate list)
  network_nodes.csv, network_edges.csv   Cytoscape node and edge tables
  KO_summary.csv                     one row per KO: knockdown, hits vs
                                     chance, network size, evidence

A_audit/
  audit_UBE2L3.csv                   UBE2L3 KO network checked against the
                                     raw DE files

09_combined_evidence_PPI/   (STRING support added as a line of evidence)
  E3_hits_combined_evidence.csv, substrate_hits_combined_evidence.csv,
  network_substrates_combined_evidence.csv,
  DUB_substrate_hits_combined_evidence.csv   hit tables with 4 lines of
                                     evidence (single-KO MS, PPI, Perturb-seq,
                                     double-KO MS)
  candidate_chains_combined_evidence.csv     ranked chains
  evidence_lines_summary.csv, evidence_levels_summary.csv   node counts
  fig_*_combined_evidence.pdf, fig_network_*.pdf   figures (nodes with
                                     single-KO MS + PPI)
  (With USE_BULK: true, the folder is 09_combined_evidence_bulk_PPI/ and bulk
  Perturb-MS is a fifth line of evidence.)

10_RNA_filtered_network/   (Perturb-seq as a filter: keep nodes whose RNA did
                            not change like the protein)
  E3_hits_RNA_filtered.csv, substrate_hits_RNA_filtered.csv,
  network_substrates_RNA_filtered.csv, DUB_substrate_hits_RNA_filtered.csv
                                     nodes that pass the filter; network
                                     rebuilt from them
  eliminated_nodes.csv               every removed node, with its RNA
                                     statistics and the reason
  RNA_filter_summary.csv, evidence_levels_RNA_filtered.csv,
  per_KO_before_after_RNA_filter.csv counts before and after the filter
  candidate_chains_RNA_filtered.csv  ranked chains after the filter
  network_nodes_RNA_filtered.csv, network_edges_RNA_filtered.csv
                                     Cytoscape tables
  fig_*_RNA_filtered.pdf, fig_network_*.pdf   figures


Opening a network in Cytoscape
------------------------------
File > Import > Network from File: network_edges.csv (source = "source",
target = "target", interaction = "interaction"). Then import
network_nodes.csv keyed on "node_id". Filter on "KO" to show one network.
