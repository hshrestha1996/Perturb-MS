INPUT DATA: Abundance-scale comparison of single-cell proteome and transcriptome
===============================================================================

Required files
--------------

1. proteome_ntc.csv                                   (--prot)
   Perturb-MS single-cell proteomics of the non-targeting control (NTC)
   cells. First column "Protein" (UniProt accession; an isoform suffix is
   removed by the script); one column per NTC cell; log2 intensity; empty or
   NaN = not quantified.

2. RNA_ntc.csv.xz                                     (--rna)
   Perturb-seq scRNA-seq of the NTC cells. First column = gene symbol; one
   column per NTC cell; log2(x + 1) normalized expression. The file is the
   CSV compressed with xz, and pandas reads it directly. A plain .csv or a
   .csv.gz file also works (pass it with --rna).

3. uniprot_to_gene.csv                                (--gene-map)
   UniProt accession to gene symbol. Columns: protein, gene.


Provenance files (not read by the script; subfolder metadata/)
--------------------------------------------------------------

metadata/meta_for_DE_after_cell_filter_960_plus_rescued_1017cells_v1.0.0.csv
metadata/meta_scRNAseq_13863_v1.1.csv
   Cell annotation of the full Perturb-MS and Perturb-seq data sets. Files 1
   and 2 are the columns of the full matrices whose cells have
   target_gene == "NTC" in these tables:

   proteome_ntc = proteome.loc[:, proteome.columns.isin(prot_meta[prot_meta.target_gene == "NTC"].index)]
   RNA_ntc      = RNA.loc[:, RNA.columns.isin(rna_meta[rna_meta.target_gene == "NTC"].index)]


Expected folder layout
----------------------

input/
  proteome_ntc.csv
  RNA_ntc.csv.xz
  uniprot_to_gene.csv
  metadata/                       (optional; provenance only)


MD5 checksums of the files used for the manuscript
--------------------------------------------------

022733a82aceda7f7feca94864607562  proteome_ntc.csv
517c46eed8abd91f95b247e6a151bdce  RNA_ntc.csv.xz
23635400d448dfd9c83c0d6c4fcfd7d1  RNA_ntc.csv (after "xz -dk RNA_ntc.csv.xz")
0c015be21c58bdfb5da85a3bde223887  uniprot_to_gene.csv
3f930deb610b1345487066ff5153a539  metadata/meta_for_DE_after_cell_filter_960_plus_rescued_1017cells_v1.0.0.csv
c0f15dc0e3145a414a74b0cd3c14edb8  metadata/meta_scRNAseq_13863_v1.1.csv
