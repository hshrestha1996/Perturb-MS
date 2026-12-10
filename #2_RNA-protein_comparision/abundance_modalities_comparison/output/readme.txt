OUTPUT: Abundance-scale comparison of single-cell proteome and transcriptome
===========================================================================

This folder is filled when you run the analysis, with the input files in
place (see input/readme.txt):

  python scripts/modalities_comparison.py          (approximately 5 min)

or by running notebooks/modalities_comparison.ipynb. Use --outdir <folder> to
write elsewhere and --steps to run selected steps (cv, cellcor, ksweep,
sdstab). Figures use Arial with editable text in PDF and SVG.


Step    File                                        Content
------  ------------------------------------------  ---------------------------------
cv      cv_per_gene_NTC.csv                         CV (%) per gene, RNA and protein
cv      cv_NTC.pdf, cv_NTC.svg                      ECDF of CV per modality; protein
                                                    vs RNA CV per gene
cellcor cell_cell_reproducibility_NTC.csv           cells, cell pairs, median and IQR
                                                    of pairwise Pearson r
cellcor reproducibility_NTC.pdf                     distribution of pairwise r;
                                                    per-cell median r
ksweep  split_half_r_vs_k_Protein.csv,              mean split-half r and 2.5-97.5%
        split_half_r_vs_k_RNA.csv                   range per number of cells (k)
ksweep  sd_vs_k_Protein.csv, sd_vs_k_RNA.csv        mean gene-wise SD and 2.5-97.5%
                                                    range per k
ksweep  reproducibility_vs_cells_NTC.png            split-half r and SD vs number of
                                                    cells
sdstab  sd_stability_genewise_Protein.csv,          SD, % of final value, and CV of
        sd_stability_genewise_RNA.csv,              the estimate per k (gene-wise
        sd_stability_samplewise_Protein.csv,        and sample-wise)
        sd_stability_samplewise_RNA.csv
sdstab  sd_stability_gene_and_sample_wise_NTC.pdf   SD stability, gene-wise and
                                                    sample-wise

The script also prints a short summary of each step (numbers of cells and
shared genes, median CV, median pairwise r, and cells needed for a stable
profile).
