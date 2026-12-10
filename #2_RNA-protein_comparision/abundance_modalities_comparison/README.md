# Abundance-scale comparison of single-cell proteome and transcriptome

This analysis compares single-cell proteomics (SCP) and scRNA-seq measurements of
non-targeting control (NTC) cells on the abundance scale. We restricted both
modalities to the same genes and asked four questions: (i) how variable each gene
is across cells, (ii) how similar two cells are to each other, (iii) how many cells
give a reproducible average profile, and (iv) how many cells give a stable estimate
of the SD.

## Data availability

The input datasets used in this study are not included in this repository due to their size and data-distribution considerations.
The repository provides the analysis scripts, parameter files, software environment specifications, and documentation describing
the required input files and expected data structure.

Access to the underlying datasets is not provided through this repository. Any potential availability of these data outside the repository
will be subject to applicable data-sharing policies and permissions.

## Folder layout

```
abundance_modalities_comparison/
├── scripts/modalities_comparison.py    analysis (command-line script, all steps)
├── notebooks/modalities_comparison.ipynb  step-by-step walkthrough (outputs cleared)
├── requirements.txt                    Python packages (versions used for the manuscript)
├── input/                              not included (see input/readme.txt)
│   ├── proteome_ntc.csv                UniProt accession x NTC cells, log2 intensity
│   ├── RNA_ntc.csv.xz                  gene x NTC cells, log2(x + 1) normalised expression
│   ├── uniprot_to_gene.csv             UniProt accession -> gene symbol (columns: protein, gene)
│   └── metadata/                       cell metadata used to select the NTC cells (see below)
└── output/                             results (see output/readme.txt)
```

## Quick start

Place the input files as described in [input/readme.txt](input/readme.txt), then run:

```bash
pip install -r requirements.txt
python scripts/modalities_comparison.py
```

The full run takes approximately 5 min on a laptop, most of it in the `ksweep` and
`sdstab` steps (1,000 random draws per point). Paths default to `input/` and
`output/` next to the script, so the script can be called from any folder.

Common options (`python scripts/modalities_comparison.py --help` lists all):

```bash
# write to a separate folder instead of overwriting output/
python scripts/modalities_comparison.py --outdir output_test

# run selected steps only (cv, cellcor, ksweep, sdstab)
python scripts/modalities_comparison.py --steps cv cellcor

# other filters or fewer random draws (quick test)
python scripts/modalities_comparison.py --prot-min-detect 0.7 --rna-min-detect 0.1 --n-repeat 100 --outdir output_test
```

| Option | Default | Meaning |
|---|---|---|
| `--prot`, `--rna`, `--gene-map` | files in `input/` | input matrices and the accession-to-gene table |
| `--outdir` | `output/` | output folder (created if missing) |
| `--prot-min-detect` | 0.50 | keep proteins quantified in ≥ 50% of cells |
| `--rna-min-detect` | 0.05 | keep genes with expression > 0 in ≥ 5% of cells |
| `--prot-min-pairs` | 100 | minimum genes quantified in both cells for a protein cell–cell r |
| `--n-repeat` | 1000 | random draws per number of cells (`ksweep`, `sdstab`) |
| `--seed` | 0 | random seed; each random step restarts from it |
| `--steps` | all | any of `cv cellcor ksweep sdstab` |

The grids of cell numbers (*k*) are defined at the top of the script (`K_PROT`,
`K_RNA`, `K_SD_PROT`, `K_SD_RNA`, and `K_STEPS`).

## Method

1. **Harmonisation (`load_data`).** Protein accessions (isoform suffix removed) were
   mapped to gene symbols; when several proteins mapped to one gene, the most often
   quantified protein was kept. Proteins quantified in ≥ 50% of cells and genes
   detected in ≥ 5% of cells were retained, and both matrices were restricted to
   the shared genes.
2. **CV per gene (`cv`).** CV = SD / mean × 100 on the linear scale (protein: 2^x over
   quantified cells; RNA: 2^x − 1). Protein and RNA CVs of the same gene were
   compared with a Wilcoxon signed-rank test.
3. **Cell-to-cell reproducibility (`cellcor`).** Pearson r between every pair of NTC
   cells across the shared genes (log scale; protein r on pairwise-complete genes,
   ≥ 100 genes per pair). Per cell, the median r to all other cells was reported.
4. **Reproducibility vs number of cells (`ksweep`).** Split-half r: two
   non-overlapping sets of *k* cells were averaged per gene and correlated. SD vs
   *k*: gene-wise SD across *k* random cells, averaged over genes. Each *k* was
   repeated 1,000 times (mean and 2.5–97.5% range).
5. **SD stability (`sdstab`).** Gene-wise SD (SD of each gene across *k* cells,
   averaged over genes) and sample-wise SD (*k* cells averaged into one
   pseudo-sample, SD across genes), each expressed as % of its value at the largest
   *k*. Stability of the estimate = CV of the SD across the 1,000 draws, shown where
   draws are independent (*k* ≤ n/2).

## Outputs

| Step | File | Content |
|---|---|---|
| cv | `cv_per_gene_NTC.csv` | CV (%) per gene, RNA and protein |
| cv | `cv_NTC.pdf`, `cv_NTC.svg` | ECDF of CV per modality; protein vs RNA CV per gene |
| cellcor | `cell_cell_reproducibility_NTC.csv` | cells, cell pairs, median and IQR of pairwise r |
| cellcor | `reproducibility_NTC.pdf` | distribution of pairwise r; per-cell median r |
| ksweep | `split_half_r_vs_k_{Protein,RNA}.csv` | mean split-half r and 2.5–97.5% range per *k* |
| ksweep | `sd_vs_k_{Protein,RNA}.csv` | mean gene-wise SD and 2.5–97.5% range per *k* |
| ksweep | `reproducibility_vs_cells_NTC.png` | split-half r and SD vs number of cells |
| sdstab | `sd_stability_{gene,sample}wise_{Protein,RNA}.csv` | SD, % of final value, and CV of the estimate per *k* |
| sdstab | `sd_stability_gene_and_sample_wise_NTC.pdf` | SD stability, gene-wise and sample-wise |

The script also prints a short summary of each step (numbers of cells and shared
genes, median CV, median pairwise r, and cells needed for a stable profile).

### Reproducibility

This code was refactored from the original analysis notebook without changing the analysis.
The refactored implementation was internally benchmarked against the original notebook using
the study datasets. All tables and figures were regenerated identically: CSV files byte for
byte, PDFs apart from their creation date, the SVG apart from its date and random element IDs,
and the PNG pixel for pixel. Two cosmetic details differ in a fresh run, because the original
notebook applied the Arial font settings partway through its run; a fresh run uses Arial
throughout, and all numbers are unchanged.

These comparisons establish consistency between the refactored implementation and the original
analysis workflow.
