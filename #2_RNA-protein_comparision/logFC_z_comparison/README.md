# Perturb-MS vs Perturb-seq concordance on the logFC_z scale

This analysis compares the response of the proteome (Perturb-MS, single-cell
proteomics) and the transcriptome (Perturb-seq, scRNA-seq) to the same gene
knockouts (KOs). For each KO, the per-gene log2 fold change versus NTC cells,
z-scored (logFC_z), was correlated between protein and RNA. We then asked whether
the concordance depends on gene function (COG class), on perturbation strength, on
the perturbed-gene class, and on gene modules that co-vary across KOs.

## Data availability

The input datasets used in this study are not included in this repository due to their size and data-distribution considerations.
The repository provides the analysis scripts, parameter files, software environment specifications, and documentation describing
the required input files and expected data structure.

Access to the underlying datasets is not provided through this repository. Any potential availability of these data outside the repository
will be subject to applicable data-sharing policies and permissions.

## Folder layout

```
logFC_z_comparison/
├── config.R                       all paths and parameters (edit here)
├── install_packages.R             installs the required R packages
├── scripts/
│   ├── 01_scProtein_scRNA_v2.3.0.R    main analysis (parts 1-5)
│   └── 02_lollipop_MS_vs_seq.R        per-KO lollipop plots (run after 01)
├── input/                         not included (see input/readme.txt)
│   ├── shared_genes_z_delta_zwide_v1.0.1.csv  matched protein/RNA logFC_z table
│   ├── COG_categories.csv                     gene -> COG functional category
│   └── optional/                              optional extra inputs
└── output/
    └── MS_vs_seq_correlation_v2.3.0/          results (see output/readme.txt)
```

## Input

| File | Content |
|---|---|
| `shared_genes_z_delta_zwide_v1.0.1.csv` | Genes x KOs. Columns: `protein_accession`, `gene`, then per KO `RNA_z_<KO>`, `Protein_z_<KO>`, and `Delta_z_<KO>` (= Protein_z − RNA_z). Genes are already matched between modalities; missing values are allowed. |
| `COG_categories.csv` | `Gene`, `COG_category` (one or more single-letter COG codes, e.g., `EPT`), `Description` |

The script checks that `Delta_z` equals `Protein_z − RNA_z`. Optional inputs (KO
classes, external strength measures, CORUM complexes, protein half-lives, and
split-half z-scores) are described in [input/readme.txt](input/readme.txt); none was
used for the manuscript analysis.

## Quick start

Place the input files as described in [input/readme.txt](input/readme.txt), then run:

```bash
Rscript install_packages.R                     # once
Rscript scripts/01_scProtein_scRNA_v2.3.0.R     # approximately 3 min
Rscript scripts/02_lollipop_MS_vs_seq.R
```

The scripts locate `config.R` and the `input/` and `output/` folders themselves, so
they can be called from any folder. In RStudio, open a script and click **Source**.

To try other settings without overwriting earlier results, copy `config.R`,
edit the copy, and pass both a config and an output folder:

```bash
Rscript scripts/01_scProtein_scRNA_v2.3.0.R --config my_config.R --outdir output/my_run
Rscript scripts/02_lollipop_MS_vs_seq.R     --config my_config.R --outdir output/my_run
```

## Parameters (`config.R`)

| Part | Parameter | Default | Meaning |
|---|---|---|---|
| 2 | `COR_MIN_N` | 10 | minimum paired genes to score a KO |
| 2 | `COR_CAP` | 12 | axis clamp for display only (statistics use unclamped values) |
| 2 | `COR_NCOL`, `PD_ADJUST` | 4, 0.5 | facet columns; point-density smoothing |
| 3 | `COG_MIN_N` | 10 | minimum paired genes per KO x COG class |
| 3 | `COG_SINGLE_ONLY` | FALSE | FALSE = multi-letter codes count in each letter; TRUE = drop them |
| 3 | `COG_PERKO` | TRUE | also write one bar chart per KO |
| 3 | `COG_HEATMAP_KO` | NULL (all) | KOs in the KO x COG heatmap |
| 3 | `COG_GROUPED_HEATMAP_KO` | CCAR1, ATXN3, UBE2L3 | KOs in the grouped heatmap |
| 4 | `FD_NPERM`, `FD_SEED` | 2000, 1 | gene-label permutations; seed |
| 4 | `FD_MIN_KO`, `FD_ALPHA` | 10, 0.05 | class scored in ≥ 10 KOs; BH q threshold |
| 5 | `EXT_Z_THR`, `EXT_Z_FLAT` | 2, 1 | \|z\| to call a change; \|z\| below which the other modality is "flat" |
| 5 | `EXT_NPERM`, `EXT_SEED` | 1000, 1 | permutations for KO-level tests; seed |
| 5 | `EXT_MIN_KO` | 10 | minimum KOs for a per-gene r |
| 5 | `KO_CLASS_LIST` | 10 classes | perturbed-gene classes (E2 subfamilies, E3, DUB, ...) |
| 5 | `EXT_STRENGTH_PRIMARY` | "auto" | strength metric for the residual r |
| 5 | `MOD_*` | see file | module detection and preservation (2,000 top-variance genes, 200 permutations) |
| 5 | `SUBSTRATE_LIST`, `SHOWCASE_KO` | see file | expected substrates and KOs in the showcase plot |
| lollipop | `LOLLIPOP_SIG_P` | 0.05 | p threshold for colouring |

## Method

1. **Input and formatting.** The wide table was split into protein and RNA KO x gene
   matrices; duplicated gene symbols were averaged.
2. **Per-KO correlation.** Pearson r (with p value) and Spearman ρ between protein and
   RNA logFC_z over all paired genes, for each KO with ≥ 10 paired genes.
3. **COG-stratified correlation.** The same correlation within each KO x COG class
   with ≥ 10 genes (Benjamini–Hochberg adjusted), shown as per-KO bar charts,
   heatmaps, and a per-class summary across KOs.
4. **Function-dependence summary.** For each KO and COG class, the excess r over the
   expectation for random gene sets of the same size was tested against a
   gene-label permutation null (2,000 permutations; per-class BH q, a global
   heterogeneity test, the share of within-KO variance explained by class, and a
   leave-one-KO-out test of whether the class pattern is shared across KOs).
5. **Extensions.** (00) concordance by perturbed-gene class; (01) concordance versus
   perturbation strength and strength-corrected residual r; (02) decomposition of
   each KO's response into concordant, opposite, protein-only, and RNA-only changes;
   (03) on-target knockout check; (04) KO x KO similarity in each modality (Mantel
   test, class recovery, dendrograms); (05) protein–RNA gene-module preservation
   (WGCNA-style Zsummary), module overlap, eigengenes, and group coherence;
   (06) per-gene RNA–protein r across KOs; (07) expected substrates and top
   discordant features; (08) KO specificity of the concordance; and (09) per-KO
   summary table, dashboard, and assembled panels.

## Outputs

All files are written to `output/MS_vs_seq_correlation_v2.3.0/`:

| Folder | Content |
|---|---|
| `./` | `Correlation_MS_vs_seq_stats.csv` (per-KO r, p, ρ), per-KO density scatter grid, r bar chart, and lollipop plots (script 02) |
| `COG_stratified/` | KO x COG statistics (`COG_correlation_statsv2.csv`), all-KO bar grid, heatmaps, per-class summary, category keys |
| `COG_stratified/per_KO/` | one COG bar chart per KO |
| `COG_stratified/function_dependence/` | per-class excess r, global test, shared-pattern test, panels A–C, and the assembled figure |
| `extensions_v2.3.0/00_KO_classes/` … `09_summary/` | one folder per extension; `09_summary/key_stats.tsv` collects the headline statistics |

See [output/readme.txt](output/readme.txt) for every file. Script 01 also prints a
short summary of each part (input size, paired and annotated genes, and the main test
results).

ggplot2 4.x prints warnings about the deprecated `geom_errorbarh()` and about
vectorised `element_text()` colours (KO labels coloured by class); they do not
affect the results.

### Reproducibility

This code was refactored from the original single-file script without changing the analysis.
The refactored scripts were internally benchmarked against the original script using the study
datasets. All tables (CSV and TSV) were regenerated byte for byte,
and all other files were identical (PDFs compared apart from their creation date),
except four PDFs (`Zsummary_vs_size`, `density_ref_vs_test`, and
`group_coherence_scatter` in `05_module_preservation/`, and
`09_summary/BOX2_module_preservation`). These differ only in the placement of a few
overlapping text labels. ggrepel stops its label search after 0.5 s by default, so
label positions in crowded plots vary between runs and computers; points, axes, and
statistics are identical. Rerunning the original, unmodified script showed the same
behaviour.

These comparisons establish consistency between the refactored implementation and the original
analysis workflow.
