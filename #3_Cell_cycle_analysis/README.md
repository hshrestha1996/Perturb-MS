# Cell-cycle phase assignment and knockout impact in Perturb-MS and Perturb-seq

This repository assigns a cell-cycle phase (G1, S or G2/M) to every cell of a
single-cell proteomics CRISPR screen (Perturb-MS) and of the matching scRNA-seq
screen (Perturb-seq), and then asks which knockouts (KOs) change the cell-cycle
distribution, in which direction, and whether RNA and protein agree.

Phases are called from Seurat S and G2/M module scores. Scores are standardized to
non-targeting control (NTC) cells, and two cut-offs are calibrated on NTC cells only
so that their phase fractions match published FACS fractions of asynchronous HeLa
cells. The same rule is then applied to every cell.

## Data availability

The input datasets used in this study are not included in this repository due to their size and data-distribution considerations.
The repository provides the analysis scripts, parameter files, software environment specifications, and documentation describing
the required input files and expected data structure.

Access to the underlying datasets is not provided through this repository. Any potential availability of these data outside the repository
will be subject to applicable data-sharing policies and permissions.

## Folder layout

```
Cell_cycle_analysis/
├── README.md
├── run_all.R                    runs steps 1-3 in order (checks input checksums first)
├── install_packages.R           installs the R packages
├── renv.lock                    exact package versions (renv::restore())
├── Cell_cycle_analysis.Rproj    RStudio project
├── config/                      settings: the only files you need to edit
│   ├── identify_SCP.R           step 1 (protein)
│   ├── identify_RNA.R           step 2 (RNA)
│   └── KO_impact.R              step 3
├── scripts/                     entry points, run in this order
│   ├── 01_cell_cycle_phase_SCP.R
│   ├── 02_cell_cycle_phase_RNA.R
│   └── 03_cell_cycle_KO_impact.R
├── R/                           code shared by steps 1 and 2
│   ├── cell_cycle_identify.R    phase assignment, tests, robustness, KO screen, figures
│   └── marker_coherence_qc.R    marker coherence QC (sourced by cell_cycle_identify.R)
├── input/                       data, not included (see input/readme.txt)
│   ├── protein/                 Perturb-MS matrix and cell annotation
│   ├── rna/                     Perturb-seq matrix (1.6 GB) and cell annotation
│   ├── reference/               UniProt gene mapping, published HeLa FACS fractions
│   └── checksums.md5            MD5 of every input file (checked by run_all.R)
└── output/                      results, written by the scripts (see output/readme.txt)
    ├── cell_cycle_SCP_v5.0.0/
    ├── cell_cycle_RNA_v5.0.2/
    └── cell_cycle_KO_impact_v5.0.0_PanelD_mod/
```

## Quick start

Requirements: R 4.4 (tested with 4.4.0 on Windows 11) and the packages below.

```bash
Rscript install_packages.R
```

```bash
Rscript run_all.R
```

All paths are relative to the repository folder, so the scripts run from any working
directory. Each step can also be run on its own, either with `Rscript` or by opening
the script in RStudio and clicking **Source**:

```bash
Rscript scripts/01_cell_cycle_phase_SCP.R
```

```bash
Rscript scripts/02_cell_cycle_phase_RNA.R
```

```bash
Rscript scripts/03_cell_cycle_KO_impact.R
```

Place the input files as described in [input/readme.txt](input/readme.txt) first.
Step 2 needs the 1.6 GB RNA expression matrix. Without it, `run_all.R` skips step 2,
and step 3 then needs the RNA phase calls from an earlier step-2 run.

For the exact versions of every dependency, use renv instead of `install_packages.R`:

```r
install.packages("renv"); renv::restore()
```

## Pipeline

| Step | Script | Settings | Input | Output | Time* |
|---|---|---|---|---|---|
| 1 | `scripts/01_cell_cycle_phase_SCP.R` | `config/identify_SCP.R` | `input/protein/`, `input/reference/uniprotkb_*.csv` | `output/cell_cycle_SCP_v5.0.0/` | 10–12 min |
| 2 | `scripts/02_cell_cycle_phase_RNA.R` | `config/identify_RNA.R` | `input/rna/` | `output/cell_cycle_RNA_v5.0.2/` | 16–19 min |
| 3 | `scripts/03_cell_cycle_KO_impact.R` | `config/KO_impact.R` | `cell_phase_*.csv` from steps 1 and 2 | `output/cell_cycle_KO_impact_v5.0.0_PanelD_mod/` | 2 min |

\*R uses one core; measured on an Intel Xeon w5-3423 workstation (Windows 11). Step 2 needs about 16 GB of memory (peak 14.3 GB).

Steps 1 and 2 run the same code (`R/cell_cycle_identify.R`) with different settings.
The two settings files differ only in the data type, the input files, the version tag,
`rna_input` and the FACS fractions (S 0.20 / G2M 0.23 for protein, 0.198 / 0.232 for
RNA). Settings that belong to a single section (held-out validation, KO screen, the
add-on figures) are at the top of that section in the code.

### Steps 1 and 2: phase assignment (`R/cell_cycle_identify.R`)

1. **Load data.** Protein: UniProt accession to gene symbol (duplicates: keep the
   accession with the most quantified cells), keep proteins quantified in ≥ 75% of
   cells, impute missing values with each cell's minimum. RNA: log-normalized values
   used as supplied.
2. **Markers.** Seurat `cc.genes.updated.2019` (alias errors POLR1B → RPA2 and
   MRPL36 → BRIP1 corrected) plus 7 S and 6 G2/M markers, filtered by a coherence QC
   on non-imputed data (`R/marker_coherence_qc.R`): leave-one-out correlation with the
   other markers of the same phase > 0.10, above abundance-matched random sets (BH FDR
   < 0.05), and above the correlation with the other phase.
3. **Module scores.** `Seurat::CellCycleScoring` / `AddModuleScore` (protein: 18
   control features, 15 bins; RNA: 100 and 24, the Seurat defaults).
4. **Phase calls.** Scores are z-scored to NTC cells. Cells with max(zS, zG2M) ≤ t are
   G1; the others are G2/M if zG2M − zS > b and S otherwise. t and b are set on NTC
   cells so their fractions equal the FACS fractions (G1 57%, S 20%, G2/M 23%). The
   default Seurat rule is kept for comparison.
5. **UBE2L3 vs NTC.** Two-sided Wilcoxon tests on the scores (threshold-free) and
   Fisher's exact test on phase counts; bootstrap 95% CIs (2,000 resamples, cut-offs
   re-calibrated in each).
6. **Robustness.** FACS G1 fraction shifted by ±5 and ±10 points, 20 control-feature
   seeds, detection depth, Seurat rule.
7. **Held-out validation** (protein only). APC/C substrates, replication-dependent
   histones and proteins degraded at S-phase entry, none of them used for scoring,
   compared with 1,000 abundance-matched random protein sets.
8. **KO screen.** Every KO with ≥ 5 cells vs NTC: total variation distance (TVD)
   between phase fractions, 10,000 within-plate label permutations, BH FDR, and 200
   pseudo-KOs drawn from NTC as a negative control.

### Step 3: KO impact across modalities (`scripts/03_cell_cycle_KO_impact.R`)

Each KO is compared with all other KO cells (NTC as a sensitivity analysis). KO cells
are re-drawn 20,000 times from the KO and reference cells of the same plate (protein)
or sample (RNA), which removes plate and batch effects. Statistics: impact (TVD), G1/S
index (log2 odds ratio of G1 to S cells), combined impact z across modalities
(Stouffer), RNA–protein concordance of the change in G1 fraction (10,000 KO-label
permutations), replication across the two sgRNA sub-libraries (RNA), and a weighted
change (Cohen's w).

## Outputs

Each output folder holds figures as PDF and 600-dpi PNG, a `_sourcedata_*.csv` file
for every plotted panel, `_caption.txt` and `methods_draft_*.txt` files with the
numbers filled in, and `sessionInfo_*.txt`. The per-cell phase calls are in
`cell_cycle_<SCP|RNA>_<version>/cell_phase_<tag>.csv`. See
[output/readme.txt](output/readme.txt) for every file.

Each step prints a short summary (cells and features used, markers kept, calibrated
cut-offs, test results, and the number of KOs below the FDR cut-off). Warnings that
packages were built under a newer R 4.4.x, and Seurat's "Data is of class matrix.
Coercing to dgCMatrix.", do not affect the results.

## Reproducibility

This code was reorganised from the original analysis scripts without changing the analysis.
All random steps use fixed seeds. The reorganised implementation was internally benchmarked
against the original scripts (run unchanged apart from their file paths) using the study datasets:

- `cell_phase_SCP_v5.0.0.csv` and `cell_phase_RNA_v5.0.2.csv` are byte-identical to
  the per-cell files produced before the reorganisation.
- All output files match the original scripts' output: every CSV, TXT, and PNG byte
  for byte, and every PDF apart from its embedded creation date.

These comparisons establish consistency between the reorganised implementation and the
original analysis workflow.

Notes for comparing runs:

- CSV and TXT files written on Windows end lines with CRLF; on Linux and macOS R
  writes LF. Compare them ignoring line endings, e.g. `diff --strip-trailing-cr`.
- PDFs always differ in their creation date. cairo stores it in a compressed object
  stream, so compare rendered pages or decompressed content, not raw bytes.
- Other versions of Seurat (`AddModuleScore`) or of R's random number generator can
  change module scores and therefore phase calls. `renv.lock` records the versions
  used here.
- KO labels in Fig 3a and Fig 4 are placed by ggrepel, which stops searching after
  0.5 s; on a different computer a few labels may sit in slightly different places.
