# RNA–protein comparison: single-cell proteomics vs scRNA-seq

Code for two comparisons of single-cell proteomics (Perturb-MS) and single-cell RNA
sequencing (Perturb-seq) measured for the same gene knockouts (KOs), mostly
ubiquitin-pathway genes (E2 enzymes, E3 ligases, deubiquitinases, and proteasome
regulators).

| Analysis | Question | Language | Folder |
|---|---|---|---|
| **Abundance scale** | In non-targeting control (NTC) cells, how variable and how reproducible is each modality, and how many cells give a stable profile? | Python | [`abundance_modalities_comparison/`](abundance_modalities_comparison/) |
| **logFC_z scale** | Do protein and RNA respond the same way to each knockout, and does the concordance depend on gene function, perturbation strength, and gene modules? | R | [`logFC_z_comparison/`](logFC_z_comparison/) |

The two analyses are independent; each folder has its own README with the method and
parameters.

## Data availability

The input datasets used in this study are not included in this repository due to their size and data-distribution considerations.
The repository provides the analysis scripts, parameter files, software environment specifications, and documentation describing
the required input files and expected data structure (`input/readme.txt` and `output/readme.txt` in each analysis folder).

Access to the underlying datasets is not provided through this repository. Any potential availability of these data outside the repository
will be subject to applicable data-sharing policies and permissions.

## Repository layout

```
RNA-protein_comparision/
├── abundance_modalities_comparison/
│   ├── scripts/        modalities_comparison.py (command-line analysis)
│   ├── notebooks/      step-by-step notebook (outputs cleared)
│   ├── input/          NTC protein and RNA matrices, gene map (not included; see input/readme.txt)
│   └── output/         CSV tables and figures (see output/readme.txt)
└── logFC_z_comparison/
    ├── config.R        all paths and parameters
    ├── scripts/        01_scProtein_scRNA_v2.3.0.R, 02_lollipop_MS_vs_seq.R
    ├── input/          matched protein/RNA logFC_z table, COG annotation (not included; see input/readme.txt)
    └── output/         MS_vs_seq_correlation_v2.3.0/ (see output/readme.txt)
```

Every folder follows the same rule: `input/` is read, `output/` is written, and
nothing else is touched. Running a script with default settings overwrites earlier
results in `output/`; use `--outdir` to write elsewhere.

## Quick start

Place the input files as described in each `input/readme.txt`, then run:

**Abundance scale (Python; tested with 3.12.7)**

```bash
cd abundance_modalities_comparison
pip install -r requirements.txt
python scripts/modalities_comparison.py            # approximately 5 min
```

**logFC_z scale (R; tested with 4.4.0)**

```bash
cd logFC_z_comparison
Rscript install_packages.R                          # once
Rscript scripts/01_scProtein_scRNA_v2.3.0.R          # approximately 3 min
Rscript scripts/02_lollipop_MS_vs_seq.R
```

## Reproducibility

The code was refactored from the original notebook and R script without changing the
analysis. Both analyses were internally benchmarked against the original outputs, file by
file, using the study datasets:

- **Abundance scale:** all output files identical (tables byte for byte, figures
  apart from embedded dates and random SVG IDs).
- **logFC_z scale:** all tables byte for byte. A few label-heavy PDFs differ only in
  the placement of overlapping ggrepel labels, which is time-limited and varies
  between runs.

These comparisons establish consistency between the refactored implementation and the
original analysis workflow. Software versions are listed in
`abundance_modalities_comparison/requirements.txt` and `logFC_z_comparison/install_packages.R`.

