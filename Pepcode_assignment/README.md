# Pepcode assignment

Peptide-barcode (pepcode) QC and perturbation assignment for single-cell Perturb-MS.

Each cell carries peptide barcodes that identify its CRISPR perturbation(s). This pipeline
takes the barcode intensities measured by DIA-MS in single-cell samples from multiple plates.
It removes carry-over and low-intensity signals, models each barcode's signal distribution,
z-scales the barcodes, and assigns each cell its knocked-out gene(s). An optional validation
step checks that target proteins are depleted in single-KO cells relative to NTC cells.

## Data availability

The input datasets used in this study are not included in this repository due to their size and data-distribution considerations.
The repository provides the analysis scripts, parameter files, software environment specifications, and documentation describing
the required input files and expected data structure.

Access to the underlying datasets is not provided through this repository. Any potential availability of these data outside the repository
will be subject to applicable data-sharing policies and permissions.

## Repository layout

```
Pepcode_assignment/
├── README.md
├── environment.yml / requirements.txt   pinned software versions
├── params/
│   └── pipeline_params.yaml             all thresholds and file paths
├── input/                               input data, not included (see input/readme.txt)
├── scripts/
│   ├── 00_extract_barcode_input.py      optional: barcode rows from the full protein table
│   ├── 01_detect_carryover_barcodes.py  provenance: regenerates input/problematic_barcode.csv
│   ├── 02_pepcode_assignment.py         main pipeline
│   ├── 03_parameter_sweep.py            supplementary: threshold sensitivity
│   ├── 04_ko_validation.py              validation: target-protein depletion
│   └── pepcode/                         shared code (QC, null model, assignment, plots)
└── output/                              one folder per script: tables/, figures/ (see output/readme.txt)
```

## Installation

```bash
conda env create -f environment.yml
```

```bash
conda activate pepcode
```

Or, with Python 3.12: `pip install -r requirements.txt`. The Gaussian-mixture fits depend on the
scikit-learn version, so keep the pinned versions to reproduce the results exactly.

## Usage

Place the input files as described in `input/readme.txt`, then run from the repository root:

```bash
python scripts/02_pepcode_assignment.py
```

```bash
python scripts/03_parameter_sweep.py
```

```bash
python scripts/04_ko_validation.py
```

Optional provenance steps:

```bash
python scripts/00_extract_barcode_input.py
```

```bash
python scripts/01_detect_carryover_barcodes.py
```

Script 00 needs `input/raw/proteindf_raw_mediannormalizedv2.csv`. Script 04 needs
`input/raw/Platecorrected_proteindatav4.csv` and the output of script 02. Every script accepts
`--params <file>` to use another parameter file; script 02 also accepts `--no-figures`.

## Method

Parameters are in `params/pipeline_params.yaml`.

**1. Log2 transformation.** Median-normalized barcode intensities are log2-transformed.

**2. Barcode QC.**
- (a) Barcodes prone to carry-over between consecutive injections (`input/problematic_barcode.csv`)
  are removed (see *Provenance notes*).
- (b) Within each plate, samples are ordered by injection. In every run of consecutive detections
  of a barcode only the maximum is kept, and then only the 5 strongest signals per barcode per plate.
- (c) Values below the 10th percentile of all remaining barcode values are removed.

**3. Per-barcode null model.** Barcodes with at least 4 detections are tested for bimodality with
Hartigan's dip test and Ashman's D (2-component Gaussian mixture). A barcode is unimodal if
dip P > 0.95, or if it is bimodal by neither test (dip P < 0.05; D > 3). Bimodal barcodes whose two
peaks are less than 3 log2 apart are treated as unimodal. Unimodal barcodes are fitted with one
Gaussian, and bimodal barcodes with two, keeping the high-abundance peak. The fitted SD is clipped to
[0.5, 1].

**4. z-scaling.** z = (log2 value − barcode mean) / clipped barcode SD.

**5. Perturbation assignment.** For each sample, signals with z < −2 are removed. The remaining
signals are compared with a reference: the strongest signal of the strongest gene with two
barcodes, or the strongest signal if no gene has two. Signals more than 2 z below the reference
are removed, and the sample is classified by the number of surviving genes (no KO, 1 KO, 2 KO,
> 2 KO).

**6. KO-gene classes.** Barcode targets are converted to KO genes; NTC barcodes are not counted
as KO genes. For example, a sample with a gene barcode and an NTC barcode is a single KO.

**Supplementary: parameter sweep.** Category counts over noise and Δz thresholds from −3 to −0.5.

**Validation: target depletion.** This step uses samples with one barcode target. In each, the
target protein's abundance is compared with its mean across NTC samples (log2FC = target − NTC
mean), and the values are averaged per gene. Unquantified target proteins are set to 0. Results
are given for all single-KO samples, and for samples whose target lies below that sample's
proteome mean.

## Outputs

Each script writes `output/<script folder>/tables/` (CSV) and `figures/` (PNG/PDF). The main
table is `02_pepcode_assignment/tables/step5_perturbation_assignment.csv` (sample → KO gene(s)
and assignment class). `output/readme.txt` describes every file.

## Reproducibility

This code was refactored from the original analysis notebook without changing the analysis.
The refactored implementation was internally benchmarked against the original notebook using the study datasets:

- Every intermediate table of steps 1–5 is exactly equal to the notebook's (`DataFrame.equals`).
  The z-score tables and the assignment table are byte-identical to the files the notebook wrote.
- All figures that the notebook saved are pixel-identical.
- `input/problematic_barcode.csv` and both `E2_Log2FC_*.csv` tables are regenerated byte-for-byte.

These comparisons establish consistency between the refactored implementation and the original analysis workflow.
