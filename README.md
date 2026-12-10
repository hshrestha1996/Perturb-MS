# Perturb-MS analysis code

Analysis code for single-cell Perturb-MS (single-cell proteomics of CRISPR knockouts) and its comparison with
Perturb-seq (scRNA-seq of the same knockouts).

| Folder | Analysis | Language |
|---|---|---|
| [`Pepcode_assignment/`](Pepcode_assignment/) | Peptide-barcode (pepcode) QC and perturbation assignment for each cell | Python |
| [`RNA-protein_comparision/`](RNA-protein_comparision/) | RNA–protein comparison on the abundance scale (NTC cells) and the logFC_z scale (knockout responses) | Python, R |
| [`Cell_cycle_analysis/`](Cell_cycle_analysis/) | Cell-cycle phase assignment and knockout impact in Perturb-MS and Perturb-seq | R |
| [`E2_E3_network/`](E2_E3_network/) | E2 → E3 → substrate networks of ubiquitin-system knockouts, with Perturb-seq, double-KO, and STRING evidence | Python |

Each folder is self-contained, with its own README (method, parameters, and usage) and software requirements.
In every analysis folder, `input/readme.txt` describes the required input files and `output/readme.txt` the
files the code writes.

## Data availability

The input datasets used in this study are not included in this repository due to their size and data-distribution considerations.
The repository provides the analysis scripts, parameter files, software environment specifications, and documentation describing
the required input files and expected data structure.

Access to the underlying datasets is not provided through this repository. Any potential availability of these data outside the repository
will be subject to applicable data-sharing policies and permissions.
