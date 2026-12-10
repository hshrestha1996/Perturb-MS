# E2 → E3 → substrate network analysis

Network analysis of ubiquitin-system knockouts (KOs) from single-cell Perturb-MS.

Losing an E2 conjugating enzyme should stabilize proteins whose ubiquitination depends on it, either directly
or through an E3 ligase it works with. For each CRISPR KO of an E2 conjugating enzyme or another
ubiquitin-system gene, this pipeline builds a three-layer network from single-cell proteomics:

> **KO (E2)** → **E3 ligases** that change in the KO → **candidate substrates** that accumulate in the KO and
> that STRING links to the KO gene or to one of those E3s.

Each E3 and substrate is then weighed by independent evidence: Perturb-seq (is the change also seen in the
RNA? If not, it is more likely post-translational), a double-KO Perturb-MS screen (does the change repeat in
an independent KO?), and STRING support (PPI). Finally, Perturb-seq is used as a filter, and the networks are
rebuilt from the nodes the RNA data support.

## Data availability

The input datasets used in this study are not included in this repository due to their size and data-distribution considerations.
The repository provides the analysis scripts, parameter files, software environment specifications, and documentation describing
the required input files and expected data structure. The public STRING files are downloaded with `scripts/download_string.py`.

Access to the underlying datasets is not provided through this repository. Any potential availability of these data outside the repository
will be subject to applicable data-sharing policies and permissions.

## Repository layout

```
E2_E3_network/
├── README.md
├── environment.yml / requirements.txt   pinned software versions
├── params/
│   └── network_params.yaml              every analysis setting and input file name
├── input/                               input data, not included (see input/readme.txt)
├── scripts/
│   ├── run_network_analysis.py          main pipeline, steps 1–10
│   ├── download_string.py               fetches the STRING v12 files into input/
│   ├── format_perturbseq_table.py       provenance: how the Perturb-seq input table was formatted
│   └── e2e3net/                         shared code
│       ├── settings.py                  parameter file, settings ID, run manifest
│       ├── outputs.py                   writing tables and figures, outputs_index.csv
│       ├── de_tables.py                 reading the limma DE tables, gene symbols
│       ├── string_db.py                 STRING mapping and edges
│       ├── network.py                   hit calling, network, candidate chains, Cytoscape tables
│       ├── evidence.py                  Perturb-seq, double-KO, bulk, and PPI evidence; RNA filter
│       ├── plotting.py                  hub panels and network views
│       └── pipeline.py                  steps 1–10 in order
└── output/                              one folder per run (see output/readme.txt)
```

## Installation

```bash
conda env create -f environment.yml
```

```bash
conda activate e2e3net
```

Or, with Python 3.12: `pip install -r requirements.txt`.

## Usage

Place the study input files as described in `input/readme.txt`. Then, from the repository root, download the
STRING files (the script checks their MD5 against the files used for the manuscript) and run the pipeline:

```bash
python scripts/download_string.py --all
```

```bash
python scripts/run_network_analysis.py
```

The full run takes about 7 min on a desktop computer. All settings are in `params/network_params.yaml`; use
`--params <file>` for another parameter file and `--output-dir <folder>` to write elsewhere. Each run writes
into `<output_dir>/<OUT_ROOT>/<YYYY-MM-DD>_STRING<score>_<settings-id>/`, where the settings ID is a short hash
of every analysis setting. Runs with different settings therefore never overwrite each other. Each run folder
holds `run_manifest.json` (settings, input checksums, Python and package versions) and `outputs_index.csv`
(every file written, with a description and, for tables, the numbers of rows and columns).

On Windows, keep the repository (and any `--output-dir`) in a short folder path: the longest output file adds
about 120 characters to it, and Windows limits paths to 260 characters unless long paths are enabled.

## Method

All parameters are in `params/network_params.yaml`; the values below were used for the manuscript.

**Conventions.** Signed significance = −log10(P) × sign(log2FC); positive values are higher in the KO than in
the non-targeting control (NTC). "Higher in KO" is the expected direction for substrates of an E2 or E3, and
"lower in KO" for deubiquitinase (DUB) KOs. KO names ending in `_homolog` or `_ND` refer to the gene without
the suffix (e.g., `UBE2W_ND` is the UBE2W KO).

**Step 1. Single-KO Perturb-MS.** Limma statistics of each KO vs NTC are read for every quantified protein.
Gene symbols come from `Protein_annotation.csv`. E3 ligases are proteins whose description contains "E3" as
a word. Exogenous proteins (mNeonGreen reporter, Cas9, and the puromycin-resistance protein) are kept in the
tables but never called as hits. QC checks the KO protein in its own KO and two positive controls of the ATG3
KO (SQSTM1 and GABARAPL2, expected to accumulate).

**Step 2. STRING.** Proteins are mapped to STRING v12.0 (*Homo sapiens*) by gene symbol. Only edges with a
combined score ≥ 150 that touch a KO gene or an E3 are kept; these are the only links the network uses.

**Step 3. Layer 1, E2 → E3.** E3 hits are E3s higher in the KO with P < 0.5. This cut-off is exploratory,
because many E3s per KO pass it by chance; `E3_hit_counts_vs_chance.csv` gives the chance expectation for each
cut-off.

**Step 4. Layer 2, E2 → substrate.** Candidate substrates are non-E3 proteins higher in the KO with
P < 0.05, log2FC ≥ 0.2, and quantification in ≥ 50% of the KO cells. The KO protein is excluded from the hits
of its own KO. For the five DUB KOs (ATXN3, OTUB1, UCHL3, UCHL5, and USP14), proteins lower in the KO are
reported separately.

**Step 5. Layer 3, network.** For each KO, substrate hits linked by STRING to the KO gene, to at least one of
its E3 hits, or to both are kept. Each substrate's strongest-linked E3 (its home E3) sets its position in
three views: rings, E3-mediated, and tree.

**Step 6. Evidence 1, Perturb-seq.** For every E3 and substrate hit, the RNA of the same gene in the same KO
is classified as changed in the protein's direction (P < 0.05 and |log2FC| ≥ 0.1; red ring) or not changed
(detected genes only, mean expression ≥ 0.1; green ring). An unchanged RNA supports a post-transcriptional
effect.

**Step 7. Evidence 2, double-KO Perturb-MS.** Each KO is matched to its `<gene>_double` comparison in an
independent double-KO screen. A change counts as replicated when it goes in the same direction as in the
single KO (any P; `DKO_P_CUTOFF: 1.0`). This criterion is lenient, because about half of unrelated proteins
would agree by chance. Node size shows the number of independent lines of evidence (1–3: single-KO MS,
Perturb-seq, and double-KO MS).

**Step 8. Final tables.** Every STRING-linked KO → E3 → substrate chain, ranked by the evidence of both nodes;
Cytoscape node and edge tables; and a per-KO summary of knockdown, hits vs chance, and network size.

**Appendix A.** The UBE2L3 network is audited against the three raw DE files, and the step-7 UBE2L3 figures are
redrawn without the scRNA ring.

**Part 9. Combined evidence.** STRING support (PPI) is added as a line of evidence (1–4 lines: single-KO MS,
PPI, Perturb-seq, and double-KO MS). Figures show only nodes with single-KO MS + PPI. A bulk HeLa Perturb-MS
screen can be added as a fifth line with `USE_BULK: true`; it was off for the manuscript analysis.

**Part 10. Perturb-seq as a filter.** Only E3s and substrates whose RNA did not change like the protein are
kept, and the networks are rebuilt from them with the step-5 rules. `eliminated_nodes.csv` gives the reason
each node was removed.

## Outputs

Each run folder holds one sub-folder per step (`01_proteomics_QC` … `10_RNA_filtered_network`, and
`A_audit`), with CSV tables and PDF figures (text kept editable for Illustrator). The main candidate list is
`08_final_tables/candidate_chains.csv`, and `network_nodes.csv` / `network_edges.csv` open in Cytoscape.
`output/readme.txt` describes every file.

## Reproducibility

This code was refactored from the original analysis notebook without changing the analysis.
The refactored implementation was internally benchmarked against the original notebook using the study datasets,
comparing the two runs file by file:

- Both runs wrote the same files, and all are identical: CSV tables byte for byte, `.csv.gz` tables after
  decompression (gzip stores a timestamp), and PDFs byte for byte when both runs use the same
  `SOURCE_DATE_EPOCH`. `outputs_index.csv` is also byte-identical.
- The settings ID, and therefore the run folder name, is unchanged.
- `run_manifest.json` records the same settings, input checksums, and counts. It differs only in the run
  times, in the input paths (now under `input/`), and in `n_outputs`: the notebook completed the manifest
  after step 8, and the pipeline completes it after Part 10.

These comparisons establish consistency between the refactored implementation and the original analysis workflow.
