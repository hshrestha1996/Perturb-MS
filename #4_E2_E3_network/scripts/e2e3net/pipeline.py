"""Steps 1-10 of the E2 -> E3 -> substrate network analysis, in the order they run.

| Step | What it does                                                                              | Output folder                    |
|------|-------------------------------------------------------------------------------------------|----------------------------------|
| 1    | Load single-KO Perturb-MS; gene symbols, E3 and exogenous flags; QC                        | 01_proteomics_QC                 |
| 2    | Map proteins to STRING v12 and load the interactions used                                  | 02_STRING                        |
| 3    | Layer 1, E2 -> E3: E3 ligases that change in each KO                                       | 03_layer1_E2_to_E3               |
| 4    | Layer 2, E2 -> substrate: non-E3 proteins that accumulate in each KO                       | 04_layer2_E2_to_substrate        |
| 5    | Layer 3, E2 -> E3 -> substrate: combined network per KO                                    | 05_layer3_network                |
| 6    | Evidence 1, Perturb-seq: is the protein change also seen in the RNA?                       | 06_evidence_PerturbSeq           |
| 7    | Evidence 2, double-KO Perturb-MS; number of independent lines of evidence per node         | 07_evidence_doubleKO             |
| 8    | Final tables: candidate chains, Cytoscape network, per-KO summary                          | 08_final_tables                  |
| A    | Audit ZOOM_KO against the raw input files; step-7 network figures without the scRNA ring   | A_audit, 07_evidence_doubleKO    |
| 9    | Combined evidence: PPI + steps 6-7 (+ bulk Perturb-MS with USE_BULK)                       | 09_combined_evidence_PPI         |
| 10   | Perturb-seq as a filter: networks rebuilt from the nodes the RNA supports                  | 10_RNA_filtered_network          |

Conventions: signed significance = -log10(P) x sign(log2FC) (positive = higher in the KO than in NTC);
"higher in KO" is the expected direction for substrates of an E2 or E3 ("lower in KO" for DUB KOs);
KO names ending in _homolog or _ND refer to the gene without that suffix.
"""
import os
from datetime import datetime

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import settings as st
from .de_tables import build_gene_map, make_ko_to_gene, raw_ko_stats, read_de_matrices, to_long
from .evidence import (BULK_COLS, DKO_COLS, EV_COLS, RNA_CALLS, RNA_COLS, add_evidence, add_rna, bulk_knockdown,
                       bulk_long_table, combined_evidence, load_double_ko, load_perturbseq, match_bulk, ppi_support,
                       read_bulk, recount_evidence, removed_nodes, rna_call_fdr, rna_supported)
from .network import (add_chain_columns, build_layers, call_hits, chance_fraction, hit_count_table, network_tables,
                      support_chains)
from .outputs import OutputWriter
from .plotting import NETWORK_VIEWS, NetworkFigures, describe, evidence_size_column
from .string_db import add_ko_string_link, aliases_to_string_names, load_string_edges, pair_lookup

HIT_COLS = ["KO", "KO_gene", "gene", "protein", "log2FC", "P.Value", "FDR", "signed_log10P", "valid_frac",
            "n_KOs_hit", "STRING_link_to_KO", "STRING_score_KO"]
LAYER_COLS = ["KO", "KO_gene", "gene", "protein", "log2FC", "P.Value", "FDR", "signed_log10P", "valid_frac", "n_KOs_hit",
              "link_type", "STRING_score_KO", "ring_E3_links", "n_E3_links", "home_E3", "rank_in_KO",
              "drawn_in_rings_view", "rank_among_E3_linked"]


def show(df):
    """Print a summary table to the console (the notebook displayed these)."""
    print(df.to_string())


def header(text):
    print(f"\n{'=' * 100}\n{text}\n{'=' * 100}")


class NetworkAnalysis:
    """One run of the analysis: settings from the parameter file, every output into one run folder."""

    def __init__(self, params_file, root, input_dir=None, output_dir=None):
        """`root`: folder that paths.input_dir / paths.output_dir are relative to; `input_dir` / `output_dir`
        override those paths (relative to `root`, or absolute)."""
        self.root = root
        self.settings, paths = st.load_params(params_file)
        paths.update({k: v for k, v in [("input_dir", input_dir), ("output_dir", output_dir)] if v})
        self.cfg, self.run_name, self.run_dir = st.resolve(self.settings, paths, root)
        c = self.cfg
        plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": c.FONT_FAMILY,
                             "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})   # editable text in Illustrator
        pd.set_option("display.max_columns", 40)
        pd.set_option("display.width", 200)
        self.out = OutputWriter(self.run_dir, root, c.USE_BULK, c.SAVE_PNG, c.PNG_DPI)
        self.ko_to_gene = make_ko_to_gene(c.KO_SUFFIX_PATTERN, c.KO_GENE_OVERRIDES)
        self.manifest = st.new_manifest(c, self.settings, self.run_name, root)
        st.write_manifest(self.manifest, self.run_dir)
        print(f"Run folder: {os.path.relpath(self.run_dir, root)}")
        for name, info in self.manifest["inputs"].items():
            status = f"{info['bytes'] / 1e6:,.1f} MB, md5 {info['md5'][:10]}…" if info["exists"] else "MISSING"
            print(f"  {name:<16} {str(info['path']):<70} {status}")

    def run(self):
        self.step1_proteomics()
        self.step2_string()
        self.step3_e3_layer()
        self.step4_substrate_layer()
        self.step5_network()
        self.step6_perturbseq()
        self.step7_double_ko()
        self.step8_final_tables()
        self.appendix_audit()
        self.appendix_no_ring_figures()
        self.part9_combined_evidence()
        self.part10_rna_filter()
        self.finish()

    # ======================================== Step 1 ========================================
    def step1_proteomics(self):
        """Single-KO Perturb-MS: load, annotate (gene symbols, E3s, exogenous proteins), long table, QC."""
        c, out = self.cfg, self.out
        header("Step 1. Single-KO Perturb-MS: load, annotate, QC")

        # 1.1 DE table; n_cells = the largest N_valid of each KO
        prot_mats, ko_order = read_de_matrices(c.PROT_DE_FILE, ("log2FC", "P.Value", "FDR", "N_valid_KO", "N_valid_NTC"),
                                               c.DE_SUFFIX_PATTERN)
        logfc, pvals, fdr, nvalid = (prot_mats[s] for s in ("log2FC", "P.Value", "FDR", "N_valid_KO"))
        ko_gene = {ko: self.ko_to_gene(ko) for ko in ko_order}
        ko_table = pd.DataFrame({"KO": ko_order, "KO_gene": [ko_gene[k] for k in ko_order],
                                 "DUB": [k in c.DUB_KOS for k in ko_order],
                                 "n_cells_KO": nvalid.max().reindex(ko_order).to_numpy(),
                                 "n_cells_NTC": prot_mats["N_valid_NTC"].max().reindex(ko_order).to_numpy()})
        print(f"{logfc.shape[0]:,} proteins x {len(ko_order)} KOs")
        print("KO name -> gene symbol where they differ:",
              ", ".join(f"{k} -> {g}" for k, g in ko_gene.items() if k != g) or "none")
        print(f"Cells per KO: median {ko_table['n_cells_KO'].median():.0f} "
              f"(range {ko_table['n_cells_KO'].min():.0f}-{ko_table['n_cells_KO'].max():.0f}); "
              f"NTC: {ko_table['n_cells_NTC'].max():.0f}")
        out.table(ko_table, "1", "KO_list.csv", "KOs analysed: gene symbol, DUB flag, number of KO and NTC cells (largest N_valid)")

        # 1.2 gene symbols, E3 ligases ("E3 " as a word in the description), exogenous proteins
        annotation = pd.read_csv(c.ANNOTATION_FILE, index_col=0)
        annotation.index = annotation.index.astype(str)
        annotation = annotation[~annotation.index.duplicated()]
        gene_map = build_gene_map(annotation, c.GENE_COL, os.path.basename(c.ANNOTATION_FILE))

        proteins = logfc.index.to_series()
        gene_of = proteins.map(gene_map)
        gene_of = gene_of.where(gene_of.notna(), proteins)            # no symbol -> keep the accession
        protein_names = annotation["description"].astype(str).str.replace(r"\s+OS=.*$", "", regex=True)   # drop FASTA tail
        e3_ids = annotation.index[protein_names.str.contains(c.E3_PATTERN, regex=True)]
        is_e3 = proteins.isin(e3_ids) | gene_of.isin(c.EXTRA_E3_GENES)
        is_exogenous = gene_of.isin(c.EXOGENOUS_GENES)
        accessions_of_gene = gene_map.groupby(gene_map).groups       # gene -> accessions (for the double-KO look-ups)
        accessions_of_gene = {g: [str(a) for a in accs] for g, accs in accessions_of_gene.items()}

        protein_table = pd.DataFrame({"protein": proteins.to_numpy(), "gene": gene_of.to_numpy(),
                                      "description": proteins.map(protein_names).to_numpy(),
                                      "is_E3": is_e3.to_numpy(), "exogenous": is_exogenous.to_numpy()})
        print(f"E3 ligases: {is_e3.sum()} proteins | non-E3: {(~is_e3).sum():,} | exogenous: "
              f"{', '.join(gene_of[is_exogenous]) or 'none'}")
        shared = gene_of[gene_of.duplicated(keep=False)].unique()
        if len(shared):
            print(f"{len(shared)} gene symbol(s) belong to more than one accession: {', '.join(shared[:10])}")
        out.table(protein_table, "1", "protein_annotation_used.csv",
                  "Every quantified protein: gene symbol, description, E3 flag, exogenous flag")

        # 1.3 one tidy table for everything downstream; missing P counts as P = 1 (score 0, never a hit)
        p_safe = pvals.fillna(1).clip(lower=np.finfo(float).tiny)           # avoid log10(0)
        signed = -np.log10(p_safe) * np.sign(logfc).fillna(1)
        valid_frac = nvalid / nvalid.max()

        de_long = to_long(signed, "signed_log10P")
        for name, mat in [("log2FC", logfc), ("P.Value", pvals), ("FDR", fdr), ("valid_frac", valid_frac)]:
            de_long = de_long.merge(to_long(mat, name), on=["protein", "KO"], how="left")
        de_long.insert(1, "gene", de_long["protein"].map(gene_of))
        de_long.insert(3, "KO_gene", de_long["KO"].map(ko_gene))
        de_long["is_E3"] = de_long["protein"].map(is_e3)
        de_long["exogenous"] = de_long["protein"].map(is_exogenous)
        print(f"de_long: {len(de_long):,} rows ({logfc.shape[0]:,} proteins x {len(ko_order)} KOs)")
        out.table(de_long, "1", "proteomics_single_KO_long.csv.gz",
                  "Single-KO Perturb-MS, one row per protein and KO: signed -log10 P, log2FC, P, FDR, valid_frac, flags")

        # 1.4 QC: knockdown of the KO protein, positive controls, exogenous proteins
        own = (de_long[de_long["gene"] == de_long["KO_gene"]]
               .sort_values("P.Value").drop_duplicates("KO")[["KO", "protein", "log2FC", "P.Value", "FDR"]])
        kd_protein = ko_table[["KO", "KO_gene"]].merge(own, on="KO", how="left")
        kd_protein["knocked_down_protein"] = (kd_protein["log2FC"] < 0) & (kd_protein["P.Value"] < 0.05)
        n_quant = kd_protein["protein"].notna().sum()
        print(f"KO protein quantified in its own KO: {n_quant} of {len(kd_protein)}; "
              f"significantly lower (P < 0.05): {kd_protein['knocked_down_protein'].sum()}")
        missing = kd_protein.loc[kd_protein["protein"].isna(), "KO"].tolist()
        print("  not quantified:", ", ".join(missing) or "none")
        out.table(kd_protein, "1", "QC_knockdown_protein.csv", "Each KO gene's own protein in its own KO (log2FC, P, FDR)")

        controls = pd.DataFrame([(ko, g) for ko, genes in c.POSITIVE_CONTROLS.items() for g in genes], columns=["KO", "gene"])
        controls = controls.merge(de_long[["KO", "gene", "protein", "log2FC", "P.Value", "FDR", "valid_frac"]],
                                  on=["KO", "gene"], how="left")
        print("\nPositive controls (raw statistics):")
        print(controls.to_string(index=False))
        out.table(controls, "1", "QC_positive_controls.csv", "Known substrates/accumulators per KO, raw statistics")

        exo = de_long[de_long["exogenous"]]
        if len(exo):
            exo_wide = exo.pivot_table(index="KO", columns="gene", values="signed_log10P").reindex(ko_order)
            up = (exo_wide >= -np.log10(0.05)).sum()
            print("\nExogenous proteins higher in KO at P < 0.05 (number of KOs; excluded from hits):",
                  ", ".join(f"{g}: {n}" for g, n in up.items()))
            out.table(exo.drop(columns=["is_E3"]), "1", "QC_exogenous_proteins.csv",
                      "Exogenous proteins (reporter, Cas9, selection marker) in every KO; excluded from hit calling")

        self.logfc, self.signed, self.ko_order, self.ko_gene, self.ko_table = logfc, signed, ko_order, ko_gene, ko_table
        self.gene_of, self.is_e3, self.is_exogenous = gene_of, is_e3, is_exogenous
        self.accessions_of_gene, self.de_long, self.kd_protein = accessions_of_gene, de_long, kd_protein
        self.fig = NetworkFigures(c, ko_order, out)

    # ======================================== Step 2 ========================================
    def step2_string(self):
        """Map proteins to STRING v12 and keep the edges (score >= STRING_MIN_SCORE) that touch a KO gene or an E3."""
        c, out = self.cfg, self.out
        gene_of, is_e3, is_exogenous, ko_order, ko_gene = self.gene_of, self.is_e3, self.is_exogenous, self.ko_order, self.ko_gene
        header("Step 2. STRING interactions")

        info = pd.read_csv(c.STRING_INFO, sep="\t")
        id2name = dict(zip(info.iloc[:, 0], info["preferred_name"]))
        string_names = set(id2name.values())

        string_name = gene_of.where(gene_of.isin(string_names) & ~is_exogenous)
        matched_by = pd.Series(np.where(string_name.notna(), "symbol", "none"), index=string_name.index)
        if c.STRING_ALIASES and os.path.exists(c.STRING_ALIASES) and string_name.isna().any():
            todo = string_name.index[string_name.isna() & ~is_exogenous]
            rescued = aliases_to_string_names(todo, c.STRING_ALIASES, id2name)
            string_name = string_name.fillna(rescued)
            matched_by[rescued.dropna().index] = "UniProt alias"
            print(f"Rescued through the STRING aliases file: {rescued.notna().sum()}")
        self.de_long["string_name"] = self.de_long["protein"].map(string_name)

        n_ok = string_name.notna().sum()
        print(f"Proteins matched to STRING: {n_ok:,} of {len(string_name):,} ({n_ok / len(string_name):.1%})")
        unmatched = sorted(gene_of[string_name.isna()].unique())
        print(f"Not in STRING ({len(unmatched)}): {', '.join(unmatched[:25])}{' ...' if len(unmatched) > 25 else ''}")
        print("KO genes not in STRING:", [ko for ko in ko_order if ko_gene[ko] not in string_names] or "none")
        out.table(pd.DataFrame({"protein": string_name.index, "gene": gene_of.to_numpy(),
                                "string_name": string_name.to_numpy(), "matched_by": matched_by.to_numpy()}),
                  "2", "STRING_protein_mapping.csv", "Protein -> STRING preferred name, and how it was matched")

        e3_string = set(string_name[is_e3].dropna())
        focus = {ko_gene[ko] for ko in ko_order} | e3_string
        edges = load_string_edges(c.STRING_LINKS, id2name, focus, c.STRING_MIN_SCORE)
        pairs = pair_lookup(edges)
        print(f"\n{len(edges):,} STRING edges (score >= {c.STRING_MIN_SCORE}) touch the {len(focus)} KO/E3 genes")
        out.table(edges, "2", "STRING_edges_KO_E3_partners.csv.gz",
                  f"Every STRING edge (combined score >= {c.STRING_MIN_SCORE}) touching a KO gene or an E3; the network uses only these")
        ko_e3_edges = edges[edges["gene1"].isin(focus) & edges["gene2"].isin(focus)]
        out.table(ko_e3_edges, "2", "STRING_edges_between_KO_and_E3_genes.csv", "STRING edges joining two KO/E3 genes")

        # promiscuous E3s: share of detected proteins each E3 is linked to
        detected = set(string_name.dropna())
        e3_degree = pd.DataFrame({"E3": sorted(e3_string)})
        e3_degree["STRING_partners_detected"] = [sum((e, p) in pairs for p in detected) for e in e3_degree["E3"]]
        e3_degree["pct_of_detected"] = (100 * e3_degree["STRING_partners_detected"] / len(detected)).round(1)
        e3_degree = e3_degree.sort_values("STRING_partners_detected", ascending=False, ignore_index=True)
        out.table(e3_degree, "2", "E3_STRING_degree.csv", "Share of detected proteins each E3 is linked to in STRING")

        self.string_name, self.edges, self.pairs = string_name, edges, pairs

    # ======================================== Step 3 ========================================
    def step3_e3_layer(self):
        """Layer 1, E2 -> E3: E3 ligases higher in each KO; counts against chance; hub figure."""
        c, out = self.cfg, self.out
        header("Step 3. Layer 1, E2 -> E3")
        de_tested = self.de_long[~self.de_long["exogenous"]]                  # exogenous proteins are never hits
        de_e3 = de_tested[de_tested["is_E3"]]

        # 3.1 hits per KO at several cut-offs vs the number expected by chance
        e3_counts, e3_n_tested = hit_count_table(de_e3, [0.5, 0.25, 0.2, 0.15, 0.1, 0.05], direction=c.E3_CUTOFFS["direction"])
        chance = e3_n_tested * c.E3_CUTOFFS["p_cutoff"] * chance_fraction(c.E3_CUTOFFS["direction"])
        chosen_col = [col for col in e3_counts.columns if col.startswith(f"P<{c.E3_CUTOFFS['p_cutoff']} ")][0]
        print(f"KOs with more E3 hits than expected by chance (P < {c.E3_CUTOFFS['p_cutoff']}: ~{chance:.1f}): "
              f"{(e3_counts[chosen_col] > chance).sum()} of {len(e3_counts)}")
        out.table(e3_counts, "3", "E3_hit_counts_vs_chance.csv",
                  "E3 hits per KO at several P cut-offs; headers give the chance expectation", index=True)

        # 3.2 E3 hits with STRING support; full E3 x KO matrix
        e3_hits = add_ko_string_link(call_hits(de_e3, **c.E3_CUTOFFS), self.pairs)
        print(f"{len(e3_hits)} KO-E3 hits in {e3_hits['KO'].nunique()} KOs; "
              f"{e3_hits['STRING_link_to_KO'].sum()} have a STRING link to the KO")
        out.table(e3_hits[HIT_COLS], "3", "E3_hits.csv",
                  f"Layer 1: E3 ligases {describe(c.E3_CUTOFFS)}, with STRING link to the KO gene")

        e3_matrix = self.signed[self.is_e3.to_numpy()].copy()
        e3_matrix.index = self.gene_of[e3_matrix.index].to_numpy()
        e3_matrix.index.name = "gene"
        e3_matrix = e3_matrix[~e3_matrix.index.duplicated()]
        out.table(e3_matrix, "3", "E3_signed_log10P_matrix.csv", "All quantified E3s x KOs: signed -log10(P)", index=True)

        # 3.3 figure
        self.fig.plot_hub_panels(e3_hits, cols=4, panel_size=3.2,
                                 title=f"Layer 1: E3 ligases {describe(c.E3_CUTOFFS)}; STRING score ≥ {c.STRING_MIN_SCORE}",
                                 save=("3", "fig_E3_hubs.pdf", "Layer 1: E3 hits per KO (hub panels), protein data only"))
        self.de_tested, self.de_e3, self.e3_hits = de_tested, de_e3, e3_hits

    # ======================================== Step 4 ========================================
    def step4_substrate_layer(self):
        """Layer 2, E2 -> substrate: non-E3 proteins higher in each KO; recurrence; DUB KOs (lower in KO)."""
        c, out, fig, pairs = self.cfg, self.out, self.fig, self.pairs
        header("Step 4. Layer 2, E2 -> substrate")

        # 4.1 hits per KO at several cut-offs vs chance; last column = every filter
        de_sub = self.de_tested[~self.de_tested["is_E3"]]
        sub_counts, sub_n_tested = hit_count_table(de_sub, [0.05, 0.01, 0.001, 0.0001], direction=c.SUB_CUTOFFS["direction"],
                                                   fdr_cutoffs=[0.1, 0.05], chosen=c.SUB_CUTOFFS)
        chance = sub_n_tested * c.SUB_CUTOFFS["p_cutoff"] * chance_fraction(c.SUB_CUTOFFS["direction"])
        first_col = sub_counts.columns[0]
        print(f"KOs with more hits than expected by chance at P < {c.SUB_CUTOFFS['p_cutoff']} alone (~{chance:.0f}): "
              f"{(sub_counts[first_col] > chance).sum()} of {len(sub_counts)}")
        out.table(sub_counts, "4", "substrate_hit_counts_vs_chance.csv",
                  "Non-E3 hits per KO at several cut-offs; headers give the chance expectation; last column = all filters",
                  index=True)

        # 4.2 candidate substrates; summary per KO; positive controls
        sub_hits = add_ko_string_link(call_hits(de_sub, **c.SUB_CUTOFFS), pairs)
        print(f"{len(sub_hits):,} KO-protein hits ({sub_hits['gene'].nunique():,} proteins) in {sub_hits['KO'].nunique()} KOs; "
              f"{sub_hits['STRING_link_to_KO'].sum()} have a STRING link to the KO")
        out.table(sub_hits[HIT_COLS], "4", "substrate_hits.csv",
                  f"Layer 2: non-E3 proteins {describe(c.SUB_CUTOFFS)}, with STRING link to the KO gene")

        kos_with_hits = [k for k in self.ko_order if k in set(sub_hits["KO"])]
        summary = (pd.crosstab(sub_hits["KO"], sub_hits["STRING_link_to_KO"])
                     .reindex(index=kos_with_hits, columns=[True, False], fill_value=0)
                     .rename(columns={True: "STRING_link_to_KO", False: "no_STRING_link"}))
        summary.columns.name = None
        summary.insert(0, "n_hits", summary.sum(axis=1))
        summary["top_hits"] = sub_hits.groupby("KO")["gene"].agg(lambda g: ", ".join(g.head(8)))
        out.table(summary, "4", "substrate_summary_by_KO.csv",
                  "Substrate hits per KO, with/without STRING link to the KO, top hits", index=True)

        for ko, expected in c.POSITIVE_CONTROLS.items():
            found = sub_hits[sub_hits["KO"] == ko].set_index("gene")
            for g in expected:
                status = (f"recovered (log2FC {found.at[g, 'log2FC']:.2f}, P = {found.at[g, 'P.Value']:.1e})"
                          if g in found.index else "NOT recovered: check gene symbols or cut-offs")
                print(f"Positive control, {ko} KO -> {g}: {status}")

        # 4.3 proteins that respond in many KOs
        recurrent = (sub_hits.groupby("gene")
                             .agg(n_KOs=("KO", "size"), KOs=("KO", ", ".join))
                             .sort_values("n_KOs", ascending=False))
        out.table(recurrent, "4", "substrate_hits_recurrence.csv", "Number of KOs in which each protein is a substrate hit",
                  index=True)

        # 4.4 figure
        fig.plot_hub_panels(sub_hits, top_n=c.SUB_TOP_N_PLOT, cols=4, panel_size=3.6,
                            title=f"Layer 2: non-E3 proteins {describe(c.SUB_CUTOFFS)}; STRING score ≥ {c.STRING_MIN_SCORE}",
                            save=("4", "fig_substrate_hubs.pdf", "Layer 2: candidate substrates per KO (hub panels), protein data only"))

        # 4.5 deubiquitinase KOs: substrates should go down
        dub_cutoffs = {**c.SUB_CUTOFFS, "direction": "down"}
        dub_kos = [k for k in c.DUB_KOS if k in self.ko_order]
        dub_hits = add_ko_string_link(call_hits(de_sub[de_sub["KO"].isin(dub_kos)], **dub_cutoffs), pairs)
        print(dub_hits.groupby("KO").size().reindex(dub_kos, fill_value=0).to_string())
        out.table(dub_hits[HIT_COLS], "4", "DUB_substrate_hits.csv", f"DUB KOs: non-E3 proteins {describe(dub_cutoffs)}")
        fig.plot_hub_panels(dub_hits, top_n=c.SUB_TOP_N_PLOT, cols=3, panel_size=3.6,
                            title=f"DUB KOs: non-E3 proteins {describe(dub_cutoffs)}; STRING score ≥ {c.STRING_MIN_SCORE}",
                            save=("4", "fig_DUB_substrate_hubs.pdf", "DUB KOs: candidate substrates lower in the KO (hub panels)"))

        self.de_sub, self.sub_counts, self.sub_hits = de_sub, sub_counts, sub_hits
        self.dub_cutoffs, self.dub_hits = dub_cutoffs, dub_hits

    # ======================================== Step 5 ========================================
    def step5_network(self):
        """Layer 3: substrate hits linked by STRING to the KO gene and/or one of its E3 hits; three network views."""
        c = self.cfg
        header("Step 5. Layer 3, E2 -> E3 -> substrate")
        layer = build_layers(self.sub_hits, self.e3_hits, self.pairs, self.ko_order, top_n=c.LAYER_TOP_N,
                             direct_first=c.LAYER_DIRECT_FIRST)
        print(f"{len(layer):,} of {len(self.sub_hits):,} substrate hits have a STRING link to their KO or to one of its E3 hits")
        print(layer["link_type"].value_counts().to_string())
        self.out.table(layer[LAYER_COLS], "5", "network_substrates.csv",
                       "Layer 3: substrate hits linked (STRING) to the KO and/or its E3 hits; E3 links, home E3, ranks")
        self.fig.plot_network_views(layer, self.e3_hits, self.pairs, step="5", stage="protein data only")
        self.layer = layer

    # ======================================== Step 6 ========================================
    def step6_perturbseq(self):
        """Evidence 1: RNA of the same gene in the same KO (Perturb-seq). Annotates the network; removes nothing."""
        c, out, fig = self.cfg, self.out, self.fig
        header("Step 6. Evidence 1, Perturb-seq")
        self.rna_ready = bool(c.RNA_DE_FILE) and os.path.exists(c.RNA_DE_FILE)
        if not self.rna_ready:
            print(f"Perturb-seq file '{c.RNA_DE_FILE}' not found: step 6 is skipped (no RNA rings).")
            self.e3_rna, self.sub_rna, self.layer_rna, self.dub_rna = self.e3_hits, self.sub_hits, self.layer, self.dub_hits
            return

        rna_long, self.rna_ko_map, kd_rna, rna_shape, rna_match = load_perturbseq(
            c.RNA_DE_FILE, self.de_long["gene"], self.ko_order, self.ko_to_gene, c.DE_SUFFIX_PATTERN,
            c.RNA_FEATURE_EXCLUDE, c.RNA_KO_MAP)
        print(f"Perturb-seq table: {rna_shape[0]:,} genes x {rna_shape[1]} KOs; proteome genes found: {rna_match:.1%}")
        print("Proteome KOs without Perturb-seq data:", kd_rna.loc[~kd_rna["in_PerturbSeq"], "KO"].tolist() or "none")
        print(f"KO gene lower in its own KO (RNA, P < 0.05): {kd_rna['knocked_down_RNA'].sum()} of {len(kd_rna)}")
        weak = kd_rna[~kd_rna["knocked_down_RNA"]]
        if len(weak):
            print("  not clearly knocked down at the RNA level:",
                  ", ".join(f"{k} (log2FC {f:.2f}, P = {p:.2g})" if pd.notna(p) else f"{k} (no data)"
                            for k, f, p in weak[["KO", "KO_gene_RNA_log2FC", "KO_gene_RNA_P"]].itertuples(index=False)))
        out.table(kd_rna, "6", "QC_knockdown_RNA.csv", "Each KO gene's own RNA in its own KO (Perturb-seq)")
        out.table(rna_long, "6", "PerturbSeq_long_proteome_genes.csv.gz",
                  "Perturb-seq statistics for every proteome gene in every KO (mean = higher of NTC/KO)")

        e3_rna, sub_rna, layer_rna, dub_rna = (add_rna(t, rna_long, c.RNA_P_CUTOFF, c.RNA_MIN_LOG2FC, c.RNA_MIN_MEAN)
                                               for t in (self.e3_hits, self.sub_hits, self.layer, self.dub_hits))
        out.table(e3_rna[HIT_COLS + RNA_COLS], "6", "E3_hits_RNA.csv", "Layer 1 E3 hits + Perturb-seq call")
        out.table(sub_rna[HIT_COLS + RNA_COLS], "6", "substrate_hits_RNA.csv", "Layer 2 substrate hits + Perturb-seq call")
        out.table(layer_rna[LAYER_COLS + RNA_COLS], "6", "network_substrates_RNA.csv", "Layer 3 network substrates + Perturb-seq call")
        out.table(dub_rna[HIT_COLS + RNA_COLS], "6", "DUB_substrate_hits_RNA.csv", "DUB-KO substrate hits + Perturb-seq call")

        rna_summary = pd.DataFrame({"E3 hits (layer 1)": e3_rna["RNA_call"].value_counts(),
                                    "substrate hits (layer 2)": sub_rna["RNA_call"].value_counts(),
                                    "network substrates (layer 3)": layer_rna["RNA_call"].value_counts()}
                                   ).reindex(RNA_CALLS).fillna(0).astype(int)
        rna_summary.index = ["green: RNA not changed", "red: RNA same direction", "no ring: RNA too low", "no ring: no RNA data"]
        out.table(rna_summary, "6", "RNA_call_summary.csv", "Number of nodes per Perturb-seq call and layer", index=True)
        show(rna_summary)

        # 6.2 each layer again, with the Perturb-seq ring
        print(pd.crosstab(e3_rna["KO"], e3_rna["RNA_call"]).reindex(columns=RNA_CALLS, fill_value=0)
                .reindex([k for k in self.ko_order if k in set(e3_rna["KO"])]).to_string())
        fig.plot_hub_panels(e3_rna, cols=4, panel_size=3.2,
                            title=f"Layer 1: E3 ligases {describe(c.E3_CUTOFFS)}; ring = Perturb-seq",
                            save=("6", "fig_E3_hubs_RNA.pdf", "Layer 1: E3 hits with Perturb-seq ring"))
        fig.plot_hub_panels(sub_rna, top_n=c.SUB_TOP_N_PLOT, cols=4, panel_size=3.6,
                            title=f"Layer 2: non-E3 proteins {describe(c.SUB_CUTOFFS)}; ring = Perturb-seq",
                            save=("6", "fig_substrate_hubs_RNA.pdf", "Layer 2: candidate substrates with Perturb-seq ring"))
        fig.plot_hub_panels(dub_rna, top_n=c.SUB_TOP_N_PLOT, cols=3, panel_size=3.6,
                            title=f"DUB KOs: non-E3 proteins {describe(self.dub_cutoffs)}; ring = Perturb-seq",
                            save=("6", "fig_DUB_substrate_hubs_RNA.pdf", "DUB KOs: substrates lower in the KO, Perturb-seq ring"))
        fig.plot_network_views(layer_rna, e3_rna, self.pairs, step="6", stage="ring = Perturb-seq")

        self.kd_rna = kd_rna
        self.e3_rna, self.sub_rna, self.layer_rna, self.dub_rna = e3_rna, sub_rna, layer_rna, dub_rna

    # ======================================== Step 7 ========================================
    def step7_double_ko(self):
        """Evidence 2: the same KO in the double-KO screen ('<gene>_double'); lines of evidence per node (1-3)."""
        c, out, fig = self.cfg, self.out, self.fig
        header("Step 7. Evidence 2, double-KO Perturb-MS")
        self.dko_ready = bool(c.DKO_DE_FILE) and os.path.exists(c.DKO_DE_FILE)
        dko_long = None
        if not self.dko_ready:
            print(f"Double-KO file '{c.DKO_DE_FILE}' not found: step 7 counts single-KO MS and Perturb-seq only.")
        else:
            dko_long, dko_info, dko_comparisons, dko_match = load_double_ko(
                c.DKO_DE_FILE, self.de_long["protein"], self.ko_order, self.accessions_of_gene, self.ko_to_gene,
                c.DE_SUFFIX_PATTERN, c.DKO_KO_MAP, c.DKO_SUFFIX)
            n_double = sum(comp.endswith(c.DKO_SUFFIX) for comp in dko_comparisons)
            print(f"Double-KO table: {len(dko_comparisons)} comparisons ({n_double} '<KO>{c.DKO_SUFFIX}'; "
                  "the 'A+B' pairs are not used)")
            print(f"Single-KO proteins also quantified in the double-KO data: {dko_match:.1%}")
            print("Proteome KOs without a double-KO comparison:", dko_info.loc[~dko_info["in_doubleKO"], "KO"].tolist() or "none")
            print(f"Cells per double-KO comparison: median {dko_info['DKO_n_cells'].median():.0f} "
                  f"(single KO: {self.ko_table['n_cells_KO'].median():.0f})")
            print(f"KO protein lower in its own double-KO (P < 0.05): {dko_info['knocked_down_DKO'].sum()} of "
                  f"{dko_info['KO_protein'].notna().sum()} with the KO protein quantified")
            out.table(dko_info, "7", "doubleKO_comparisons.csv",
                      "Double-KO comparison used for each KO: availability, cells, KO protein knockdown")
            out.table(dko_long, "7", "doubleKO_long_single_KO_proteins.csv.gz",
                      "Double-KO statistics for every single-KO protein in every matched comparison")
            self.dko_info = dko_info

        e3_ev, sub_ev, layer_ev, dub_ev = (add_evidence(t, dko_long, c.DKO_P_CUTOFF, c.DKO_MIN_LOG2FC)
                                           for t in (self.e3_rna, self.sub_rna, self.layer_rna, self.dub_rna))
        ann_cols = [col for col in RNA_COLS + DKO_COLS + EV_COLS if col in layer_ev.columns]
        out.table(e3_ev[HIT_COLS + ann_cols], "7", "E3_hits_evidence.csv", "Layer 1 E3 hits + Perturb-seq + double-KO + n_evidence")
        out.table(sub_ev[HIT_COLS + ann_cols], "7", "substrate_hits_evidence.csv", "Layer 2 substrate hits + all evidence")
        out.table(layer_ev[LAYER_COLS + ann_cols], "7", "network_substrates_evidence.csv", "Layer 3 network substrates + all evidence")
        out.table(dub_ev[HIT_COLS + ann_cols], "7", "DUB_substrate_hits_evidence.csv", "DUB-KO substrate hits + all evidence")

        levels = list(range(1, 1 + 1 + int("RNA_call" in e3_ev.columns) + int(self.dko_ready)))
        ev_summary = pd.DataFrame({"E3 hits (layer 1)": e3_ev["n_evidence"].value_counts(),
                                   "substrate hits (layer 2)": sub_ev["n_evidence"].value_counts(),
                                   "network substrates (layer 3)": layer_ev["n_evidence"].value_counts()}
                                  ).reindex(levels).fillna(0).astype(int)
        ev_summary.index = [f"{k} line{'s' if k > 1 else ''} of evidence" for k in ev_summary.index]
        if self.dko_ready:
            print("Double-KO calls, substrate hits:", sub_ev["DKO_call"].value_counts().to_dict())
        out.table(ev_summary, "7", "evidence_summary.csv", "Number of nodes per evidence level and layer", index=True)
        show(ev_summary)

        # 7.2 each layer again, node size = lines of evidence
        if self.rna_ready or self.dko_ready:
            print(pd.crosstab(e3_ev["KO"], e3_ev["n_evidence"])
                    .reindex([k for k in self.ko_order if k in set(e3_ev["KO"])]).to_string())
            fig.plot_hub_panels(e3_ev, cols=4, panel_size=3.2,
                                title=f"Layer 1: E3 ligases {describe(c.E3_CUTOFFS)}; node size = lines of evidence",
                                save=("7", "fig_E3_hubs_evidence.pdf", "Layer 1: E3 hits, node size = lines of evidence"))
            print(pd.crosstab(sub_ev["KO"], sub_ev["n_evidence"])
                    .reindex([k for k in self.ko_order if k in set(sub_ev["KO"])]).to_string())
            fig.plot_hub_panels(sub_ev, top_n=c.SUB_TOP_N_PLOT, cols=4, panel_size=3.6,
                                title=f"Layer 2: non-E3 proteins {describe(c.SUB_CUTOFFS)}; node size = lines of evidence",
                                save=("7", "fig_substrate_hubs_evidence.pdf", "Layer 2: candidate substrates, node size = lines of evidence"))
            fig.plot_hub_panels(dub_ev, top_n=c.SUB_TOP_N_PLOT, cols=3, panel_size=3.6,
                                title=f"DUB KOs: non-E3 proteins {describe(self.dub_cutoffs)}; node size = lines of evidence",
                                save=("7", "fig_DUB_substrate_hubs_evidence.pdf", "DUB KOs, node size = lines of evidence"))
            fig.plot_network_views(layer_ev, e3_ev, self.pairs, step="7", stage="node size = lines of evidence")

        self.dko_long = dko_long
        self.e3_ev, self.sub_ev, self.layer_ev, self.dub_ev = e3_ev, sub_ev, layer_ev, dub_ev

    # ======================================== Step 8 ========================================
    def step8_final_tables(self):
        """Candidate chains ranked by evidence, Cytoscape node/edge tables, per-KO summary."""
        c, out = self.cfg, self.out
        layer, layer_ev, e3_hits, e3_ev, sub_hits = self.layer, self.layer_ev, self.e3_hits, self.e3_ev, self.sub_hits
        de_e3, de_sub, kd_protein = self.de_e3, self.de_sub, self.kd_protein
        header("Step 8. Final tables")

        # 8.1 every STRING-linked KO -> E3 -> substrate chain, ranked by evidence
        chains = support_chains(layer_ev, e3_ev, self.pairs)
        if chains.empty:
            print("No KO -> E3 -> substrate chain at these settings.")
        else:
            print(f"{len(chains):,} KO -> E3 -> substrate chains ({chains['substrate'].nunique():,} substrates, "
                  f"{chains['KO'].nunique()} KOs)")
            if "chain_evidence" in chains.columns:
                print(pd.crosstab(chains["KO"], chains["chain_evidence"])
                        .reindex([k for k in self.ko_order if k in set(chains["KO"])]).to_string())
            out.table(chains, "8", "candidate_chains.csv", "Every KO -> E3 -> substrate chain with the evidence for both nodes, ranked")

        # 8.2 Cytoscape tables and per-KO summary
        ko_info = kd_protein[["KO", "KO_gene", "protein", "log2FC", "P.Value"]]     # KO node: its own protein in its own KO
        nodes, net_edges = network_tables(layer_ev, e3_ev, self.pairs, ko_info)
        out.table(nodes, "8", "network_nodes.csv", "Cytoscape node table: KO, E3 and substrate nodes of every KO network with all evidence")
        out.table(net_edges, "8", "network_edges.csv",
                  "Cytoscape edge table: measured KO -> E3 / substrate (value = signed -log10 P) and STRING links (value = score)")

        n = lambda df, mask=None: (df if mask is None else df[mask]).groupby("KO").size()
        ko_summary = self.ko_table.set_index("KO")
        ko_summary["protein_knockdown_log2FC"] = kd_protein.set_index("KO")["log2FC"]
        ko_summary["protein_knockdown_P"] = kd_protein.set_index("KO")["P.Value"]
        if self.rna_ready:
            ko_summary["RNA_knockdown_log2FC"] = self.kd_rna.set_index("KO")["KO_gene_RNA_log2FC"]
            ko_summary["RNA_knockdown_P"] = self.kd_rna.set_index("KO")["KO_gene_RNA_P"]
        if self.dko_ready:
            d = self.dko_info.set_index("KO")
            ko_summary["DKO_comparison"] = d["DKO_comparison"].where(d["in_doubleKO"])
            ko_summary["DKO_n_cells"] = d["DKO_n_cells"]
            ko_summary["DKO_knockdown_log2FC"] = d["KO_protein_DKO_log2FC"]
            ko_summary["DKO_knockdown_P"] = d["KO_protein_DKO_P"]
        p_alone = f"P<{c.SUB_CUTOFFS['p_cutoff']}_alone"
        counts = ["E3_tested", "E3_hits", "E3_hits_STRING_to_KO", "proteins_tested", p_alone, "substrate_hits",
                  "network_substrates"]
        ko_summary["E3_tested"] = de_e3[de_e3["P.Value"].notna() & (de_e3["gene"] != de_e3["KO_gene"])].groupby("KO")["gene"].nunique()
        ko_summary["E3_hits"] = n(e3_hits)
        ko_summary["E3_hits_expected_by_chance"] = (ko_summary["E3_tested"] * c.E3_CUTOFFS["p_cutoff"] *
                                                    chance_fraction(c.E3_CUTOFFS["direction"])).round(1)
        ko_summary["E3_hits_STRING_to_KO"] = n(e3_hits, e3_hits["STRING_link_to_KO"])
        ko_summary["proteins_tested"] = de_sub[de_sub["P.Value"].notna() & (de_sub["gene"] != de_sub["KO_gene"])].groupby("KO")["gene"].nunique()
        ko_summary[p_alone] = self.sub_counts.iloc[:, 0]
        ko_summary[f"P<{c.SUB_CUTOFFS['p_cutoff']}_expected_by_chance"] = (
            ko_summary["proteins_tested"] * c.SUB_CUTOFFS["p_cutoff"] * chance_fraction(c.SUB_CUTOFFS["direction"])).round(1)
        ko_summary["substrate_hits"] = n(sub_hits)
        ko_summary["network_substrates"] = n(layer)
        for lt in ["KO + E3", "KO only", "E3 only"]:
            col = f"network_{lt.replace(' + ', '_and_').replace(' ', '_')}"
            ko_summary[col] = n(layer, layer["link_type"] == lt)
            counts.append(col)
        top_level = int(layer_ev["n_evidence"].max()) if len(layer_ev) else 1
        ko_summary[f"network_substrates_{top_level}_evidence"] = n(layer_ev, layer_ev["n_evidence"] == top_level)
        counts.append(f"network_substrates_{top_level}_evidence")
        if not chains.empty:
            ko_summary["chains"] = n(chains)
            counts.append("chains")
            if "chain_evidence" in chains.columns:
                ko_summary["chains_max_evidence"] = n(chains, chains["chain_evidence"] == chains["chain_evidence"].max())
                counts.append("chains_max_evidence")
        ko_summary[counts] = ko_summary[counts].fillna(0).astype(int)
        ko_summary = ko_summary.reset_index()
        out.table(ko_summary, "8", "KO_summary.csv",
                  "One row per KO: knockdown (protein/RNA/double-KO), hits vs chance, network size, evidence")

        # 8.3 run record
        self.manifest["counts"] = {"proteins": int(self.logfc.shape[0]), "KOs": len(self.ko_order),
                                   "E3_hits": len(e3_hits), "substrate_hits": len(sub_hits),
                                   "network_substrates": len(layer), "chains": 0 if chains.empty else len(chains),
                                   "STRING_edges": len(self.edges)}
        self.out.write_index()
        self.chains, self.ko_info = chains, ko_info

    # ======================================== Appendix A ========================================
    def audit_ko(self, ko, drawn_only=False):
        """Every node of one KO network with its statistics re-read from the three raw DE files."""
        c = self.cfg
        e3_net = self.e3_ev[self.e3_ev["KO"] == ko]
        sub_net = self.layer_ev[self.layer_ev["KO"] == ko]
        if drawn_only:
            sub_net = sub_net[sub_net["drawn_in_rings_view"]]
        members = pd.concat([
            pd.DataFrame({"role": "E2 (KO)", "gene": [self.ko_gene[ko]]}),
            pd.DataFrame({"role": "E3", "gene": e3_net["gene"].to_numpy(), "STRING_score_KO": e3_net["STRING_score_KO"].to_numpy()}),
            pd.DataFrame({"role": "substrate", "gene": sub_net["gene"].to_numpy(),
                          "STRING_score_KO": sub_net["STRING_score_KO"].to_numpy(), "link_type": sub_net["link_type"].to_numpy(),
                          "home_E3": sub_net["home_E3"].to_numpy(), "ring_E3_links": sub_net["ring_E3_links"].to_numpy(),
                          "drawn_in_rings_view": sub_net["drawn_in_rings_view"].to_numpy()}),
        ], ignore_index=True)
        acc = self.gene_of.rename("gene").rename_axis("protein").reset_index()
        acc["protein"] = acc["protein"].astype(str)
        audit = members.merge(acc, on="gene", how="left")
        prot = raw_ko_stats(c.PROT_DE_FILE, ko, "prot_", c.DE_SUFFIX_PATTERN)
        audit = audit.merge(prot, left_on="protein", right_index=True, how="left")
        if self.rna_ready:
            rna_raw = raw_ko_stats(c.RNA_DE_FILE, self.rna_ko_map[ko], "rna_", c.DE_SUFFIX_PATTERN)
            if len(rna_raw):
                audit = audit.merge(rna_raw, left_on="gene", right_index=True, how="left")
        if self.dko_ready:
            comp = self.dko_info.set_index("KO").at[ko, "DKO_comparison"]
            dko_raw = raw_ko_stats(c.DKO_DE_FILE, comp, "dko_", c.DE_SUFFIX_PATTERN)
            if len(dko_raw):
                audit = audit.merge(dko_raw, left_on="protein", right_index=True, how="left")
        shown = pd.concat([e3_net, sub_net])[["gene", "protein"] + [col for col in ["RNA_call", "DKO_call", "n_evidence"]
                                                                   if col in e3_net.columns]]
        shown = shown.assign(protein=shown["protein"].astype(str), used_in_network=True)
        audit = audit.merge(shown, on=["gene", "protein"], how="left")
        audit["used_in_network"] = audit["used_in_network"].eq(True) | audit["role"].eq("E2 (KO)")

        used = pd.concat([e3_net, sub_net])[["gene", "protein", "log2FC", "P.Value"]].assign(protein=lambda d: d["protein"].astype(str))
        cmp = used.merge(prot, left_on="protein", right_index=True, how="left")
        ok = np.isclose(cmp["log2FC"], cmp["prot_log2FC"]) & np.isclose(cmp["P.Value"], cmp["prot_P.Value"])
        print(f"{ko} KO: {len(e3_net)} E3s, {len(sub_net)} substrates"
              f"{' (drawn in the rings view)' if drawn_only else ' (all linked)'}")
        print(f"Pipeline protein values equal the raw {os.path.basename(c.PROT_DE_FILE)}: {ok.sum()} of {len(cmp)}"
              + ("" if ok.all() else f"  -> differ: {', '.join(cmp.loc[~ok, 'gene'])}"))
        role_order = {"E2 (KO)": 0, "E3": 1, "substrate": 2}
        audit = (audit.assign(_r=audit["role"].map(role_order)).sort_values(["_r", "prot_P.Value"], na_position="last")
                      .drop(columns="_r").reset_index(drop=True))
        self.out.table(audit, "A", f"audit_{ko}.csv", f"Audit of the {ko} KO network against the raw DE files")
        return audit

    def appendix_audit(self):
        header("Appendix A. Audit of ZOOM_KO against the raw input files")
        if self.cfg.ZOOM_KO in self.ko_order:
            self.audit_ko(self.cfg.ZOOM_KO)

    def appendix_no_ring_figures(self):
        """Step-7 network figures without the scRNA ring (node size already counts the scRNA evidence)."""
        c = self.cfg
        header("Step-7 network figures without the scRNA ring")
        with self.fig.mode(rna_rings=False):
            for key, method, name, size_all, size_one in NETWORK_VIEWS:
                fn = getattr(self.fig, method)
                for ko in c.NO_RING_KOS:
                    fn(self.layer_ev, self.e3_ev, self.pairs, kos=[ko], cols=1,
                       save=("7", f"fig_network_{key}_{ko}_noRing.pdf",
                             f"{name}, {ko} KO, node size = lines of evidence (no scRNA ring)"), **size_one)
                if c.NO_RING_ALL_KOS:
                    fn(self.layer_ev, self.e3_ev, self.pairs, cols=4, title=f"{name}  |  node size = lines of evidence",
                       save=("7", f"fig_network_{key}_allKOs_noRing.pdf",
                             f"{name}, all KOs, node size = lines of evidence (no scRNA ring)"), **size_all)
        self.out.write_index()

    # ======================================== Part 9 ========================================
    def _load_bulk(self):
        """9.1 Bulk Perturb-MS (USE_BULK only): match proteins and KOs, knockdown QC."""
        c, out = self.cfg, self.out
        bulk, bulk_fc, bulk_p, bulk_fdr = read_bulk(c.BULK_FILE, c.BULK_SHEET)
        bulk_match = match_bulk(bulk, self.logfc.index, self.gene_of.reindex(self.logfc.index).to_numpy())
        bulk_ko = {ko: c.BULK_KO_MAP.get(ko, self.ko_to_gene(ko)) for ko in self.ko_order}   # proteome KO -> bulk comparison
        bulk_long = bulk_long_table(bulk_match, bulk_ko, bulk_fc, bulk_p, bulk_fdr)
        bulk_qc = bulk_knockdown(bulk, bulk_fc, bulk_p, bulk_fdr, bulk_ko, self.ko_to_gene)

        print(f"Bulk table: {len(bulk):,} protein groups x {bulk_fc.shape[1]} KO comparisons")
        print("Single-KO proteins matched to bulk:", bulk_match["matched_by"].value_counts().to_dict(),
              f"-> {(bulk_match['bulk_row'] >= 0).mean():.1%}")
        print("Proteome KOs without a bulk comparison:", bulk_qc.loc[~bulk_qc["in_bulk"], "KO"].tolist() or "none")
        print("Bulk comparisons not used:", sorted(set(bulk_fc.columns) - set(bulk_ko.values())) or "none")
        qc = bulk_qc[bulk_qc["in_bulk"]]
        print(f"KO protein lower in its own bulk KO (P < 0.05): {(qc['bulk_QC'] == 'knocked down').sum()} of {len(qc)}")
        for status in ["not lower in KO", "KO protein not quantified in bulk"]:
            s = qc[qc["bulk_QC"] == status]
            if len(s):
                print(f"  {status}:", ", ".join(f"{k} (log2FC {f:.2f}, P = {p:.2g})" if np.isfinite(p) else k for k, f, p in
                                                s[["KO", "KO_protein_bulk_log2FC", "KO_protein_bulk_P"]].itertuples(index=False)))
        s = qc[qc["shared_group"]]
        if len(s):
            print("  measured only in a protein group shared with other genes:",
                  ", ".join(f"{k} ({g})" for k, g in s[["KO", "KO_protein_group_genes"]].itertuples(index=False)))
        out.table(bulk_match.drop(columns="bulk_row"), "9", "bulk_protein_matching.csv",
                  "Single-KO protein -> bulk protein group, and how it was matched")
        out.table(bulk_qc, "9", "QC_knockdown_bulk.csv", "Each KO gene's own protein in its own bulk comparison")
        out.table(bulk_long, "9", "bulk_long_single_KO_proteins.csv.gz", "Bulk statistics for every matched single-KO protein in every KO")
        return bulk_long

    def part9_combined_evidence(self):
        """PPI (+ bulk Perturb-MS with USE_BULK) added to the step 6-7 evidence; node size = lines of evidence.
        Works on copies of the step-7 tables; nothing earlier is changed."""
        c, out, fig, pairs = self.cfg, self.out, self.fig, self.pairs
        header("Part 9. Combined evidence: + PPI" + (" and bulk Perturb-MS" if c.USE_BULK else ""))
        if c.USE_BULK:
            bulk_long = self._load_bulk()
        else:
            bulk_long = None
            print("Bulk Perturb-MS is off (USE_BULK = False): the bulk file is not read, and Parts 9-10 count "
                  "single-KO MS, PPI, scRNA and double-KO MS.")

        # 9.2 lines of evidence per node
        line_cols = {"single-KO MS": "ev_MS_single", "PPI": "ev_PPI", "scRNA": "ev_RNA", "double-KO MS": "ev_MS_double"}
        if c.USE_BULK:
            line_cols["bulk MS"] = "ev_bulk"
        ev9_cols = list(line_cols.values())
        n9 = len(ev9_cols)
        cmb = lambda table, partners: combined_evidence(table, partners, pairs, ev9_cols, bulk_long,
                                                        c.BULK_P_CUTOFF, c.BULK_MIN_LOG2FC)
        e3_cmb = cmb(self.e3_ev, self.layer_ev)        # E3: linked to the KO gene or to a network substrate
        sub_cmb = cmb(self.sub_ev, self.e3_ev)         # substrate: linked to the KO gene or to an E3 hit
        layer_cmb = cmb(self.layer_ev, self.e3_ev)
        dub_cmb = cmb(self.dub_ev, self.e3_ev)

        keep9 = lambda t, base: t[base + [col for col in RNA_COLS + DKO_COLS + BULK_COLS + ev9_cols + ["n_evidence"]
                                          if col in t.columns]]
        out.table(keep9(e3_cmb, HIT_COLS), "9", "E3_hits_combined_evidence.csv", f"Layer 1 E3 hits with {n9} lines of evidence")
        out.table(keep9(sub_cmb, HIT_COLS), "9", "substrate_hits_combined_evidence.csv",
                  f"Layer 2 substrate hits with {n9} lines of evidence")
        out.table(keep9(layer_cmb, LAYER_COLS), "9", "network_substrates_combined_evidence.csv",
                  f"Layer 3 network substrates with {n9} lines of evidence")
        out.table(keep9(dub_cmb, HIT_COLS), "9", "DUB_substrate_hits_combined_evidence.csv",
                  f"DUB-KO substrate hits with {n9} lines of evidence")

        ev_lines = pd.DataFrame({name: [int(t[col].sum()) for t in (e3_cmb, sub_cmb, layer_cmb)] for name, col in line_cols.items()},
                                index=["E3 hits (layer 1)", "substrate hits (layer 2)", "network substrates (layer 3)"]).T
        ev_lines.columns.name = "nodes with this line"
        ev_levels = pd.DataFrame({"E3 hits (layer 1)": e3_cmb["n_evidence"].value_counts(),
                                  "substrate hits (layer 2)": sub_cmb["n_evidence"].value_counts(),
                                  "network substrates (layer 3)": layer_cmb["n_evidence"].value_counts()}
                                 ).reindex(range(1, n9 + 1)).fillna(0).astype(int)
        ev_levels.index = [f"{k} of {n9} lines" for k in ev_levels.index]
        if c.USE_BULK:
            print("Bulk calls, substrate hits:", sub_cmb["BULK_call"].value_counts().to_dict())
        print(f"Without PPI support (kept in the tables, not drawn when REQUIRE_PPI): E3 hits {int((~e3_cmb['ev_PPI']).sum())} of "
              f"{len(e3_cmb)}, substrate hits {int((~sub_cmb['ev_PPI']).sum()):,} of {len(sub_cmb):,}")
        out.table(ev_lines, "9", "evidence_lines_summary.csv", "Number of nodes supported by each line of evidence, per layer", index=True)
        out.table(ev_levels, "9", "evidence_levels_summary.csv", f"Number of nodes per evidence level (1-{n9}), per layer", index=True)
        show(ev_lines)
        show(ev_levels)

        # 9.3 figures: no scRNA ring (node size includes it); with REQUIRE_PPI only nodes with single-KO MS + PPI
        ev_names = (["single-KO MS", "PPI"] + (["scRNA"] if "RNA_call" in layer_cmb.columns else [])
                    + (["double-KO MS"] if "DKO_call" in layer_cmb.columns else []) + (["bulk MS"] if c.USE_BULK else []))
        n_lines = len(ev_names)
        floor = 2 if c.REQUIRE_PPI else 1
        pick = (lambda t: t[t["ev_PPI"]]) if c.REQUIRE_PPI else (lambda t: t)
        e3_fig, sub_fig, layer_fig, dub_fig = pick(e3_cmb), pick(sub_cmb), pick(layer_cmb), pick(dub_cmb)
        note = f"node size = lines of evidence ({', '.join(ev_names)})" + ("; minimum = single-KO MS + PPI" if c.REQUIRE_PPI else "")
        for label, tab in [("E3 hits", e3_fig), ("substrate hits", sub_fig)]:
            print(f"\n{label} drawn: number of nodes per evidence level")
            print(pd.crosstab(tab["KO"], tab["n_evidence"]).reindex([k for k in self.ko_order if k in set(tab["KO"])]).to_string())

        size_legend = lambda data: evidence_size_column(c.COMBINED_SIZES, range(floor, n_lines + 1), n_lines, ev_names,
                                                        "single-KO MS + PPI" if c.REQUIRE_PPI else None)
        with fig.mode(rna_rings=False, evidence_sizes=c.COMBINED_SIZES, size_legend=size_legend):
            fig.plot_hub_panels(e3_fig, cols=4, panel_size=3.2, title=f"Layer 1: E3 ligases {describe(c.E3_CUTOFFS)}  |  {note}",
                                save=("9", "fig_E3_hubs_combined_evidence.pdf",
                                      f"Layer 1: E3 hits, node size = lines of evidence (1-{n_lines})"))
            fig.plot_hub_panels(sub_fig, top_n=c.SUB_TOP_N_PLOT, cols=4, panel_size=3.6,
                                title=f"Layer 2: non-E3 proteins {describe(c.SUB_CUTOFFS)}  |  {note}",
                                save=("9", "fig_substrate_hubs_combined_evidence.pdf",
                                      f"Layer 2: substrates, node size = lines of evidence (1-{n_lines})"))
            fig.plot_hub_panels(dub_fig, top_n=c.SUB_TOP_N_PLOT, cols=3, panel_size=3.6,
                                title=f"DUB KOs: non-E3 proteins {describe(self.dub_cutoffs)}  |  {note}",
                                save=("9", "fig_DUB_substrate_hubs_combined_evidence.pdf",
                                      f"DUB KOs, node size = lines of evidence (1-{n_lines})"))
            fig.plot_network_views(layer_fig, e3_fig, pairs, step="9", stage=note)

        # 9.4 candidate chains with the Part 9 evidence
        chains_cmb = support_chains(layer_cmb, e3_cmb, pairs)
        if chains_cmb.empty:
            print("No KO -> E3 -> substrate chain at these settings.")
        else:
            extra = [col for col in ["BULK_log2FC", "BULK_P", "BULK_call", "ev_PPI", "ev_bulk"] if col in layer_cmb.columns]
            chains_cmb = add_chain_columns(chains_cmb, e3_cmb, layer_cmb, extra)
            print(f"{len(chains_cmb):,} KO -> E3 -> substrate chains")
            print(pd.crosstab(chains_cmb["KO"], chains_cmb["chain_evidence"])
                    .reindex([k for k in self.ko_order if k in set(chains_cmb["KO"])]).to_string())
            out.table(chains_cmb, "9", "candidate_chains_combined_evidence.csv",
                      f"Every KO -> E3 -> substrate chain with {n9} lines of evidence for both nodes, ranked")
        out.write_index()
        self.e3_cmb, self.sub_cmb, self.layer_cmb, self.dub_cmb = e3_cmb, sub_cmb, layer_cmb, dub_cmb

    # ======================================== Part 10 ========================================
    def part10_rna_filter(self):
        """Perturb-seq as a filter: only nodes whose RNA call is in RNA_FILTER_KEEP stay; the network is rebuilt
        from them (step-5 rules) and the evidence recounted. Works on copies of the Part 9 tables."""
        c, out, fig, pairs = self.cfg, self.out, self.fig, self.pairs
        header("Part 10. Perturb-seq as a filter")
        if not self.rna_ready:
            print("Part 10 needs the Perturb-seq calls of step 6 (RNA_DE_FILE was not found): skipped.")
            return
        if not set(c.RNA_FILTER_KEEP) <= set(RNA_CALLS):
            raise ValueError(f"RNA_FILTER_KEEP can only contain {RNA_CALLS}")
        if c.RNA_FILTER_STAT not in ("P", "FDR"):
            raise ValueError('RNA_FILTER_STAT must be "P" or "FDR"')

        # 10.1 filter the nodes, rebuild the network, count what was removed
        e3_in, sub_in, layer_in, dub_in = self.e3_cmb, self.sub_cmb, self.layer_cmb, self.dub_cmb
        if c.RNA_FILTER_STAT == "FDR":
            e3_in, sub_in, layer_in, dub_in = (rna_call_fdr(t, c.RNA_FILTER_FDR_CUTOFF, c.RNA_MIN_LOG2FC, c.RNA_MIN_MEAN)
                                               for t in (e3_in, sub_in, layer_in, dub_in))
        rf_crit = f" (RNA FDR < {c.RNA_FILTER_FDR_CUTOFF})" if c.RNA_FILTER_STAT == "FDR" else ""    # shown in the figure titles
        rf_lines = {"single-KO MS": "ev_MS_single", "PPI": "ev_PPI", "scRNA": "ev_RNA"}       # lines of evidence for node size
        if self.dko_ready:
            rf_lines["double-KO MS"] = "ev_MS_double"
        if c.USE_BULK:
            rf_lines["bulk MS"] = "ev_bulk"
        line_cols = list(rf_lines.values())
        keep = c.RNA_FILTER_KEEP

        e3_pass = e3_in[rna_supported(e3_in, keep)] if c.RNA_FILTER_E3 else e3_in
        sub_pass = sub_in[rna_supported(sub_in, keep)]
        dub_pass = dub_in[rna_supported(dub_in, keep)]
        layer_rf = build_layers(sub_pass, e3_pass, pairs, self.ko_order, top_n=c.LAYER_TOP_N, direct_first=c.LAYER_DIRECT_FIRST)
        layer_rf = recount_evidence(layer_rf, e3_pass, pairs, line_cols)    # every network substrate has PPI by construction
        e3_rf = recount_evidence(e3_pass, layer_rf, pairs, line_cols)       # E3: linked to the KO gene or to a remaining substrate
        sub_rf = recount_evidence(sub_pass, e3_pass, pairs, line_cols)      # substrate: linked to the KO gene or to a remaining E3
        dub_rf = recount_evidence(dub_pass, e3_pass, pairs, line_cols)
        rf_pick = (lambda t: t[t["ev_PPI"]]) if c.RNA_FILTER_REQUIRE_PPI else (lambda t: t)
        e3_rf_drawn, sub_rf_drawn, dub_rf_drawn = rf_pick(e3_rf), rf_pick(sub_rf), rf_pick(dub_rf)

        eliminated = pd.concat([removed_nodes(e3_in, e3_rf, "E3 hit", keep, c.RNA_FILTER_E3),
                                removed_nodes(sub_in, sub_rf, "substrate hit", keep),
                                removed_nodes(layer_in, layer_rf, "network substrate", keep),
                                removed_nodes(dub_in, dub_rf, "DUB substrate hit", keep)], ignore_index=True)

        # nodes per layer before and after the filter, by reason ("with PPI" = what the Part 9/10 figures draw)
        layers = {"E3 hits (layer 1)": (e3_in, ppi_support(e3_in, layer_in, pairs), e3_rf, "E3 hit"),
                  "substrate hits (layer 2)": (sub_in, ppi_support(sub_in, e3_in, pairs), sub_rf, "substrate hit"),
                  "network substrates (layer 3)": (layer_in, np.ones(len(layer_in), bool), layer_rf, "network substrate"),
                  "DUB substrate hits": (dub_in, ppi_support(dub_in, e3_in, pairs), dub_rf, "DUB substrate hit")}
        rows = {}
        for name, (before, before_ppi, after, key) in layers.items():
            why = eliminated.loc[eliminated["layer"] == key, "reason"].value_counts()
            rows[name] = {"before": len(before), "before, with PPI": int(before_ppi.sum()),
                          **{f"removed: {call}": int(why.get(f"RNA: {call}", 0)) for call in RNA_CALLS if call not in keep},
                          "removed: no STRING link left": int(why.get("no STRING link left (its E3s were removed)", 0)),
                          "after": len(after), "after, with PPI": int(after["ev_PPI"].sum())}
        rf_summary = pd.DataFrame(rows).T
        rf_levels = pd.DataFrame({name: t["n_evidence"].value_counts() for name, t in
                                  [("E3 hits (layer 1)", e3_rf), ("substrate hits (layer 2)", sub_rf),
                                   ("network substrates (layer 3)", layer_rf)]}
                                 ).reindex(range(1, len(rf_lines) + 1)).fillna(0).astype(int)
        rf_levels.index = [f"{k} of {len(rf_lines)} lines" for k in rf_levels.index]

        rf_keep_cols = lambda t, base: t[base + [col for col in RNA_COLS + ["RNA_call_P"] + DKO_COLS + BULK_COLS
                                                 + line_cols + ["n_evidence"] if col in t.columns]]
        print(f"Starting tables: Part 9; RNA calls kept: {', '.join(keep)}; E3s filtered: {c.RNA_FILTER_E3}")
        print(f"Lines of evidence left for node size: {', '.join(rf_lines)}")
        if c.RNA_FILTER_STAT == "FDR":
            moved = sub_in[sub_in["RNA_call_P"].eq("RNA same direction") & sub_in["RNA_call"].eq("RNA not changed")]
            print(f"RNA changed = FDR < {c.RNA_FILTER_FDR_CUTOFF} (step 6 uses P < {c.RNA_P_CUTOFF}): {len(moved):,} substrate "
                  f"hits move from 'RNA same direction' to 'RNA not changed'")
        else:
            print(f"RNA changed = P < {c.RNA_P_CUTOFF} (the step-6 call)")
        rf_lost_ppi = e3_rf[ppi_support(e3_pass, layer_in, pairs) & ~e3_rf["ev_PPI"].to_numpy()]
        if len(rf_lost_ppi):
            print(f"{len(rf_lost_ppi)} E3 hit(s) pass the RNA filter but lose PPI support (their only STRING partners were "
                  f"removed); kept in the tables, not drawn" + (" when RNA_FILTER_REQUIRE_PPI" if c.RNA_FILTER_REQUIRE_PPI else ""))
        out.table(rf_keep_cols(e3_rf, HIT_COLS), "10", "E3_hits_RNA_filtered.csv",
                  "Layer 1 E3 hits that pass the scRNA filter, recounted evidence")
        out.table(rf_keep_cols(sub_rf, HIT_COLS), "10", "substrate_hits_RNA_filtered.csv",
                  "Layer 2 substrate hits that pass the scRNA filter")
        out.table(rf_keep_cols(layer_rf, LAYER_COLS), "10", "network_substrates_RNA_filtered.csv",
                  "Layer 3 network rebuilt from the nodes that pass the scRNA filter")
        out.table(rf_keep_cols(dub_rf, HIT_COLS), "10", "DUB_substrate_hits_RNA_filtered.csv",
                  "DUB-KO substrate hits that pass the scRNA filter")
        out.table(eliminated, "10", "eliminated_nodes.csv", "Every node removed by the scRNA filter, with its RNA statistics and the reason")
        out.table(rf_summary, "10", "RNA_filter_summary.csv", "Nodes per layer before and after the scRNA filter, by reason", index=True)
        out.table(rf_levels, "10", "evidence_levels_RNA_filtered.csv", "Nodes per evidence level after the scRNA filter", index=True)
        show(rf_summary)
        show(rf_levels)

        # 10.2 figures of the filtered network; the minimum node = lines every drawn node has
        rf_names = list(rf_lines)
        rf_base = (["single-KO MS"] + (["PPI"] if c.RNA_FILTER_REQUIRE_PPI else [])
                   + (["scRNA"] if set(keep) == {"RNA not changed"} else []))
        rf_floor = len(rf_base)
        rf_note = (f"scRNA filter: kept = {', '.join(keep)}{rf_crit}  |  node size = lines of evidence ({', '.join(rf_names)})"
                   + (f"; minimum = {' + '.join(rf_base)}" if rf_floor > 1 else ""))
        for label, tab in [("E3 hits", e3_rf_drawn), ("substrate hits", sub_rf_drawn)]:
            print(f"\n{label} drawn after the scRNA filter: number of nodes per evidence level")
            print(pd.crosstab(tab["KO"], tab["n_evidence"]).reindex([k for k in self.ko_order if k in set(tab["KO"])]).to_string())

        size_legend = lambda data: evidence_size_column(c.COMBINED_SIZES, range(rf_floor, len(rf_names) + 1), len(rf_names),
                                                        rf_names, " + ".join(rf_base) if rf_floor > 1 else None)
        with fig.mode(rna_rings=False, evidence_sizes=c.COMBINED_SIZES, size_legend=size_legend):
            for tab, kw in [
                    (e3_rf_drawn, dict(cols=4, panel_size=3.2, title=f"Layer 1: E3 ligases {describe(c.E3_CUTOFFS)}  |  {rf_note}",
                                       save=("10", "fig_E3_hubs_RNA_filtered.pdf", "Layer 1: E3 hits that pass the scRNA filter"))),
                    (sub_rf_drawn, dict(top_n=c.SUB_TOP_N_PLOT, cols=4, panel_size=3.6,
                                        title=f"Layer 2: non-E3 proteins {describe(c.SUB_CUTOFFS)}  |  {rf_note}",
                                        save=("10", "fig_substrate_hubs_RNA_filtered.pdf", "Layer 2: substrates that pass the scRNA filter"))),
                    (dub_rf_drawn, dict(top_n=c.SUB_TOP_N_PLOT, cols=3, panel_size=3.6,
                                        title=f"DUB KOs: non-E3 proteins {describe(self.dub_cutoffs)}  |  {rf_note}",
                                        save=("10", "fig_DUB_substrate_hubs_RNA_filtered.pdf", "DUB KOs: substrates that pass the scRNA filter")))]:
                if len(tab):
                    fig.plot_hub_panels(tab, **kw)
                else:
                    print(f"Nothing left to draw for {kw['save'][1]}")
            fig.plot_network_views(layer_rf, e3_rf_drawn, pairs, step="10", stage=rf_note)

        # 10.3 chains, Cytoscape tables, per-KO before/after overview
        chains_rf = support_chains(layer_rf, e3_rf, pairs)
        if chains_rf.empty:
            print("No KO -> E3 -> substrate chain is left after the scRNA filter.")
        else:
            extra = [col for col in ["BULK_log2FC", "BULK_P", "BULK_call", "ev_PPI", "ev_bulk"] if col in layer_rf.columns]
            chains_rf = add_chain_columns(chains_rf, e3_rf, layer_rf, extra)
            print(f"{len(chains_rf):,} KO -> E3 -> substrate chains after the scRNA filter "
                  f"({chains_rf['substrate'].nunique():,} substrates, {chains_rf['KO'].nunique()} KOs)")
            print(pd.crosstab(chains_rf["KO"], chains_rf["chain_evidence"])
                    .reindex([k for k in self.ko_order if k in set(chains_rf["KO"])]).to_string())
            out.table(chains_rf, "10", "candidate_chains_RNA_filtered.csv",
                      "Every KO -> E3 -> substrate chain whose E3 and substrate pass the scRNA filter, ranked")

        nodes_rf, edges_rf = network_tables(layer_rf, e3_rf_drawn, pairs, self.ko_info)
        out.table(nodes_rf, "10", "network_nodes_RNA_filtered.csv", "Cytoscape node table of the scRNA-filtered networks")
        out.table(edges_rf, "10", "network_edges_RNA_filtered.csv", "Cytoscape edge table of the scRNA-filtered networks")

        per_ko = lambda t: t.groupby("KO").size() if len(t) else pd.Series(dtype=int)
        rf_per_ko = pd.DataFrame({"E3 with PPI, before": per_ko(e3_in[ppi_support(e3_in, layer_in, pairs)]),
                                  "E3 with PPI, after": per_ko(e3_rf[e3_rf["ev_PPI"]]),
                                  "network substrates, before": per_ko(layer_in),
                                  "network substrates, after": per_ko(layer_rf),
                                  "chains, before": per_ko(self.chains),
                                  "chains, after": per_ko(chains_rf)}).reindex(self.ko_order).fillna(0).astype(int)
        rf_per_ko.index.name = "KO"
        out.table(rf_per_ko, "10", "per_KO_before_after_RNA_filter.csv",
                  "Per KO: E3s, network substrates and chains before and after the scRNA filter", index=True)
        show(rf_per_ko)
        out.write_index()

    # ======================================== run record ========================================
    def finish(self):
        """Write outputs_index.csv and complete run_manifest.json."""
        index = self.out.write_index()
        self.manifest.update({"finished": datetime.now().isoformat(timespec="seconds"), "n_outputs": len(index)})
        st.write_manifest(self.manifest, self.run_dir)
        print(f"\n{len(index)} files written to {os.path.relpath(self.run_dir, self.root)} (see outputs_index.csv):")
        print(index.groupby("folder")["type"].value_counts().unstack(fill_value=0).to_string())
