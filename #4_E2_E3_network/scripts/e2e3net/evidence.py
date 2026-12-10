"""Independent evidence for each node: Perturb-seq, double-KO Perturb-MS, bulk Perturb-MS and STRING (PPI);
plus the Perturb-seq filter of Part 10."""
import re

import numpy as np
import pandas as pd

from .de_tables import read_de_matrices

RNA_COLS = ["RNA_log2FC", "RNA_P", "RNA_FDR", "RNA_mean", "RNA_call"]
DKO_COLS = ["DKO_comparison", "DKO_log2FC", "DKO_P", "DKO_FDR", "DKO_call"]
EV_COLS = ["ev_MS_single", "ev_RNA", "ev_MS_double", "n_evidence"]
BULK_COLS = ["BULK_KO", "BULK_log2FC", "BULK_P", "BULK_FDR", "BULK_call"]
RNA_CALLS = ["RNA not changed", "RNA same direction", "RNA too low", "no RNA data"]


# ---------------------------------------- Perturb-seq (step 6) ----------------------------------------
def load_perturbseq(path, genes, ko_order, ko_to_gene, suffix_pattern, feature_exclude, rna_ko_map):
    """Perturb-seq statistics for the proteome genes, in long form keyed by (proteome KO, gene).

    Returns (long table, proteome KO -> Perturb-seq KO, knockdown QC table, matrix shape, share of genes found)."""
    mats, _ = read_de_matrices(path, ("log2FC", "P.Value", "FDR", "Mean_NTC", "Mean_KO"), suffix_pattern,
                               drop_rows=feature_exclude)
    r_fc, r_p, r_fdr = mats["log2FC"], mats["P.Value"], mats["FDR"]
    r_mean = np.fmax(mats["Mean_NTC"], mats["Mean_KO"])                 # higher of NTC and KO
    ko_map = {ko: rna_ko_map.get(ko, ko_to_gene(ko)) for ko in ko_order}
    genes = pd.Index(pd.unique(pd.Series(genes, dtype=object).dropna()))
    keep = genes[genes.isin(r_fc.index)]
    rna_long = pd.concat([pd.DataFrame({"KO": ko, "gene": keep,
                                        "RNA_log2FC": r_fc.loc[keep, r].to_numpy(),
                                        "RNA_P": r_p.loc[keep, r].to_numpy(),
                                        "RNA_FDR": r_fdr.loc[keep, r].to_numpy(),
                                        "RNA_mean": r_mean.loc[keep, r].to_numpy()})
                          for ko, r in ko_map.items() if r in r_fc.columns], ignore_index=True)
    kd = pd.DataFrame([(ko, r, r in r_fc.columns,
                        r_fc.at[ko_to_gene(ko), r] if r in r_fc.columns and ko_to_gene(ko) in r_fc.index else np.nan,
                        r_p.at[ko_to_gene(ko), r] if r in r_p.columns and ko_to_gene(ko) in r_p.index else np.nan)
                       for ko, r in ko_map.items()],
                      columns=["KO", "RNA_KO", "in_PerturbSeq", "KO_gene_RNA_log2FC", "KO_gene_RNA_P"])
    kd["knocked_down_RNA"] = (kd["KO_gene_RNA_log2FC"] < 0) & (kd["KO_gene_RNA_P"] < 0.05)
    return rna_long, ko_map, kd, r_fc.shape, len(keep) / max(len(genes), 1)


def rna_call(t, stat, cutoff, min_log2fc, min_mean):
    """RNA call relative to the protein direction: 'RNA same direction' when RNA `stat` (RNA_P or RNA_FDR) <
    `cutoff`, same sign as the protein and |RNA log2FC| >= `min_log2fc`; otherwise 'RNA not changed' for a
    detected gene (mean >= `min_mean`), 'RNA too low', or 'no RNA data'."""
    same_dir = ((t[stat] < cutoff) & (np.sign(t["RNA_log2FC"]) == np.sign(t["log2FC"]))
                & (t["RNA_log2FC"].abs() >= min_log2fc))
    return np.select([t["RNA_P"].isna().to_numpy(), same_dir.to_numpy(), (t["RNA_mean"] >= min_mean).to_numpy()],
                     ["no RNA data", "RNA same direction", "RNA not changed"], default="RNA too low")


def add_rna(hits, rna_long, p_cutoff, min_log2fc, min_mean):
    """Hits + Perturb-seq columns (same KO and gene) + the RNA call relative to the protein direction."""
    h = hits.drop(columns=[c for c in RNA_COLS if c in hits.columns]).merge(rna_long, on=["KO", "gene"], how="left")
    h["RNA_call"] = rna_call(h, "RNA_P", p_cutoff, min_log2fc, min_mean)
    return h


# ---------------------------------------- double-KO Perturb-MS (step 7) ----------------------------------------
def load_double_ko(path, proteins, ko_order, accessions_of_gene, ko_to_gene, suffix_pattern, dko_ko_map, dko_suffix):
    """Double-KO statistics for the single-KO proteins, in long form keyed by (proteome KO, protein).

    Returns (long table, per-KO comparison table, all comparisons in the file, share of proteins found)."""
    mats, _ = read_de_matrices(path, ("log2FC", "P.Value", "FDR", "N_valid_KO"), suffix_pattern)
    d_fc, d_p, d_fdr, d_n = mats["log2FC"], mats["P.Value"], mats["FDR"], mats["N_valid_KO"]
    ko_map = {ko: dko_ko_map.get(ko, ko_to_gene(ko) + dko_suffix) for ko in ko_order}
    proteins = pd.Index(pd.unique(pd.Series(proteins, dtype=object).astype(str)))
    keep = proteins[proteins.isin(d_fc.index)]
    dko_long = pd.concat([pd.DataFrame({"KO": ko, "protein": keep, "DKO_comparison": c,
                                        "DKO_log2FC": d_fc.loc[keep, c].to_numpy(),
                                        "DKO_P": d_p.loc[keep, c].to_numpy(),
                                        "DKO_FDR": d_fdr.loc[keep, c].to_numpy()})
                          for ko, c in ko_map.items() if c in d_fc.columns], ignore_index=True)
    rows = []
    for ko, c in ko_map.items():
        have = c in d_fc.columns
        accs = [a for a in accessions_of_gene.get(ko_to_gene(ko), []) if a in d_fc.index]
        own = (d_p.loc[accs, c].idxmin() if have and accs and d_p.loc[accs, c].notna().any() else None)
        rows.append((ko, c, have, d_n[c].max() if have else np.nan, own,
                     d_fc.at[own, c] if own else np.nan, d_p.at[own, c] if own else np.nan))
    info = pd.DataFrame(rows, columns=["KO", "DKO_comparison", "in_doubleKO", "DKO_n_cells",
                                       "KO_protein", "KO_protein_DKO_log2FC", "KO_protein_DKO_P"])
    info["knocked_down_DKO"] = (info["KO_protein_DKO_log2FC"] < 0) & (info["KO_protein_DKO_P"] < 0.05)
    return dko_long, info, list(d_fc.columns), len(keep) / max(len(proteins), 1)


def add_dko(hits, dko_long, p_cutoff, min_log2fc):
    """Hits + double-KO columns (same KO and protein) + the double-KO call relative to the protein direction."""
    h = hits.drop(columns=[c for c in DKO_COLS if c in hits.columns])
    h["protein"] = h["protein"].astype(str)
    h = h.merge(dko_long, on=["KO", "protein"], how="left")
    sig = (h["DKO_P"] < p_cutoff) & (h["DKO_log2FC"].abs() >= min_log2fc)
    same = np.sign(h["DKO_log2FC"]) == np.sign(h["log2FC"])
    h["DKO_call"] = np.select([h["DKO_P"].isna().to_numpy(), (sig & same).to_numpy(), (sig & ~same).to_numpy()],
                              ["no double-KO data", "DKO same direction", "DKO opposite direction"],
                              default="DKO not changed")
    return h


def add_evidence(hits, dko_long, p_cutoff, min_log2fc):
    """Count independent lines of evidence per node (1-3): single-KO MS (always, the node is a hit),
    Perturb-seq 'RNA not changed', double-KO 'same direction'. Missing data sets simply add nothing."""
    h = (add_dko(hits, dko_long, p_cutoff, min_log2fc) if dko_long is not None
         else hits.drop(columns=[c for c in DKO_COLS if c in hits.columns]))
    h = h.drop(columns=[c for c in EV_COLS if c in h.columns])
    h["ev_MS_single"] = True
    h["ev_RNA"] = h["RNA_call"].eq("RNA not changed") if "RNA_call" in h.columns else False
    h["ev_MS_double"] = h["DKO_call"].eq("DKO same direction") if "DKO_call" in h.columns else False
    h["n_evidence"] = h[["ev_MS_single", "ev_RNA", "ev_MS_double"]].sum(axis=1).astype(int)
    return h


# ---------------------------------------- bulk Perturb-MS (Part 9, USE_BULK only) ----------------------------------------
def read_bulk(path, sheet):
    """Bulk table -> (table, log2FC, P, FDR); one column per KO, taken from 'CompN_Log2Fold(<KO>/NTC)'."""
    tab = pd.read_excel(path, sheet_name=sheet)
    comps = {}
    for col in tab.columns:
        hit = re.match(r"^Comp(\d+)_Log2Fold\((.+)/NTC\)$", str(col))
        if hit:
            comps[hit.group(2)] = hit.group(1)
    get = lambda stat: pd.DataFrame({k: pd.to_numeric(tab[stat.format(n=n, k=k)], errors="coerce") for k, n in comps.items()})
    return tab, get("Comp{n}_Log2Fold({k}/NTC)"), get("Comp{n}_p-value"), get("Comp{n}_FDR")


def match_bulk(tab, proteins, genes):
    """Each single-KO protein -> one bulk row: any accession of the bulk protein group (isoform suffix ignored,
    leading accession preferred), otherwise a gene symbol that is unique in the bulk table."""
    acc_row = {}
    for i, group in enumerate(tab["Accession"].fillna("").astype(str)):
        for j, acc in enumerate(group.split(";")):
            acc = acc.strip().split("-")[0]
            if acc not in acc_row or (j == 0 and acc_row[acc][1] > 0):
                acc_row[acc] = (i, j)
    gn = tab["GN"]
    unique_gn = gn[gn.notna() & ~gn.duplicated(keep=False)]
    gene_row = dict(zip(unique_gn.astype(str), unique_gn.index))
    rows, how = [], []
    for acc, g in zip(proteins, genes):
        base = str(acc).split("-")[0]
        if base in acc_row:
            rows.append(acc_row[base][0])
            how.append("accession")
        elif str(g) in gene_row:
            rows.append(gene_row[str(g)])
            how.append("gene symbol")
        else:
            rows.append(-1)
            how.append("none")
    out = pd.DataFrame({"protein": [str(a) for a in proteins], "gene": list(genes), "bulk_row": rows, "matched_by": how})
    ok = out["bulk_row"] >= 0
    pick = out["bulk_row"].clip(lower=0).to_numpy()
    out["bulk_accession"] = np.where(ok, tab["Accession"].to_numpy()[pick], None)
    out["bulk_GN"] = np.where(ok, tab["GN"].to_numpy()[pick], None)
    return out


def bulk_long_table(bulk_match, bulk_ko, fc, p, fdr):
    """Bulk statistics for every matched single-KO protein in every KO that has a bulk comparison."""
    m = bulk_match[bulk_match["bulk_row"] >= 0]
    return pd.concat([pd.DataFrame({"KO": ko, "protein": m["protein"].to_numpy(), "BULK_KO": bk,
                                    "BULK_log2FC": fc[bk].to_numpy()[m["bulk_row"]],
                                    "BULK_P": p[bk].to_numpy()[m["bulk_row"]],
                                    "BULK_FDR": fdr[bk].to_numpy()[m["bulk_row"]]})
                      for ko, bk in bulk_ko.items() if bk in fc.columns], ignore_index=True)


def bulk_knockdown(tab, fc, p, fdr, bulk_ko, ko_to_gene):
    """The KO gene's own protein in its own bulk comparison. A protein group counts when the KO gene is any of its
    genes (GN lists one gene per accession); groups of the KO gene alone are preferred, then the lowest P."""
    rows_of = {}
    for i, genes in enumerate(tab["GN"].fillna("").astype(str)):
        genes = set(genes.split(";"))
        for g in genes:
            rows_of.setdefault(g, []).append((len(genes) > 1, i))
    rows = []
    for ko, bk in bulk_ko.items():
        gene, have = ko_to_gene(ko), bk in fc.columns
        cand = [(shared, i) for shared, i in rows_of.get(gene, []) if have and np.isfinite(p[bk].iat[i])]
        if cand:
            shared, i = min(cand, key=lambda t: (t[0], p[bk].iat[t[1]]))
            rows.append((ko, bk, True, tab["Accession"].iat[i], tab["GN"].iat[i], shared,
                         fc[bk].iat[i], p[bk].iat[i], fdr[bk].iat[i]))
        else:
            rows.append((ko, bk if have else None, have, None, None, False, np.nan, np.nan, np.nan))
    qc = pd.DataFrame(rows, columns=["KO", "BULK_KO", "in_bulk", "KO_protein_group", "KO_protein_group_genes",
                                     "shared_group", "KO_protein_bulk_log2FC", "KO_protein_bulk_P", "KO_protein_bulk_FDR"])
    qc["knocked_down_bulk"] = (qc["KO_protein_bulk_log2FC"] < 0) & (qc["KO_protein_bulk_P"] < 0.05)
    qc["bulk_QC"] = np.select([~qc["in_bulk"], qc["KO_protein_bulk_P"].isna(), qc["knocked_down_bulk"]],
                              ["no bulk comparison", "KO protein not quantified in bulk", "knocked down"], default="not lower in KO")
    return qc


def add_bulk(hits, bulk_long, p_cutoff, min_log2fc):
    """Hits + bulk statistics (same KO and protein) + the bulk call relative to the single-cell protein direction."""
    h = hits.drop(columns=[c for c in BULK_COLS if c in hits.columns]).assign(protein=lambda d: d["protein"].astype(str))
    h = h.merge(bulk_long, on=["KO", "protein"], how="left")
    sig = (h["BULK_P"] < p_cutoff) & (h["BULK_log2FC"].abs() >= min_log2fc)
    same = np.sign(h["BULK_log2FC"]) == np.sign(h["log2FC"])
    h["BULK_call"] = np.select([h["BULK_P"].isna().to_numpy(), (sig & same).to_numpy(), (sig & ~same).to_numpy()],
                               ["no bulk data", "bulk same direction", "bulk opposite direction"], default="bulk not changed")
    return h


# ---------------------------------------- PPI and combined evidence (Part 9) ----------------------------------------
def ppi_support(t, partners, pairs):
    """True where STRING links the node to its KO gene or to any node of `partners` in the same KO."""
    by_ko = {ko: list(g["string_name"].dropna()) for ko, g in partners.groupby("KO")}
    return np.array([bool(linked) or (isinstance(s, str) and any((p, s) in pairs for p in by_ko.get(ko, [])))
                     for ko, s, linked in zip(t["KO"], t["string_name"], t["STRING_link_to_KO"])], dtype=bool)


def combined_evidence(table, partners, pairs, line_cols, bulk_long=None, bulk_p_cutoff=0.05, bulk_min_log2fc=0.0):
    """Copy of `table` with one column per line of evidence (single-KO MS, PPI, scRNA, double-KO MS and, when
    `bulk_long` is given, bulk MS) and their sum, n_evidence."""
    h = add_bulk(table, bulk_long, bulk_p_cutoff, bulk_min_log2fc) if bulk_long is not None else table.copy()
    h["ev_MS_single"] = True
    h["ev_PPI"] = ppi_support(h, partners, pairs)
    for c in ["ev_RNA", "ev_MS_double"]:
        if c not in h.columns:
            h[c] = False
    if bulk_long is not None:
        h["ev_bulk"] = h["BULK_call"].eq("bulk same direction")
    h["n_evidence"] = h[line_cols].sum(axis=1).astype(int)
    return h


# ---------------------------------------- Perturb-seq as a filter (Part 10) ----------------------------------------
def rna_call_fdr(t, fdr_cutoff, min_log2fc, min_mean):
    """Copy of `t` with the RNA call redone on the RNA FDR (FDR < `fdr_cutoff`, same direction as the protein,
    |RNA log2FC| >= `min_log2fc`; otherwise the step-6 rules); the step-6 P-based call is kept as RNA_call_P."""
    t = t.copy()
    t["RNA_call_P"] = t["RNA_call"]
    t["RNA_call"] = rna_call(t, "RNA_FDR", fdr_cutoff, min_log2fc, min_mean)
    t["ev_RNA"] = t["RNA_call"].eq("RNA not changed")
    return t


def rna_supported(t, keep):
    """True where the node's Perturb-seq call is one of `keep`."""
    return t["RNA_call"].isin(keep).to_numpy()


def recount_evidence(t, partners, pairs, line_cols):
    """Copy of `t` with PPI recomputed against the remaining `partners` and n_evidence over `line_cols`."""
    t = t.copy()
    t["ev_PPI"] = ppi_support(t, partners, pairs)
    t["n_evidence"] = t[line_cols].sum(axis=1).astype(int)
    return t


def removed_nodes(before, after, layer_name, keep, rna_filtered=True):
    """Rows of `before` that are not in `after`, with the reason they were removed."""
    kept = set(zip(after["KO"], after["gene"]))
    d = before[[k not in kept for k in zip(before["KO"], before["gene"])]]
    fails = ~d["RNA_call"].isin(keep) if rna_filtered else pd.Series(False, index=d.index)
    reason = np.where(fails, "RNA: " + d["RNA_call"].astype(str), "no STRING link left (its E3s were removed)")
    cols = ["KO", "gene", "protein", "log2FC", "P.Value"] + [c for c in RNA_COLS + ["RNA_call_P"] if c in d.columns]
    return d[cols].assign(reason=reason).assign(layer=layer_name)[["layer"] + cols + ["reason"]]
