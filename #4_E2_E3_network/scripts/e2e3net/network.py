"""Calling hits, counting hits against chance, and building the KO -> E3 -> substrate network."""
import numpy as np
import pandas as pd


def call_hits(de_part, p_cutoff, direction="up", min_log2fc=0.0, fdr_cutoff=None, min_valid_frac=0.0):
    """KO-protein pairs that pass the cut-offs: one row per KO and gene, most significant first.

    direction: "up" (higher in KO than NTC), "down" or "both". The knocked-out gene itself is never a
    hit in its own KO. If several accessions share a gene symbol, the most significant one is kept."""
    t = -np.log10(p_cutoff)
    s, fc = de_part["signed_log10P"], de_part["log2FC"]
    if direction == "up":
        keep = (s >= t) & (fc >= min_log2fc)
    elif direction == "down":
        keep = (s <= -t) & (fc <= -min_log2fc)
    elif direction == "both":
        keep = (s.abs() >= t) & (fc.abs() >= min_log2fc)
    else:
        raise ValueError("direction must be 'up', 'down' or 'both'")
    if fdr_cutoff is not None:
        keep &= de_part["FDR"] < fdr_cutoff
    if min_valid_frac:
        keep &= de_part["valid_frac"] >= min_valid_frac
    keep &= de_part["gene"] != de_part["KO_gene"]

    ko_rank = {ko: i for i, ko in enumerate(pd.unique(de_part["KO"]))}
    hits = de_part[keep].assign(_ko=lambda d: d["KO"].map(ko_rank), _abs=lambda d: d["signed_log10P"].abs())
    hits = (hits.sort_values(["_ko", "_abs"], ascending=[True, False])
                .drop_duplicates(["KO", "gene"]).drop(columns=["_ko", "_abs"]).reset_index(drop=True))
    hits["n_KOs_hit"] = hits.groupby("gene")["KO"].transform("nunique")
    return hits


def chance_fraction(direction):
    """Share of tested proteins expected to pass 'P < a' by chance, per unit of a: a/2 one-sided, a for 'both'."""
    return 1.0 if direction == "both" else 0.5


def hit_count_table(de_part, p_cutoffs, direction="up", fdr_cutoffs=(), chosen=None):
    """Hits per KO at several cut-offs; each P column header gives the number expected by chance.

    Under the null, P is uniform and the sign of log2FC is a coin flip, so a one-sided call at P < a is
    expected for a/2 of the tested proteins (a for direction="both"). FDR columns are already corrected
    for the number of tests. `chosen` (a cut-off dict) adds one column with every filter used."""
    ko_order_part = list(pd.unique(de_part["KO"]))
    tested = de_part[de_part["P.Value"].notna() & (de_part["gene"] != de_part["KO_gene"])]
    n_tested = tested.groupby("KO")["gene"].nunique().median()
    side = chance_fraction(direction)
    counts = {}
    for p in p_cutoffs:
        counts[f"P<{p} (chance ~{n_tested * p * side:.1f})"] = call_hits(de_part, p, direction)["KO"].value_counts()
    for q in fdr_cutoffs:
        counts[f"FDR<{q}"] = call_hits(de_part, 1.0, direction, fdr_cutoff=q)["KO"].value_counts()
    if chosen is not None:
        counts["chosen cut-offs"] = call_hits(de_part, **chosen)["KO"].value_counts()
    table = pd.DataFrame(counts).reindex(ko_order_part).fillna(0).astype(int)
    table.index.name = "KO"
    print(f"Proteins tested per KO (median): {n_tested:,.0f}")
    return table, n_tested


def build_layers(sub_hits, e3_hits, pairs, ko_order, top_n=50, direct_first=False):
    """Layer-3 table: substrate hits that STRING links to the KO gene or to an E3 hit of the same KO.

    Adds the E3s each substrate is linked to (strongest first), its 'home' E3 (strongest link; used for
    placement), the link type, its rank within the KO, and its rank among the E3-linked substrates."""
    ring = {ko: list(zip(g["string_name"], g["gene"])) for ko, g in e3_hits.groupby("KO", sort=False)}
    layer = sub_hits.copy()
    links = []
    for ko, s in zip(layer["KO"], layer["string_name"]):
        found = [(gene, pairs[(e, s)]) for e, gene in ring.get(ko, []) if (e, s) in pairs]
        links.append(sorted(found, key=lambda t: -t[1]))
    layer["ring_E3_links"] = ["; ".join(f"{g} ({sc})" for g, sc in l) for l in links]
    layer["home_E3"] = [l[0][0] if l else "" for l in links]
    layer["n_E3_links"] = [len(l) for l in links]

    to_ko, to_e3 = layer["STRING_score_KO"].notna(), layer["home_E3"] != ""
    layer["link_type"] = np.select([to_ko & to_e3, to_ko, to_e3], ["KO + E3", "KO only", "E3 only"], default="")
    layer = layer[layer["link_type"] != ""].copy()

    layer["_ko"] = layer["KO"].map({k: i for i, k in enumerate(ko_order)})
    layer["_abs"] = layer["signed_log10P"].abs()
    layer["_no_ko_link"] = layer["STRING_score_KO"].isna() if direct_first else False
    layer = (layer.sort_values(["_ko", "_no_ko_link", "_abs"], ascending=[True, True, False])
                  .drop(columns=["_ko", "_abs", "_no_ko_link"]).reset_index(drop=True))
    layer["rank_in_KO"] = layer.groupby("KO").cumcount() + 1
    layer["drawn_in_rings_view"] = layer["rank_in_KO"] <= top_n
    e3_linked = layer["home_E3"] != ""
    layer["rank_among_E3_linked"] = pd.Series(pd.NA, index=layer.index, dtype="Int64")
    layer.loc[e3_linked, "rank_among_E3_linked"] = layer[e3_linked].groupby("KO").cumcount().to_numpy() + 1
    return layer


def support_chains(layer_df, e3_df, pairs):
    """One row per KO -> E3 -> substrate chain that STRING links (every E3 link, not only the strongest),
    with the evidence for the E3 and for the substrate side by side."""
    optional = [c for c in ["RNA_call", "DKO_log2FC", "DKO_P", "DKO_call", "n_evidence"] if c in layer_df.columns]
    e3_info = e3_df.set_index(["KO", "gene"])
    e3_by_ko = {ko: list(zip(g["gene"], g["string_name"])) for ko, g in e3_df.groupby("KO", sort=False)}
    rows = []
    for r in layer_df.to_dict("records"):
        for e3, e3_s in e3_by_ko.get(r["KO"], []):
            score = pairs.get((e3_s, r["string_name"]))
            if score is None:
                continue
            e = e3_info.loc[(r["KO"], e3)]
            row = {"KO": r["KO"], "E3": e3, "E3_log2FC": e["log2FC"], "E3_P": e["P.Value"],
                   "E3_STRING_to_KO": bool(pd.notna(e["STRING_score_KO"]))}
            row.update({f"E3_{c}": e[c] for c in optional})
            row.update({"STRING_E3_substrate": score, "is_home_E3": e3 == r["home_E3"], "substrate": r["gene"],
                        "sub_log2FC": r["log2FC"], "sub_P": r["P.Value"],
                        "sub_STRING_to_KO": bool(pd.notna(r["STRING_score_KO"]))})
            row.update({f"sub_{c}": r[c] for c in optional})
            row["sub_n_KOs_hit"] = r["n_KOs_hit"]
            rows.append(row)
    chains = pd.DataFrame(rows)
    if chains.empty:
        return chains
    if "RNA_call" in optional:
        chains["any_RNA_red"] = chains["E3_RNA_call"].eq("RNA same direction") | chains["sub_RNA_call"].eq("RNA same direction")
    if "n_evidence" in optional:
        chains["chain_evidence"] = chains["E3_n_evidence"] + chains["sub_n_evidence"]
        chains = chains.sort_values(["chain_evidence", "sub_n_evidence", "sub_P"], ascending=[False, False, True],
                                    ignore_index=True)
    return chains


def add_chain_columns(chains, e3_table, layer_table, extra):
    """Chains + `extra` columns of the E3 (prefix E3_) and of the substrate (prefix sub_), re-sorted by evidence."""
    return (chains
            .merge(e3_table[["KO", "gene"] + extra].rename(columns={"gene": "E3", **{c: f"E3_{c}" for c in extra}}),
                   on=["KO", "E3"], how="left")
            .merge(layer_table[["KO", "gene"] + extra].rename(columns={"gene": "substrate", **{c: f"sub_{c}" for c in extra}}),
                   on=["KO", "substrate"], how="left")
            .sort_values(["chain_evidence", "sub_n_evidence", "sub_P"], ascending=[False, False, True], ignore_index=True))


def network_tables(layer_df, e3_df, pairs, ko_info):
    """Cytoscape-ready node and edge tables covering every KO network (all linked substrates, not only
    the ones drawn). Node ids are '<KO>:<gene>', so one file holds all KOs; filter on the KO column."""
    extra = [c for c in ["RNA_log2FC", "RNA_P", "RNA_call", "DKO_log2FC", "DKO_P", "DKO_call", "n_evidence"]
             if c in layer_df.columns]
    base = ["log2FC", "P.Value", "FDR", "signed_log10P", "STRING_score_KO"]
    ko_nodes = ko_info.assign(role="KO (E2)", node=ko_info["KO_gene"])
    e3_nodes = e3_df.assign(role="E3", node=e3_df["gene"])[["KO", "node", "role", "protein"] + base + extra]
    sub_nodes = layer_df.assign(role="substrate", node=layer_df["gene"])[
        ["KO", "node", "role", "protein"] + base + extra +
        ["link_type", "home_E3", "n_E3_links", "rank_in_KO", "drawn_in_rings_view", "rank_among_E3_linked"]]
    nodes = pd.concat([ko_nodes, e3_nodes, sub_nodes], ignore_index=True, sort=False)
    nodes.insert(0, "node_id", nodes["KO"] + ":" + nodes["node"])
    nodes = nodes[[c for c in nodes.columns if c not in ("KO_gene",)]]

    ko_id = {ko: f"{ko}:{g}" for ko, g in zip(ko_info["KO"], ko_info["KO_gene"])}
    edges = []
    for r in e3_df.itertuples(index=False):
        edges.append((r.KO, ko_id[r.KO], f"{r.KO}:{r.gene}", "measured KO -> E3", r.signed_log10P))
        if pd.notna(r.STRING_score_KO):
            edges.append((r.KO, ko_id[r.KO], f"{r.KO}:{r.gene}", "STRING KO - E3", r.STRING_score_KO))
    e3_by_ko = {ko: list(zip(g["gene"], g["string_name"])) for ko, g in e3_df.groupby("KO", sort=False)}
    for r in layer_df.itertuples(index=False):
        sub_id = f"{r.KO}:{r.gene}"
        edges.append((r.KO, ko_id[r.KO], sub_id, "measured KO -> substrate", r.signed_log10P))
        if pd.notna(r.STRING_score_KO):
            edges.append((r.KO, ko_id[r.KO], sub_id, "STRING KO - substrate", r.STRING_score_KO))
        for e3, e3_s in e3_by_ko.get(r.KO, []):
            score = pairs.get((e3_s, r.string_name))
            if score is not None:
                edges.append((r.KO, f"{r.KO}:{e3}", sub_id,
                              "STRING E3 - substrate" + (" (home E3)" if e3 == r.home_E3 else ""), score))
    edges = pd.DataFrame(edges, columns=["KO", "source", "target", "interaction", "value"])
    return nodes, edges
