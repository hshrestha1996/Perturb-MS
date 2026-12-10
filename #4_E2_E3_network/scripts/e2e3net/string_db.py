"""STRING v12: mapping proteins, loading the edges the network uses, look-ups."""
import numpy as np
import pandas as pd


def aliases_to_string_names(accessions, aliases_file, id2name):
    """UniProt accession -> STRING preferred name, looked up in the STRING aliases file."""
    base = {acc: str(acc).split(";")[0].split("-")[0] for acc in accessions}   # drop isoform suffix
    wanted = set(base.values())
    found = []
    for chunk in pd.read_csv(aliases_file, sep="\t", usecols=[0, 1], chunksize=2_000_000):
        chunk.columns = ["string_id", "alias"]
        found.append(chunk[chunk["alias"].isin(wanted)])
    found = pd.concat(found).drop_duplicates("alias")
    acc2name = dict(zip(found["alias"], found["string_id"].map(id2name)))
    return pd.Series({acc: acc2name.get(b) for acc, b in base.items()}, dtype=object)


def load_string_edges(links_file, id2name, focus_genes, min_score):
    """Undirected gene-level STRING edges (combined score >= min_score) that touch a focus gene.

    STRING lists every interaction twice (A-B and B-A), so keeping the rows whose protein1 is a focus
    protein captures every edge of the focus genes. The file is read in chunks."""
    focus_ids = {sid for sid, name in id2name.items() if name in focus_genes}
    kept = []
    for chunk in pd.read_csv(links_file, sep=" ", chunksize=2_000_000,
                             usecols=["protein1", "protein2", "combined_score"]):
        kept.append(chunk[chunk["protein1"].isin(focus_ids) & (chunk["combined_score"] >= min_score)])
    edges = pd.concat(kept, ignore_index=True)
    a, b = edges["protein1"].map(id2name), edges["protein2"].map(id2name)
    ok = (a.notna() & b.notna()).to_numpy()
    a, b = a.to_numpy(dtype=object)[ok], b.to_numpy(dtype=object)[ok]
    swap = a > b                                          # alphabetical order: A-B and B-A -> one row
    edges = pd.DataFrame({"gene1": np.where(swap, b, a), "gene2": np.where(swap, a, b),
                          "combined_score": edges["combined_score"].to_numpy()[ok]})
    edges = edges[edges["gene1"] != edges["gene2"]]
    return (edges.groupby(["gene1", "gene2"], as_index=False)["combined_score"].max()
                 .sort_values("combined_score", ascending=False, ignore_index=True))


def pair_lookup(edges):
    """{(gene_a, gene_b): combined score}, stored in both orientations."""
    lookup = {}
    for g1, g2, s in edges[["gene1", "gene2", "combined_score"]].itertuples(index=False):
        lookup[(g1, g2)] = lookup[(g2, g1)] = int(s)
    return lookup


def add_ko_string_link(hits, pairs):
    """Add the STRING score between each hit and the gene of its KO."""
    hits = hits.copy()
    hits["STRING_score_KO"] = [pairs.get((k, g), np.nan) for k, g in zip(hits["KO_gene"], hits["string_name"])]
    hits["STRING_link_to_KO"] = hits["STRING_score_KO"].notna()
    return hits
