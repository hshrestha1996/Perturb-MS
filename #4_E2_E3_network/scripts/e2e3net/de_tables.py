"""Reading the limma DE tables, gene symbols, KO -> gene.

All three DE tables (single-KO Perturb-MS, Perturb-seq, double-KO Perturb-MS) share one layout: seven columns
per KO, named '<statistic>__DE_limma_with_NA_<KO>_vs_NTC' (N_valid_NTC, N_valid_<KO>, Mean_NTC, Mean_<KO>,
log2FC, P.Value, FDR); the first column holds the row identifiers.
"""
import re

import pandas as pd


def parse_de_columns(columns, suffix_pattern):
    """(column, stat, KO) for every column named '<stat>__<suffix>' whose suffix matches `suffix_pattern`.
    Per-KO statistics such as 'N_valid_ATG3' or 'Mean_ATG3' become 'N_valid_KO' / 'Mean_KO'."""
    pattern = re.compile(suffix_pattern)
    rows = []
    for col in columns:
        stat, sep, suffix = str(col).partition("__")
        m = pattern.search(suffix) if sep else None
        if not m:
            continue
        for prefix in ("N_valid_", "Mean_"):
            if stat.startswith(prefix) and stat != prefix + "NTC":
                stat = prefix + "KO"
        rows.append((col, stat, m.group(1)))
    return pd.DataFrame(rows, columns=["column", "stat", "KO"])


def read_de_matrices(path, stats, suffix_pattern, drop_rows=None):
    """Read a merged limma table into {stat: row x KO matrix}; KOs keep the column order of the file."""
    header = pd.read_csv(path, nrows=0).columns
    cols = parse_de_columns(header[1:], suffix_pattern)
    if cols.empty:
        raise ValueError(f"No columns of the form '<stat>__{suffix_pattern}' in {path}")
    use = cols[cols["stat"].isin(stats)]
    table = pd.read_csv(path, index_col=0, usecols=[header[0]] + use["column"].tolist())
    table.index = table.index.astype(str)
    if drop_rows:
        table = table[~table.index.str.contains(drop_rows, regex=True)]
    table = table[~table.index.duplicated()]
    kos = list(pd.unique(cols.loc[cols["stat"] == "log2FC", "KO"]))
    mats = {}
    for stat in stats:
        part = use[use["stat"] == stat]
        if part.empty:
            raise ValueError(f"No '{stat}' columns in {path}")
        m = table[part["column"].tolist()].copy()
        m.columns = part["KO"].tolist()
        mats[stat] = m.reindex(columns=kos)
    return mats, kos


def raw_ko_stats(path, ko, prefix, suffix_pattern):
    """All limma columns of one KO, read straight from a DE file (for the audit in appendix A)."""
    header = pd.read_csv(path, nrows=0).columns
    cols = parse_de_columns(header[1:], suffix_pattern)
    cols = cols[cols["KO"] == ko]
    if cols.empty:
        return pd.DataFrame()
    t = pd.read_csv(path, index_col=0, usecols=[header[0]] + cols["column"].tolist())
    t.index = t.index.astype(str)
    t = t[~t.index.duplicated()]
    t.columns = [prefix + s for s in cols["stat"]]
    return t


def to_long(mat, name):
    """Protein x KO matrix -> long table with columns protein, KO, <name>."""
    long = mat.rename_axis(index="protein", columns="KO").reset_index()
    return long.melt(id_vars="protein", var_name="KO", value_name=name)


def build_gene_map(annotation, gene_col=None, source_file="the annotation file"):
    """UniProt accession -> gene symbol (the first one if an entry lists several)."""
    if gene_col is None:
        wanted = {"gene", "genes", "genename", "genenames", "genesymbol", "symbol", "pggenes"}
        found = [c for c in annotation.columns if re.sub(r"[^a-z]", "", str(c).lower()) in wanted]
        gene_col = found[0] if found else None
    if gene_col is not None:
        raw, source = annotation[gene_col], f"column '{gene_col}'"
    elif annotation["description"].astype(str).str.contains("GN=", regex=False).any():
        raw = annotation["description"].astype(str).str.extract(r"GN=(\S+)", expand=False)
        source = "the 'GN=' tags in 'description'"
    else:
        raise KeyError(f"No gene-symbol column in {source_file} (columns: {list(annotation.columns)}). "
                       "Set GENE_COL in the parameter file.")
    genes = raw.dropna().astype(str).str.split(r"[;,\s]+").str[0].str.strip()
    genes = genes[genes != ""]
    print(f"Gene symbols from {source}: {len(genes):,} of {len(annotation):,} annotated proteins")
    return genes


def make_ko_to_gene(suffix_pattern, overrides):
    """KO name -> gene symbol: `overrides`, else the KO name without `suffix_pattern` (e.g. UBE2W_ND -> UBE2W)."""
    def ko_to_gene(ko):
        return overrides.get(ko, re.sub(suffix_pattern, "", ko))
    return ko_to_gene
