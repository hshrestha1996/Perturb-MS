"""Target-protein depletion in single-KO samples relative to NTC samples.

Reproduces E2_Log2FC_target_vs_KO_filtered.csv and E2_Log2FC_target_vs_KO_nofilteration.csv.
"""

import numpy as np
import pandas as pd


def to_proteome_sample_names(index):
    """Sample names as written in the plate-corrected proteome table ('[', ']', '-', ' ' -> '.')."""
    return (index.str.replace("[", ".", regex=False).str.replace("]", ".", regex=False)
                 .str.replace("-", ".", regex=False).str.replace(" ", ".", regex=False))


def single_barcode_samples(metatable_df, gene_to_accession):
    """Samples with exactly one surviving barcode target, annotated with target gene and accession."""
    valid_sample = metatable_df[["KO_genes"]].dropna()
    oneKO = valid_sample[~(valid_sample.KO_genes.str.contains(";"))].copy()
    oneKO["Target_gene"] = valid_sample.KO_genes.str.split("_").str.get(1)
    oneKO = oneKO.rename_axis("Sample").reset_index()

    g2a = gene_to_accession.copy()
    g2a.columns = ["Target_gene", "Accession"]
    return oneKO.merge(g2a, on="Target_gene", how="left")


def target_abundance(oneKO, proteome, missing_value):
    """Per single-KO sample: proteome mean/SD and the abundance of its target protein.

    proteome: accessions x samples. NTC samples and genes without a UniProt accession are dropped.
    All missing values (unquantified target protein) are then set to missing_value.
    Returns (per-sample table, NTC mean per accession).
    """
    ntc = oneKO[oneKO.Target_gene == "NTC"].set_index("Sample")
    ntc.index = to_proteome_sample_names(ntc.index)

    meta_df = oneKO.dropna().set_index("Sample")
    meta_df.index = to_proteome_sample_names(meta_df.index)

    sample_mean = proteome.mean(axis=0)
    sample_std = proteome.std(axis=0)
    meta_df["Proteome_mean"] = meta_df.index.map(sample_mean)
    meta_df["Proteome_std"] = meta_df.index.map(sample_std)
    meta_df["Target_protein_abundance"] = [
        proteome.at[acc, sample] if acc in proteome.index and sample in proteome.columns else np.nan
        for sample, acc in zip(meta_df.index, meta_df["Accession"])
    ]
    meta_df = meta_df.fillna(missing_value)

    ntc_mean = pd.DataFrame(proteome.loc[:, proteome.columns.isin(ntc.index)].mean(axis=1)).reset_index()
    ntc_mean.columns = ["Accession", "NTC_mean"]
    return meta_df, ntc_mean


def per_gene_log2fc(samples, ntc_mean, missing_ntc_value):
    """Mean per target gene and log2FC = target abundance - NTC mean."""
    merged = samples.reset_index().merge(ntc_mean, on="Accession", how="left").fillna(missing_ntc_value)
    per_gene = merged.groupby("Target_gene").mean(numeric_only=True)
    per_gene["log2FC_targetvsKO"] = per_gene["Target_protein_abundance"] - per_gene["NTC_mean"]
    return per_gene


def replicate_counts(samples):
    return samples.groupby("Target_gene").size().reset_index(name="n_replicates")
