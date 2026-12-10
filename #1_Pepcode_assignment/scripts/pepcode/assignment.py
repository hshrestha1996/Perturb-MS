"""Step 5-6: perturbation assignment from z-scored barcodes and KO-gene classification."""

import numpy as np
import pandas as pd

CLASS_NO_KO = "no KO"
CLASS_SINGLET = "1 KO (singlet)"
CLASS_MATCHED = "1 KO (matched barcodes)"
CLASS_TWO_KO = "2 KO"
CLASS_MULTI_KO = ">2 KO"


def assign_perturbations(pepbarcode_z, barcode_map, noise, deltaz_threshold):
    """Step 5: remove noise and weaker competing signals, then classify each sample.

    For each sample (column), signals with z < noise are removed. Remaining signals are
    sorted strongest first and compared with a reference signal:
      * one signal                         -> singlet
      * two signals, same gene             -> matched
      * two signals, different genes       -> weaker removed if dz < deltaz_threshold (singlet), else 2 KO
      * three or more signals              -> reference = strongest signal of the strongest repeated gene
                                              (or the strongest signal if no gene repeats); signals with
                                              dz < deltaz_threshold are removed and the sample is classified
                                              by the number of surviving genes (1, 2, >2).

    Returns (filtered z matrix, dict of category -> list of samples).
    """
    meta = barcode_map.reindex(pepbarcode_z.index)

    exclude_zero, assigned_singlet, matched_columns, twoKO, moreThanTwoKO = [], [], [], [], []

    final_data = pepbarcode_z.copy()
    final_data[final_data < noise] = np.nan

    for column in final_data.columns:
        valid_mask = final_data[column].notna()
        if not valid_mask.any():
            exclude_zero.append(column)
            continue

        current_vals = final_data.loc[valid_mask, column].values
        current_genes = meta.loc[valid_mask, "Target_gene"].values
        current_indices = final_data.index[valid_mask].values

        sort_idx = current_vals.argsort()[::-1]
        values_filt = current_vals[sort_idx]
        genes_filt = current_genes[sort_idx]
        indices_filt = current_indices[sort_idx]
        len_filt = len(values_filt)

        if len_filt == 1:
            assigned_singlet.append(column)

        elif len_filt == 2:
            if genes_filt[0] == genes_filt[1]:
                matched_columns.append(column)
            else:
                deltaz = values_filt[1] - values_filt[0]
                if deltaz < deltaz_threshold:
                    final_data.at[indices_filt[1], column] = np.nan
                    assigned_singlet.append(column)
                else:
                    twoKO.append(column)

        else:
            gene_counts = pd.Series(genes_filt).value_counts()
            genes_with_multiples = gene_counts[gene_counts >= 2]
            num_groups = len(genes_with_multiples)

            if num_groups >= 1:
                if num_groups == 1:
                    repeated_gene = genes_with_multiples.index[0]
                    reference = values_filt[genes_filt == repeated_gene].max()
                else:
                    pair_means = {gene: values_filt[genes_filt == gene].max()
                                  for gene in genes_with_multiples.index}
                    ref_gene = max(pair_means, key=pair_means.get)
                    reference = pair_means[ref_gene]
            else:
                reference = values_filt[0]

            deltas = values_filt - reference
            survivor_mask = deltas >= deltaz_threshold
            loser_indices = indices_filt[~survivor_mask]
            if len(loser_indices) > 0:
                final_data.loc[loser_indices, column] = np.nan

            unique_surviving_genes = np.unique(genes_filt[survivor_mask])
            if len(unique_surviving_genes) == 1:
                matched_columns.append(column)
            elif len(unique_surviving_genes) == 2:
                twoKO.append(column)
            else:
                moreThanTwoKO.append(column)

    categories = {
        CLASS_NO_KO: exclude_zero,
        CLASS_SINGLET: assigned_singlet,
        CLASS_MATCHED: matched_columns,
        CLASS_TWO_KO: twoKO,
        CLASS_MULTI_KO: moreThanTwoKO,
    }
    return final_data, categories


def build_metatable(final_data, barcode_map):
    """Sample -> surviving barcode target(s) ("b1_GENE" or "b1_GENE;b2_GENE"); NaN if none."""
    meta = barcode_map.reindex(final_data.index)
    meta_table = {}
    for column in final_data.columns:
        valid_mask = final_data[column].notna()
        if not valid_mask.any():
            meta_table[column] = np.nan
            continue
        unique_genes = pd.unique(meta.loc[valid_mask, "Target_gene"])
        meta_table[column] = unique_genes[0] if len(unique_genes) == 1 else ";".join(unique_genes)
    return pd.DataFrame.from_dict(meta_table, orient="index", columns=["KO_genes"])


def category_labels(categories, samples):
    """Per-sample assignment class."""
    label = pd.Series(index=samples, dtype=object)
    for name, cols in categories.items():
        label[cols] = name
    return label


def category_counts(categories):
    """Counts as shown in the assignment bar plot ('1 KO' = singlet + matched)."""
    return {
        "no KO": len(categories[CLASS_NO_KO]),
        "1 KO": len(categories[CLASS_SINGLET]) + len(categories[CLASS_MATCHED]),
        "2 KO": len(categories[CLASS_TWO_KO]),
        ">2 KO": len(categories[CLASS_MULTI_KO]),
    }


def assign_ko_class(p):
    """Step 6: KO-gene class of one sample from its barcode targets (NTC barcodes are not KO genes).

    Returns (KO genes, KO assignment, KO class by number of KO genes, class by number of barcodes).
    """
    if pd.isna(p) or not p.strip():
        return "", "Unassigned", "Unassigned", "Unassigned"
    bcs = p.split(";")
    genes = sorted({b.split("_", 1)[1] for b in bcs} - {"NTC", "NTC-2"})
    has_ntc = any("_NTC" in b for b in bcs)
    same_gene_twice = len(bcs) - has_ntc > len(genes)
    names = {0: "NTC only", 1: "Single KO", 2: "Double KO"}
    ko_class = names.get(len(genes), "Multi KO")
    bc_class = "NTC only" if not genes else names.get(len(bcs), "Multi KO")
    ko = ko_class
    if has_ntc and genes:
        ko += " + NTC barcode"
    elif same_gene_twice:
        ko += " (one gene on both barcodes)"
    return ";".join(genes), ko, ko_class, bc_class


def ko_class_table(metatable_df):
    """Step 6: apply assign_ko_class to every sample."""
    df = metatable_df.rename(columns={"KO_genes": "Perturbations"})
    df.index.name = "Sample"
    df[["KO_genes", "KO_assignment", "KO_class", "barcode_class"]] = (
        df["Perturbations"].apply(lambda p: pd.Series(assign_ko_class(p)))
    )
    return df
