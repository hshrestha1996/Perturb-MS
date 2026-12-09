"""Supplementary: sensitivity of the assignment to the noise and delta-z thresholds.

classify_columns() only counts samples per category (it does not remove signals). At
noise = -2 and delta-z = -2 it gives the same counts as assignment.assign_perturbations().
"""

import numpy as np
import pandas as pd


def classify_columns(data, meta, noise, deltaz_threshold):
    exclude_zero, assigned_singlet, matched_columns, twoKO, moreThanTwoKO = [], [], [], [], []

    for column in data.columns:
        idx = data[column].notna()
        current_vals = data.loc[idx, column].values
        current_genes = meta.loc[idx, "Target_gene"].values

        keep = current_vals >= noise
        values_filt = current_vals[keep]
        genes_filt = current_genes[keep]

        sort_idx = values_filt.argsort()[::-1]
        values_filt = values_filt[sort_idx]
        genes_filt = genes_filt[sort_idx]
        len_filt = len(values_filt)

        if len_filt == 0:
            exclude_zero.append(column)

        elif len_filt == 1:
            assigned_singlet.append(column)

        elif len_filt == 2:
            if genes_filt[0] == genes_filt[1]:
                matched_columns.append(column)
            else:
                deltaz = values_filt[1] - values_filt[0]
                if deltaz < deltaz_threshold:
                    assigned_singlet.append(column)
                else:
                    twoKO.append(column)

        else:
            gene_counts = pd.Series(genes_filt).value_counts()
            genes_with_multiples = gene_counts[gene_counts >= 2]
            num_groups = len(genes_with_multiples)

            if num_groups == 1:
                repeated_gene = genes_with_multiples.index[0]
                reference = values_filt[genes_filt == repeated_gene].max()
                deltaz = values_filt[genes_filt != repeated_gene] - reference
                survivors = np.sum(deltaz >= deltaz_threshold)
                if survivors == 0:
                    matched_columns.append(column)
                elif survivors == 1:
                    twoKO.append(column)
                else:
                    moreThanTwoKO.append(column)

            elif num_groups >= 2:
                pair_means = {gene: values_filt[genes_filt == gene].max()
                              for gene in genes_with_multiples.index}
                ref_gene = max(pair_means, key=pair_means.get)
                reference = pair_means[ref_gene]

                deltaz_pairs = np.array([m for g, m in pair_means.items() if g != ref_gene]) - reference
                singleton_vals = values_filt[~np.isin(genes_filt, genes_with_multiples.index)]
                deltaz_singletons = singleton_vals - reference

                arrays_to_concat = [a for a in (deltaz_pairs, deltaz_singletons) if len(a) > 0]
                survivors = (np.sum(np.concatenate(arrays_to_concat) >= deltaz_threshold)
                             if arrays_to_concat else 0)
                if survivors == 0:
                    matched_columns.append(column)
                elif survivors == 1:
                    twoKO.append(column)
                else:
                    moreThanTwoKO.append(column)

            else:
                deltaz = values_filt[1:] - values_filt[0]
                survivors = np.sum(deltaz >= deltaz_threshold)
                if survivors == 0:
                    assigned_singlet.append(column)
                elif survivors == 1:
                    twoKO.append(column)
                else:
                    moreThanTwoKO.append(column)

    return {
        "noKO": len(exclude_zero),
        "1KO": len(assigned_singlet) + len(matched_columns),
        "2KO": len(twoKO),
        ">2KO": len(moreThanTwoKO),
    }


def run_sweep(pepbarcode_z, meta, noise_range, deltaz_range):
    results = []
    for n in noise_range:
        for d in deltaz_range:
            counts = classify_columns(pepbarcode_z, meta, noise=n, deltaz_threshold=d)
            counts["noise"] = n
            counts["deltaz_threshold"] = d
            results.append(counts)
    return pd.DataFrame(results)
