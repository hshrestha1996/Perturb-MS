"""Provenance: how input/scRNA_limma_correct_log2FC_WIDE_75MV_rmENSG_v1.0.0_formatted.csv was made.

This step is not part of the pipeline, and its two inputs are not in this repository. It renames the Perturb-seq
limma table (one block of '<KO>__<statistic>' columns per KO) to the column layout of the Perturb-MS DE tables
('<statistic>__DE_limma_with_NA_<KO>_vs_NTC'), so that all three DE tables are read by the same code.

Inputs (run from the folder that holds them):
    merged_DE_PerturbSeq.csv                                   gives the exact comparison suffix of each KO
                                                               (keeps quirks such as the trailing "_" in "..._OTUB1_vs_NTC_")
    scRNA_limma_correct_log2FC_WIDE_75MV_rmENSG_v1.0.0.csv     Perturb-seq limma statistics per KO vs NTC
Output:
    scRNA_limma_correct_log2FC_WIDE_75MV_rmENSG_v1.0.0_formatted.csv
"""
import re

import numpy as np
import pandas as pd


def main():
    merged = pd.read_csv("merged_DE_PerturbSeq.csv")
    sc = pd.read_csv("scRNA_limma_correct_log2FC_WIDE_75MV_rmENSG_v1.0.0.csv")

    # exact comparison suffix of each KO in the merged file
    suffix_by_ko = {}
    for c in merged.columns:
        m = re.match(r"^log2FC__(DE_limma_with_NA_(.+?)_vs_NTC_?)$", c)
        if m:
            suffix_by_ko[m.group(2)] = m.group(1)

    cols = {"protein": sc["gene"]}
    for ko, sfx in suffix_by_ko.items():
        if f"{ko}__log2FC" not in sc.columns:
            print(f"Skipping {ko}: not in scRNA table")
            continue
        # log2FC: '#NAME?' cells are Excel-mangled -Inf (KO mean = 0) -> restore as -inf
        lfc = pd.to_numeric(sc[f"{ko}__log2FC"], errors="coerce")
        lfc[sc[f"{ko}__ratio_status"].eq("negative_infinite_KO_zero")] = -np.inf

        cols[f"N_valid_NTC__{sfx}"] = sc["n_NTC"]
        cols[f"N_valid_{ko}__{sfx}"] = sc[f"{ko}__n_KO"]
        cols[f"Mean_NTC__{sfx}"] = sc["mean_NTC"]
        cols[f"Mean_{ko}__{sfx}"] = sc[f"{ko}__mean_KO"]
        cols[f"log2FC__{sfx}"] = lfc
        cols[f"P.Value__{sfx}"] = sc[f"{ko}__P_value"]
        cols[f"FDR__{sfx}"] = sc[f"{ko}__FDR"]

    sc_renamed = pd.DataFrame(cols)
    assert list(sc_renamed.columns) == list(merged.columns)
    sc_renamed.to_csv("scRNA_limma_correct_log2FC_WIDE_75MV_rmENSG_v1.0.0_formatted.csv", index=False)


if __name__ == "__main__":
    main()
