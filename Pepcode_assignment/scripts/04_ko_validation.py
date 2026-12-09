"""Step 4 (validation): depletion of the target protein in single-KO samples.

For samples assigned one barcode target (script 02), the target protein's abundance in the
plate-corrected proteome is compared with its mean in NTC samples. Unquantified target
proteins are set to 0. Two per-gene summaries are written:
  * all single-KO samples (missing NTC mean -> 0.0)
      -> E2_Log2FC_target_vs_KO_nofilteration.csv
  * samples whose target is below that sample's proteome mean (missing NTC mean -> 0.05)
      -> E2_Log2FC_target_vs_KO_filtered.csv

Requires output of 02_pepcode_assignment.py and input/raw/Platecorrected_proteindatav4.csv.

Usage: python scripts/04_ko_validation.py [--params ...]
"""

import argparse
import sys

import matplotlib

matplotlib.use("Agg")

import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402

from pepcode import config, ko_validation, plotting  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--params", default=None)
    params = config.load_params(parser.parse_args().params)
    kv = params["ko_validation"]
    _, tables, figures = config.output_dirs(params, "ko_validation")

    assignment_csv = config.resolve(params["output"]["assignment"]) / "tables" / "step5_perturbation_assignment.csv"
    proteome_csv = config.resolve(params["input"]["proteome"])
    for path in (assignment_csv, proteome_csv):
        if not path.exists():
            sys.exit(f"Missing input: {path}")

    metatable = pd.read_csv(assignment_csv, index_col=0)
    gene_to_accession = pd.read_csv(config.resolve(params["input"]["gene_to_accession"]))
    proteome = pd.read_csv(proteome_csv, index_col=0).T        # accessions x samples
    proteome.index.name = "Accession"

    oneKO = ko_validation.single_barcode_samples(metatable, gene_to_accession)
    samples, ntc_mean = ko_validation.target_abundance(oneKO, proteome, kv["missing_target_value"])
    pass_mask = samples["Target_protein_abundance"] < samples["Proteome_mean"]
    print(f"Single-KO samples with a target accession: {len(samples)}; "
          f"target < proteome mean: {int(pass_mask.sum())} ({100 * pass_mask.mean():.1f}%)")

    all_genes = ko_validation.per_gene_log2fc(samples, ntc_mean, kv["missing_ntc_value_all"])
    all_genes = all_genes.sort_values("log2FC_targetvsKO")
    all_genes.to_csv(tables / "E2_Log2FC_target_vs_KO_nofilteration.csv")

    passed = samples[pass_mask]
    filtered = ko_validation.per_gene_log2fc(passed, ntc_mean, kv["missing_ntc_value_filtered"])
    filtered.to_csv(tables / "E2_Log2FC_target_vs_KO_filtered.csv")

    per_sample = (samples.assign(Target_below_proteome_mean=pass_mask)
                  .reset_index().merge(ntc_mean, on="Accession", how="left"))
    per_sample.to_csv(tables / "single_KO_samples_target_abundance.csv", index=False)
    replicates = ko_validation.replicate_counts(passed)
    replicates.to_csv(tables / "replicates_per_target_gene_filtered.csv", index=False)
    print(f"Target genes: {len(all_genes)} (all samples), {len(filtered)} (filtered)")

    sns.set_theme(style="whitegrid")   # theme active for these figures in the original notebook
    plotting.plot_target_vs_proteome_mean(pass_mask, figures / "target_vs_proteome_mean.png")
    plotting.plot_replicates_per_gene(replicates, figures / "target_KO_replicates.png")
    plotting.plot_target_log2fc(filtered, figures / "target_KO_log2FC.png")
    print(f"Output written to {tables.parent}")


if __name__ == "__main__":
    main()
