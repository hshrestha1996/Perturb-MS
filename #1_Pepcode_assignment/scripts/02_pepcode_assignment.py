"""Step 2 (main): peptide-barcode QC, z-scaling, and perturbation assignment.

  1  log2-transform barcode intensities
  2a remove carry-over-prone barcodes (input/problematic_barcode.csv)
  2b per plate: order by injection, keep the maximum of each run of consecutive detections,
     keep the top 5 signals per barcode
  2c remove values below the 10th percentile of all barcode values
  3  per-barcode null model: dip test + Ashman's D; Gaussian fit of unimodal barcodes or of
     the high-abundance peak of bimodal barcodes; SD clipped to [0.5, 1]
  4  z-scale each barcode
  5  assign perturbations (noise z < -2 removed; competing signals > 2 z below the reference removed)
  6  classify samples by number of KO genes (NTC barcodes are not KO genes)

Usage: python scripts/02_pepcode_assignment.py [--params ...] [--no-figures]
"""

import argparse
import importlib
import json
import platform
from importlib.metadata import version

import matplotlib

matplotlib.use("Agg")

import pandas as pd  # noqa: E402

from pepcode import assignment, config, null_model, plotting  # noqa: E402
from pepcode.pipeline import run_core  # noqa: E402


def write_tables(res, ko, tables):
    null = res["null"]
    res["log2"].to_csv(tables / "step1_barcode_log2.csv")
    res["pepbarcode"].to_csv(tables / "step2_barcode_log2_qc.csv")
    null["dip_results"].to_csv(tables / "step3_modality_tests.csv", index=False)
    null["df_peaks_temp"].to_csv(tables / "step3_bimodal_peak_separation.csv", index=False)
    null_model.null_model_table(null).to_csv(tables / "step3_barcode_null_model.csv")
    res["pepbarcode_z"].to_csv(tables / "step4_barcode_zscore.csv")
    res["final_data"].to_csv(tables / "step5_barcode_zscore_assigned.csv")

    metatable = res["metatable"].copy()
    metatable["Assignment_class"] = assignment.category_labels(res["categories"], metatable.index)
    metatable.to_csv(tables / "step5_perturbation_assignment.csv", index_label="Sample")
    pd.Series({k: len(v) for k, v in res["categories"].items()}, name="n_samples").to_csv(
        tables / "step5_assignment_summary.csv", index_label="Assignment_class")

    ko.to_csv(tables / "step6_ko_gene_classes.csv")
    pd.crosstab(ko["barcode_class"], ko["KO_class"]).to_csv(tables / "step6_barcode_vs_ko_class.csv")


def write_figures(res, ko, params, figures):
    plates = config.plate_patterns(params)
    null = res["null"]
    grey = dict(bins=20, color="grey", linewidth=0.25)

    plotting.plot_barcodes_per_cell(res["log2"], figures / "step1_barcodes_per_cell.png")
    plotting.plot_barcodes_per_cell(res["after_problematic"],
                                    figures / "step2a_barcodes_per_cell_after_problematic_removal.png")
    plotting.plot_detections_per_plate(res["after_problematic"], plates,
                                       figures / "step2a_detections_per_plate.pdf", **grey)
    plotting.plot_detections_per_plate(res["after_cleanup"], plates,
                                       figures / "step2b_detections_per_plate_after_cleanup.pdf", **grey)
    plotting.plot_barcodes_per_cell(res["after_cleanup"], figures / "step2b_barcodes_per_cell_after_cleanup.png")
    plotting.plot_intensity_histogram(res["all_value"], res["intensity_cutoff"],
                                      figures / "step2c_intensity_histogram_cutoff.png")
    plotting.plot_barcodes_per_cell(res["pepbarcode"], figures / "step2c_barcodes_per_cell_after_cutoff.png")

    plotting.plot_kde_grid(res["pepbarcode"], figures / "step3_kde_all_barcodes.pdf", bw=0.5)
    plotting.plot_peak_separation(null["df_peaks_temp"], params["null_model"]["peak_separation_rescue_log2"],
                                  figures / "step3_bimodal_peak_separation.png")
    plotting.plot_kde_grid(null["bimod_to_unimod"], figures / "step3_kde_rescued_to_unimodal.png",
                           bw=0.5, line="median")
    plotting.plot_kde_grid(null["unimod_barcode"], figures / "step3_kde_unimodal.png", bw=0.6, line="mean")
    plotting.plot_unimodal_fits(null["unimod_barcode"], null["unimod_fits"], figures / "step3_fit_unimodal.png")
    plotting.plot_kde_grid(null["bimod"], figures / "step3_kde_bimodal.png", bw=0.6, line="mean")
    plotting.plot_bimodal_fits(null["bimod"], null["bimod_fits"], figures / "step3_fit_bimodal.png")
    plotting.plot_sd_histogram(null["std_unclipped"], 15, figures / "step3_sd_before_clipping.png")
    plotting.plot_sd_histogram(null["combined_df"]["Std"], 4, figures / "step3_sd_after_clipping.png")

    # Sets the seaborn whitegrid theme for the remaining figures, as in the original notebook
    plotting.plot_assignment_categories(assignment.category_counts(res["categories"]),
                                        figures / "step5_assignment_categories.png")
    plotting.plot_detections_per_plate(res["final_data"], plates,
                                       figures / "step5_detections_per_plate_after_assignment.png",
                                       xlim=(0, 5), bins=5, color="lightblue")
    plotting.plot_barcodes_per_cell(res["final_data"], figures / "step5_barcodes_per_cell_after_assignment.png")
    plotting.plot_ko_class_comparison(ko, figures / "step6_barcode_class_vs_ko_class.png")


def package_versions():
    """Versions of the loaded modules (module __version__ first; install metadata can be stale)."""
    modules = {"numpy": "numpy", "pandas": "pandas", "scipy": "scipy", "scikit-learn": "sklearn",
               "diptest": "diptest", "matplotlib": "matplotlib", "seaborn": "seaborn", "PyYAML": "yaml"}
    out = {}
    for dist, mod in modules.items():
        out[dist] = getattr(importlib.import_module(mod), "__version__", None) or version(dist)
    return out


def run_summary(res, ko, params):
    return {
        "intensity_cutoff_log2": float(res["intensity_cutoff"]),
        "barcodes_after_qc": int(res["pepbarcode"].shape[0]),
        "barcodes_modelled": int(res["null"]["combined_df"]["Mean"].notna().sum()),
        "samples": int(res["final_data"].shape[1]),
        "assignment_classes": {k: len(v) for k, v in res["categories"].items()},
        "assignment_counts": assignment.category_counts(res["categories"]),
        "ko_classes": ko["KO_class"].value_counts().to_dict(),
        "parameters": params,
        "python": platform.python_version(),
        "packages": package_versions(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--params", default=None)
    parser.add_argument("--no-figures", action="store_true", help="write tables only")
    args = parser.parse_args()
    params = config.load_params(args.params)
    base, tables, figures = config.output_dirs(params, "assignment")

    res = run_core(params)
    ko = assignment.ko_class_table(res["metatable"])
    print("[6] " + ", ".join(f"{k}: {v}" for k, v in ko["KO_class"].value_counts().items()))

    write_tables(res, ko, tables)
    if not args.no_figures:
        write_figures(res, ko, params, figures)
    with open(base / "run_summary.json", "w", encoding="utf-8") as fh:
        json.dump(run_summary(res, ko, params), fh, indent=2)
    print(f"Output written to {base}")


if __name__ == "__main__":
    main()
