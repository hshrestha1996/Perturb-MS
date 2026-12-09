"""Step 3 (supplementary): sensitivity of the assignment to the noise and delta-z thresholds.

Counts samples per assignment category over a grid of thresholds, using the z-scores from
the main pipeline. At noise = -2 and delta-z = -2 the counts equal those of script 02.

Usage: python scripts/03_parameter_sweep.py [--params ...]
"""

import argparse

import matplotlib

matplotlib.use("Agg")

import numpy as np  # noqa: E402

from pepcode import config, plotting, sweep  # noqa: E402
from pepcode.pipeline import run_core  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--params", default=None)
    params = config.load_params(parser.parse_args().params)
    _, tables, figures = config.output_dirs(params, "parameter_sweep")

    res = run_core(params, verbose=False)
    z = res["pepbarcode_z"]
    meta = config.load_barcode_map(params).reindex(z.index)

    sp = params["parameter_sweep"]
    df_results = sweep.run_sweep(z, meta, np.arange(*sp["noise_range"]), np.arange(*sp["deltaz_range"]))
    df_results.to_csv(tables / "parameter_sweep_counts.csv", index=False)
    plotting.plot_parameter_sweep(df_results, figures / "parameter_sweep_heatmap.png")

    chosen = df_results[(df_results.noise == params["assignment"]["noise_z"])
                        & (df_results.deltaz_threshold == params["assignment"]["deltaz_threshold"])]
    print("Counts at the chosen thresholds:")
    print(chosen.to_string(index=False))


if __name__ == "__main__":
    main()
