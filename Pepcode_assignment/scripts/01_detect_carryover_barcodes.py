"""Step 1 (provenance): detect carry-over-prone barcodes -> problematic_barcode.csv.

The list in input/problematic_barcode.csv came from an earlier iteration of the pipeline that
had neither the problematic-barcode filter nor the per-plate carry-over cleanup. This script
reruns that iteration (steps 1, 2c, 3, 4, 5 with the current parameters), orders samples by
the global LC/MS injection order, and flags barcodes detected in >= 3 consecutive injection
pairs. The result is compared with input/problematic_barcode.csv.

Usage: python scripts/01_detect_carryover_barcodes.py [--params ...]
"""

import argparse
import filecmp

import matplotlib

matplotlib.use("Agg")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from pepcode import carryover, config, plotting  # noqa: E402
from pepcode.pipeline import run_core  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--params", default=None)
    params = config.load_params(parser.parse_args().params)
    _, tables, figures = config.output_dirs(params, "carryover_detection")

    print("Earlier pipeline iteration (no problematic-barcode filter, no per-plate cleanup):")
    res = run_core(params, remove_problematic=False, plate_cleanup=False)

    carry, barcode_qc, meta_sorted = carryover.detect_carryover_barcodes(
        res["final_data"], config.load_sample_meta(params),
        params["carryover_detection"]["min_consecutive_pairs"])

    out_csv = tables / "problematic_barcode.csv"
    carry.to_csv(out_csv)
    barcode_qc.sort_values("n_consecutive_pairs", ascending=False).to_csv(
        tables / "consecutive_detection_counts.csv")
    plotting.plot_carryover_traces(carry, barcode_qc, meta_sorted, figures / "carryover_barcode_traces.pdf")

    print(f"\nFlagged barcodes: {carry.index.tolist()}")
    ref_path = config.resolve(params["input"]["problematic_barcodes"])
    ref = pd.read_csv(ref_path, index_col=0)
    same_set = set(carry.index) == set(ref.index)
    same_values = (same_set and list(carry.columns) == list(ref.columns)
                   and np.allclose(carry.loc[ref.index].values, ref.values, rtol=0, atol=1e-12))
    print(f"Same barcodes as {ref_path.name}: {same_set}")
    print(f"Same values (|diff| <= 1e-12): {same_values}")
    print(f"Byte-identical file: {filecmp.cmp(out_csv, ref_path, shallow=False)}")


if __name__ == "__main__":
    main()
