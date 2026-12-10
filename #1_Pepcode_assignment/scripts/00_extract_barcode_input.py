"""Step 0 (optional): extract the peptide-barcode rows from the full protein table.

Copies the header and every row whose ID ends in the barcode suffix ("AR") verbatim from
input/raw/proteindf_raw_mediannormalizedv2.csv to input/barcode_intensity_median_normalized.csv.
Copying text rather than re-writing numbers keeps the values bit-identical.

Usage: python scripts/00_extract_barcode_input.py [--params params/pipeline_params.yaml]
"""

import argparse
import sys

import numpy as np
import pandas as pd

from pepcode import config


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--params", default=None, help="parameter file (default: params/pipeline_params.yaml)")
    params = config.load_params(parser.parse_args().params)

    src = config.resolve(params["input"]["raw_protein_table"])
    dst = config.resolve(params["input"]["barcode_intensity"])
    suffix = params["barcode_rows"]["suffix"]
    if not src.exists():
        sys.exit(f"Raw protein table not found: {src}")

    n = 0
    with open(src, newline="", encoding="utf-8") as fin, open(dst, "w", newline="", encoding="utf-8") as fout:
        fout.write(fin.readline())
        for line in fin:
            if line.split(",", 1)[0].endswith(suffix):
                fout.write(line)
                n += 1
    print(f"Wrote {n} barcode rows to {dst}")

    # Check: identical to subsetting the parsed full table
    full = pd.read_csv(src, index_col=0)
    expected = full[full.index.str.endswith(suffix)]
    subset = pd.read_csv(dst, index_col=0)
    same = (expected.index.equals(subset.index) and expected.columns.equals(subset.columns)
            and np.array_equal(expected.values, subset.values, equal_nan=True))
    print(f"Identical to the full-table subset: {same}")
    if not same:
        sys.exit(1)


if __name__ == "__main__":
    main()
