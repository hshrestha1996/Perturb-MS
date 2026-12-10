"""Run the E2 -> E3 -> substrate network analysis (steps 1-10) with the settings in a parameter file.

Usage (from any folder):
    python scripts/run_network_analysis.py
    python scripts/run_network_analysis.py --params params/network_params.yaml --output-dir my_results

All results go into <output_dir>/<OUT_ROOT>/<YYYY-MM-DD>_STRING<score>_<settings-id>/, one sub-folder per step,
together with run_manifest.json (settings, input checksums, package versions) and outputs_index.csv (every file
written, with a description). Runs with different settings never overwrite each other; re-running the same
settings on the same day updates the same folder.
"""
import argparse
import os
import sys
import time

import matplotlib

matplotlib.use("Agg")                     # files only, no windows

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from e2e3net.pipeline import NetworkAnalysis  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--params", default=os.path.join(ROOT, "params", "network_params.yaml"),
                        help="YAML parameter file (default: params/network_params.yaml)")
    parser.add_argument("--input-dir", help="override paths.input_dir of the parameter file")
    parser.add_argument("--output-dir", help="override paths.output_dir of the parameter file")
    args = parser.parse_args()

    start = time.time()
    NetworkAnalysis(args.params, ROOT, input_dir=args.input_dir, output_dir=args.output_dir).run()
    print(f"\nDone in {(time.time() - start) / 60:.1f} min.")


if __name__ == "__main__":
    main()
