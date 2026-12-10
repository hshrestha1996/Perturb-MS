"""Writing tables and figures into the step folders of a run, recorded in outputs_index.csv."""
import os

import pandas as pd

STEP_DIRS = {"1": "01_proteomics_QC", "2": "02_STRING", "3": "03_layer1_E2_to_E3",
             "4": "04_layer2_E2_to_substrate", "5": "05_layer3_network", "6": "06_evidence_PerturbSeq",
             "7": "07_evidence_doubleKO", "8": "08_final_tables", "A": "A_audit",
             "9": "09_combined_evidence_PPI", "10": "10_RNA_filtered_network"}


class OutputWriter:
    """Saves every table and figure of a run into its step folder and keeps the list for outputs_index.csv."""

    def __init__(self, run_dir, root=".", use_bulk=False, save_png=False, png_dpi=300):
        self.run_dir, self.root = run_dir, root
        self.step_dirs = dict(STEP_DIRS)
        if use_bulk:
            self.step_dirs["9"] = "09_combined_evidence_bulk_PPI"
        self.save_png, self.png_dpi = save_png, png_dpi
        self.outputs = []
        os.makedirs(run_dir, exist_ok=True)

    def path(self, step, name):
        """Path of an output file in the folder of `step` (created on first use)."""
        folder = os.path.join(self.run_dir, self.step_dirs[step])
        os.makedirs(folder, exist_ok=True)
        return os.path.join(folder, name)

    def _record(self, step, name, kind, description, rows=None, cols=None):
        folder = self.step_dirs[step]
        self.outputs[:] = [o for o in self.outputs if not (o["folder"] == folder and o["file"] == name)]
        self.outputs.append({"folder": folder, "file": name, "type": kind, "rows": rows, "columns": cols,
                             "description": description})

    def table(self, df, step, name, description, index=False):
        """Write a CSV ('.csv.gz' = compressed) into the step folder and record it."""
        path = self.path(step, name)
        df.to_csv(path, index=index)
        self._record(step, name, "table", description, len(df), df.shape[1] + int(index))
        print(f"  saved {self._show(path)}  ({len(df):,} rows)")

    def figure(self, fig, step, name, description):
        """Write a figure as vector PDF (and PNG if SAVE_PNG) into the step folder and record it."""
        path = self.path(step, name)
        fig.savefig(path, bbox_inches="tight")
        if self.save_png:
            fig.savefig(os.path.splitext(path)[0] + ".png", bbox_inches="tight", dpi=self.png_dpi)
        self._record(step, name, "figure", description)
        print(f"  saved {self._show(path)}")

    def write_index(self):
        """outputs_index.csv: every file written so far, with rows, columns and a description."""
        index = pd.DataFrame(self.outputs)
        index[["rows", "columns"]] = index[["rows", "columns"]].astype("Int64")
        index.to_csv(os.path.join(self.run_dir, "outputs_index.csv"), index=False)
        return index

    def _show(self, path):
        return os.path.relpath(path, self.root)
