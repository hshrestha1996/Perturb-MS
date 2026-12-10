"""Detection of carry-over-prone barcodes (detected in consecutive injections)."""

import numpy as np
import pandas as pd


def has_consecutive_detection(row):
    detected = (abs(row.values > 0)).astype(int)
    return np.any(detected[:-1] & detected[1:])


def count_consecutive_runs(row):
    detected = (row.values > 0).astype(int)
    return np.sum(detected[:-1] & detected[1:])


def detect_carryover_barcodes(final_data, sample_meta, min_consecutive_pairs):
    """Flag barcodes detected in >= min_consecutive_pairs consecutive injection pairs.

    Samples are ordered by the global LC/MS injection order; missing values count as no detection.
    Returns (flagged barcodes x ordered samples, per-barcode counts, ordered sample sheet).
    """
    meta = sample_meta.loc[sample_meta.index.isin(final_data.columns)]
    meta_sorted = meta.sort_values("LC/MS_analyze_order")
    ordered = final_data.fillna(0).loc[:, meta_sorted.index]
    assert all(ordered.columns == meta_sorted.index)

    barcode_qc = pd.DataFrame({"has_consecutive_runs": ordered.apply(has_consecutive_detection, axis=1)})
    barcode_qc["n_consecutive_pairs"] = ordered.apply(count_consecutive_runs, axis=1)

    flagged = barcode_qc[(barcode_qc.has_consecutive_runs == True)  # noqa: E712
                         & (barcode_qc.n_consecutive_pairs >= min_consecutive_pairs)]
    carryover = ordered[ordered.index.isin(flagged.index)]
    return carryover, barcode_qc, meta_sorted
