"""Step 1-2: log2 transformation and barcode QC."""

import numpy as np
import pandas as pd


def log2_transform(intensity):
    """Step 1: log2-transform median-normalized barcode intensities."""
    return np.log2(intensity)


def remove_problematic(pepbarcode, problematic_index):
    """Step 2a: drop carry-over-prone barcodes (see scripts/01_detect_carryover_barcodes.py)."""
    return pepbarcode[~pepbarcode.index.isin(problematic_index)]


def clean_consecutive_carryover(row):
    """Within each run of consecutive detections (injection order), keep only the maximum signal.

    A zero (no detection) starts a new group; the group's maximum is kept and every other
    value in the group is set to zero.
    """
    groups = (row == 0).astype(int).cumsum()
    max_labels = row.groupby(groups).idxmax().dropna()
    current_max_values = row.loc[max_labels.values]
    valid_mask = current_max_values.values > 0
    cols_to_keep = max_labels.values[valid_mask]

    new_row = pd.Series(0.0, index=row.index)
    new_row.loc[cols_to_keep] = row.loc[cols_to_keep]
    return new_row


def plate_carryover_cleanup(pepbarcode, sample_meta, plates, max_detections):
    """Step 2b: per plate, order samples by injection, remove carry-over, keep the top-N signals.

    Returns the cleaned matrix with removed values set to NaN.
    """
    processed_plates = []
    for plate in plates:
        plate_df = pepbarcode.loc[:, pepbarcode.columns.str.contains(plate)]
        if plate_df.empty:
            continue

        meta = sample_meta.loc[sample_meta.index.isin(plate_df.columns)]
        meta_sorted = meta.sort_values("LC/MS_analyze_order")

        plate_df = plate_df.fillna(0).loc[:, meta_sorted.index]
        assert all(plate_df.columns == meta_sorted.index)

        deduped = plate_df.apply(clean_consecutive_carryover, axis=1)

        ranks = deduped.rank(axis=1, method="first", ascending=False)
        processed_plates.append(deduped.where(ranks <= max_detections, 0))

    final_matrix_all = pd.concat(processed_plates, axis=1)
    final_matrix_all = final_matrix_all.loc[:, pepbarcode.columns.intersection(final_matrix_all.columns)]
    return final_matrix_all.where(final_matrix_all > 0)


def intensity_cutoff(pepbarcode, percentile):
    """Step 2c: remove values below the given percentile of all detected barcode values.

    Returns (filtered matrix, cutoff, all detected values used to compute the cutoff).
    """
    all_value = pepbarcode.values.flatten()
    all_value = all_value[~np.isnan(all_value)]
    cutoff = np.percentile(all_value, percentile)
    return pepbarcode.where(pepbarcode >= cutoff), cutoff, all_value
