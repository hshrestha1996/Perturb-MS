"""Core pipeline (steps 1-5), run fully in memory so every result is bit-for-bit reproducible."""

from . import assignment, config, null_model, qc


def run_core(params, remove_problematic=True, plate_cleanup=True, verbose=True):
    """Run steps 1-5 and return every intermediate result.

    remove_problematic / plate_cleanup are switched off only by
    scripts/01_detect_carryover_barcodes.py, which reproduces the earlier pipeline
    iteration used to find the carry-over-prone barcodes.
    """
    log = print if verbose else (lambda *a, **k: None)
    res = {}

    # Step 1: log2 barcode intensities
    res["log2"] = qc.log2_transform(config.load_barcode_intensity(params))
    log(f"[1] barcodes x samples: {res['log2'].shape}")
    pepbarcode = res["log2"]

    # Step 2a: remove carry-over-prone barcodes
    if remove_problematic:
        pepbarcode = qc.remove_problematic(pepbarcode, config.load_problematic_barcodes(params))
        log(f"[2a] after removing problematic barcodes: {pepbarcode.shape}")
    res["after_problematic"] = pepbarcode

    # Step 2b: per-plate carry-over cleanup and top-N signals per barcode
    if plate_cleanup:
        pepbarcode = qc.plate_carryover_cleanup(
            pepbarcode, config.load_sample_meta(params), config.plate_patterns(params),
            params["qc"]["max_detections_per_plate"])
        log(f"[2b] per-plate cleanup done: {int(pepbarcode.count().sum())} detections remain")
    res["after_cleanup"] = pepbarcode

    # Step 2c: global low-intensity cutoff
    pepbarcode, cutoff, all_value = qc.intensity_cutoff(pepbarcode, params["qc"]["intensity_percentile_cutoff"])
    res["intensity_cutoff"], res["all_value"] = cutoff, all_value
    res["pepbarcode"] = pepbarcode
    log(f"[2c] bottom {params['qc']['intensity_percentile_cutoff']}% cutoff: {cutoff}")

    # Step 3: per-barcode null model
    res["null"] = null_model.build_null_model(pepbarcode, params["null_model"])
    log(f"[3] modelled barcodes: {int(res['null']['combined_df']['Mean'].notna().sum())}")

    # Step 4: z-scaling
    res["pepbarcode_z"] = null_model.zscore(pepbarcode, res["null"]["combined_df"])

    # Step 5: perturbation assignment
    barcode_map = config.load_barcode_map(params)
    final_data, categories = assignment.assign_perturbations(
        res["pepbarcode_z"], barcode_map,
        params["assignment"]["noise_z"], params["assignment"]["deltaz_threshold"])
    res["final_data"], res["categories"] = final_data, categories
    res["metatable"] = assignment.build_metatable(final_data, barcode_map)
    log("[5] " + ", ".join(f"{k}: {len(v)}" for k, v in categories.items()))
    return res
