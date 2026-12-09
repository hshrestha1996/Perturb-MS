"""Step 3-4: per-barcode null model (modality test + Gaussian fit) and z-scaling."""

import numpy as np
import pandas as pd
from diptest import diptest
from sklearn.mixture import GaussianMixture

MODEL_UNIMODAL = "unimodal"
MODEL_RESCUED = "unimodal (rescued from bimodal: low peak separation)"
MODEL_BIMODAL = "bimodal (high-abundance peak)"
MODEL_NONE = "not modelled (too few detections)"


def calculate_ashman_d(values, random_state):
    """Ashman's D from a 2-component Gaussian mixture (full covariance)."""
    data = values.reshape(-1, 1)
    gmm = GaussianMixture(n_components=2, random_state=random_state).fit(data)
    m1, m2 = gmm.means_.flatten()
    v1, v2 = gmm.covariances_.flatten()
    return np.sqrt(2) * (abs(m1 - m2) / np.sqrt(v1 + v2))


def test_modality(pepbarcode, nm):
    """Hartigan's dip test and Ashman's D for every barcode with >= min_values detections."""
    results = []
    for peptide_id, row in pepbarcode.iterrows():
        values = row.dropna().values
        if len(values) >= nm["min_values"]:
            dip_stat, p_value = diptest(values)
            ashman_d = calculate_ashman_d(values, nm["ashman_gmm_random_state"])
            results.append({
                "Peptide": peptide_id,
                "Dip_Stat": dip_stat,
                "P_Value": p_value,
                "Ashman_D": ashman_d,
                "Is_Bimodal_P": p_value < nm["dip_p_bimodal"],
                "Is_Bimodal_Ashman": ashman_d > nm["ashman_d_bimodal"],
            })
    return pd.DataFrame(results)


def split_by_modality(pepbarcode, dip_results, nm):
    """Unimodal = dip P > 0.95, or bimodal by neither the dip test nor Ashman's D."""
    unimod = dip_results[
        (dip_results["P_Value"] > nm["dip_p_unimodal"])
        | ((dip_results["Is_Bimodal_P"] == False) & (dip_results["Is_Bimodal_Ashman"] == False))  # noqa: E712
    ]
    unimod_barcode = pepbarcode[pepbarcode.index.isin(unimod.Peptide)]
    bimod_temp = pepbarcode[pepbarcode.index.isin(unimod_barcode.index) == False]  # noqa: E712
    return unimod_barcode, bimod_temp


def _fit_two_component(x, nm):
    gmm = GaussianMixture(n_components=2, covariance_type="diag",
                          reg_covar=nm["gmm_reg_covar"], random_state=nm["gmm_random_state"])
    gmm.fit(x.reshape(-1, 1))
    return gmm.weights_, gmm.means_.flatten(), np.sqrt(gmm.covariances_.flatten())


def peak_separation(bimod_temp, nm):
    """log2 difference between the high and low peak of a 2-component fit."""
    results = []
    for peptide, row in bimod_temp.iterrows():
        x = row.dropna().values
        if len(x) < nm["min_values"]:
            continue
        _, means, stds = _fit_two_component(x, nm)
        high_idx, low_idx = np.argmax(means), np.argmin(means)
        results.append({
            "Peptide": peptide,
            "Mean": means[high_idx],
            "Std": stds[high_idx],
            "log2FC_peaks": means[high_idx] - means[low_idx],
        })
    return pd.DataFrame(results)


def fit_unimodal(unimod_barcode, nm):
    """1-component Gaussian fit; returns (Peptide/Mean/Std/filter table, per-barcode fits)."""
    rows, fits = [], {}
    for peptide, row in unimod_barcode.iterrows():
        x = row.dropna().values
        if len(x) < nm["min_values"]:
            continue
        gmm = GaussianMixture(n_components=1, covariance_type="diag", random_state=nm["gmm_random_state"])
        gmm.fit(x.reshape(-1, 1))
        mean = gmm.means_[0, 0]
        std = np.sqrt(gmm.covariances_[0, 0])
        rows.append({"Peptide": peptide, "Mean": mean, "Std": std})
        fits[peptide] = {"mean": mean, "std": std}
    stats = pd.DataFrame(rows, columns=["Peptide", "Mean", "Std"])
    stats["filter"] = stats.Mean - (2 * stats.Std)
    return stats, fits


def fit_bimodal_high_peak(bimod, nm):
    """2-component fit; the high-abundance peak defines Mean/Std. Returns (table, per-barcode fits)."""
    rows, fits = [], {}
    for peptide, row in bimod.iterrows():
        x = row.dropna().values
        if len(x) < nm["min_values"]:
            continue
        weights, means, stds = _fit_two_component(x, nm)
        high = np.argmax(means)
        rows.append({"Peptide": peptide, "Mean": means[high], "Std": stds[high]})
        fits[peptide] = {"weights": weights, "means": means, "stds": stds,
                         "mean": means[high], "std": stds[high]}
    df_peaks = pd.DataFrame(rows, columns=["Peptide", "Mean", "Std"])
    df_peaks["filter"] = df_peaks["Mean"] - (2 * df_peaks["Std"])
    return df_peaks, fits


def build_null_model(pepbarcode, nm):
    """Step 3: classify each barcode's distribution and estimate its signal Mean and SD."""
    dip_results = test_modality(pepbarcode, nm)
    unimod_barcode, bimod_temp = split_by_modality(pepbarcode, dip_results, nm)

    # Bimodal barcodes with poorly separated peaks are modelled as unimodal
    df_peaks_temp = peak_separation(bimod_temp, nm)
    rescued = df_peaks_temp[df_peaks_temp.log2FC_peaks < nm["peak_separation_rescue_log2"]].Peptide
    bimod_to_unimod = pepbarcode[pepbarcode.index.isin(rescued)]
    unimod_barcode = pd.concat([bimod_to_unimod, unimod_barcode], axis=0)

    unimod_filter, unimod_fits = fit_unimodal(unimod_barcode, nm)
    bimod = pepbarcode[~(pepbarcode.index.isin(unimod_filter.Peptide))]
    df_peaks, bimod_fits = fit_bimodal_high_peak(bimod, nm)

    combined_df = pd.concat([df_peaks, unimod_filter], axis=0).set_index("Peptide")
    std_unclipped = combined_df["Std"].copy()
    lower, upper = nm["sd_clip"]
    combined_df["Std"] = combined_df["Std"].clip(lower=lower, upper=upper)
    combined_df = combined_df.reindex(pepbarcode.index)

    model = pd.Series(MODEL_NONE, index=pepbarcode.index)
    model[model.index.isin(unimod_filter.Peptide)] = MODEL_UNIMODAL
    model[model.index.isin(bimod_to_unimod.index)] = MODEL_RESCUED
    model[model.index.isin(df_peaks.Peptide)] = MODEL_BIMODAL

    return {
        "dip_results": dip_results,
        "df_peaks_temp": df_peaks_temp,
        "bimod_to_unimod": bimod_to_unimod,
        "unimod_barcode": unimod_barcode,
        "unimod_fits": unimod_fits,
        "bimod": bimod,
        "bimod_fits": bimod_fits,
        "std_unclipped": std_unclipped,
        "combined_df": combined_df,
        "model": model,
    }


def null_model_table(null):
    """Per-barcode null-model summary written to disk (Std is the clipped SD used for z-scaling)."""
    combined = null["combined_df"]
    return pd.DataFrame({
        "Model": null["model"],
        "Mean": combined["Mean"],
        "Std_fit": null["std_unclipped"].reindex(combined.index),
        "Std": combined["Std"],
        "filter": combined["filter"],
    })


def zscore(pepbarcode, combined_df):
    """Step 4: z = (log2 value - barcode Mean) / clipped barcode SD."""
    return pepbarcode.subtract(combined_df["Mean"], axis=0).divide(combined_df["Std"], axis=0)
