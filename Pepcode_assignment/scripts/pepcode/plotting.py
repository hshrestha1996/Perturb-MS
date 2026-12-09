"""Figures. Plotting code is kept as in the original notebook so the figures are unchanged."""

import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from scipy.stats import gaussian_kde, norm
from seaborn.utils import relative_luminance

N_COLS = 11


def _save(path, **kwargs):
    plt.savefig(path, **kwargs)
    plt.close("all")


def plot_barcodes_per_cell(df, path):
    """Donut chart of the number of detected barcodes per sample (capped at 4+)."""
    row_counts = df.count()
    row_counts_capped = row_counts.clip(upper=4)
    count_distribution = row_counts_capped.value_counts().sort_index()
    count_distribution.index = [str(i) if i < 4 else "4+" for i in count_distribution.index]

    plt.figure(figsize=(5, 5), facecolor="white")
    colors = sns.color_palette("viridis", len(count_distribution))
    wedges, texts, autotexts = plt.pie(
        count_distribution.values,
        autopct="%1.1f%%",
        startangle=140,
        colors=colors,
        pctdistance=0.85,
        explode=[0.05] * len(count_distribution),
        wedgeprops={"linewidth": 1, "edgecolor": "white", "width": 0.4},
    )
    plt.setp(autotexts, size=10)
    plt.legend(wedges, count_distribution.index, title="Barcode per sample",
               loc="center left", bbox_to_anchor=(1, 0, 0.5, 1))
    plt.title("Barcode distribution in each cell", fontsize=14)
    plt.tight_layout()
    _save(path)


def plot_detections_per_plate(df, plates, path, xlim=None, **hist_kwargs):
    """Histogram of detections per barcode, one panel per plate."""
    fig, axes = plt.subplots(2, 13, figsize=(26, 10), sharey=True)
    axes = axes.flatten()
    for ax, p in zip(axes, plates):
        plate_counts = df.filter(like=p).count(axis=1)
        ax.hist(plate_counts, **hist_kwargs)
        ax.set_title(p, fontsize=10)
        ax.set_xlabel("Detections")
        ax.set_ylabel("Freq")
        if xlim is not None:
            ax.set_xlim(*xlim)
    for ax in axes[len(plates):]:
        ax.axis("off")
    plt.suptitle("Distribution of detections per barcode across plates", fontsize=14)
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    _save(path)


def plot_intensity_histogram(all_value, cutoff, path):
    plt.hist(all_value, bins=50, color="lightgrey", edgecolor="black", linewidth=0.5)
    plt.axvline(cutoff, linestyle="--", linewidth=2, color="red")
    plt.xlabel("Value")
    plt.ylabel("Frequency")
    plt.title("Histogram of all values in pepbarcode\nBottom 10% cutoff shown")
    _save(path)


def _grid(n):
    n_rows = int(np.ceil(n / N_COLS))
    fig, axes = plt.subplots(n_rows, N_COLS, figsize=(22, n_rows * 2))
    return fig, axes.flatten()


def plot_kde_grid(df, path, bw, line=None):
    """Kernel density of each barcode's values; line = None, 'median' or 'mean'."""
    fig, axes = _grid(df.shape[0])
    for i in range(len(axes)):
        if i >= df.shape[0]:
            axes[i].axis("off")
            continue
        x = df.iloc[i].dropna().values
        row_name = df.index[i]
        n = len(x)
        if len(x) < 2 or np.all(x == x[0]):
            axes[i].text(0.5, 0.5, "Not enough variation", ha="center", va="center")
            axes[i].set_title(row_name, fontsize=10)
            axes[i].axis("off")
            continue
        kde = gaussian_kde(x, bw_method=bw)
        xs = np.linspace(0, 17, 300)
        axes[i].plot(xs, kde(xs))
        if line == "median":
            axes[i].axvline(np.median(x), color="grey", linestyle="--", linewidth=1)
        elif line == "mean":
            axes[i].axvline(x.mean(), color="grey", linestyle="--", linewidth=1)
        axes[i].set_title(f"{row_name} (n={n})", fontsize=10)
        axes[i].set_xlabel("Abundance", fontsize=8)
        axes[i].set_ylabel("Density", fontsize=8)
    plt.tight_layout()
    _save(path)


def plot_peak_separation(df_peaks_temp, threshold, path):
    plt.figure(figsize=(6, 4))
    plt.hist(df_peaks_temp.log2FC_peaks, bins=20, color="lightgrey", edgecolor="black", linewidth=0.8)
    plt.xlabel("Log2FC difference between peaks")
    plt.ylabel("Count")
    plt.title("Distribution of difference between high and low peak")
    plt.tight_layout()
    plt.axvline(threshold, color="red", linestyle="--", linewidth=1)
    _save(path)


def plot_unimodal_fits(df, fits, path):
    """Histogram, 1-component Gaussian, mean (red) and mean - 2 SD (blue) per barcode."""
    fig, axes = _grid(df.shape[0])
    i = -1
    for i, (peptide, row) in enumerate(df.iterrows()):
        ax = axes[i]
        x = row.dropna().values
        if peptide not in fits:
            ax.axis("off")
            continue
        mean, std = fits[peptide]["mean"], fits[peptide]["std"]
        xs = np.linspace(0, 15, 400)
        ax.hist(x, bins=10, density=True, color="lightgrey", edgecolor="black", linewidth=0.5)
        ax.plot(xs, norm.pdf(xs, mean, std), color="black", linewidth=1.0)
        ax.axvline(mean, linestyle=":", color="red", linewidth=1.6)
        ax.axvline(mean - 2 * std, linestyle=":", color="blue", linewidth=1.6)
        ax.set_title(f"{peptide} (n={len(x)})", fontsize=10)
        ax.set_xlim(0, 15)
    for j in range(i + 1, len(axes)):
        axes[j].axis("off")
    plt.tight_layout()
    _save(path)


def plot_bimodal_fits(df, fits, path):
    """Histogram, 2-component mixture, high-peak mean (red) and mean - 2 SD (blue) per barcode."""
    fig, axes = _grid(df.shape[0])
    i = -1
    for i, (peptide, row) in enumerate(df.iterrows()):
        ax = axes[i]
        x = row.dropna().values
        if peptide not in fits:
            ax.axis("off")
            continue
        f = fits[peptide]
        xs = np.linspace(0, 15, 400)
        ax.hist(x, bins=10, density=True, color="lightgrey", edgecolor="black", linewidth=0.5)
        mixture = np.zeros_like(xs)
        for w, m, s in zip(f["weights"], f["means"], f["stds"]):
            mixture += w * norm.pdf(xs, m, s)
        ax.plot(xs, mixture, linestyle="--", linewidth=0.8, color="black")
        ax.axvline(f["mean"], linestyle=":", linewidth=1.6, color="red")
        ax.axvline(f["mean"] - (2 * f["std"]), linestyle=":", linewidth=1.6, color="blue")
        ax.set_title(f"{peptide} (n={len(x)})", fontsize=10)
        ax.set_xlim(0, 15)
    for j in range(i + 1, len(axes)):
        axes[j].axis("off")
    plt.tight_layout()
    _save(path)


def plot_sd_histogram(std, bins, path):
    plt.figure(figsize=(6, 4))
    plt.hist(std.dropna(), bins=bins, color="lightgrey", edgecolor="black", linewidth=0.8)
    plt.xlabel("Standard Deviation")
    plt.ylabel("Count")
    plt.xlim(0, 3)
    plt.title("Distribution of Peptide Standard Deviations")
    plt.tight_layout()
    _save(path)


def plot_assignment_categories(counts, path):
    """Bar plot of assignment categories.

    Note: as in the original notebook, this sets the seaborn 'whitegrid' theme, which
    persists for the figures drawn after it.
    """
    import pandas as pd

    df = pd.DataFrame(counts, index=[0]).melt(var_name="Category", value_name="Count")
    sns.set_theme(style="whitegrid")
    plt.figure(figsize=(8, 5))
    custom_palette = {"no KO": "#95a5a6", "1 KO": "#27ae60", "2 KO": "#e67e22", ">2 KO": "#c0392b"}
    ax = sns.barplot(x="Category", y="Count", data=df, palette=custom_palette)
    for p in ax.patches:
        height = p.get_height()
        if height > 0:
            ax.annotate(f"{int(height)}", (p.get_x() + p.get_width() / 2.0, height),
                        ha="center", va="bottom", fontsize=12, fontweight="bold", color="black",
                        xytext=(0, 5), textcoords="offset points")
    plt.title("Distribution of Pepcode Targets", fontsize=14, fontweight="bold", pad=20)
    plt.ylabel("Number of Samples", fontsize=12)
    plt.xlabel("")
    sns.despine(left=True)
    plt.tight_layout()
    _save(path)


CLASS_ORDER = ["Double KO", "Single KO", "NTC only", "Multi KO", "Unassigned"]
CLASS_COL = {"Double KO": "#2a78d6", "Single KO": "#eb6834", "NTC only": "#1baf7a",
             "Multi KO": "#eda100", "Unassigned": "#c9c8c3"}


def plot_ko_class_comparison(df, path):
    """Samples by number of barcodes (before) vs by number of KO genes (after)."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharex=True, sharey=True)
    for ax, col, title in [(axes[0], "barcode_class", "A. Before: by number of barcodes"),
                           (axes[1], "KO_class", "B. After: by number of KO genes")]:
        counts = df[col].value_counts().reindex(CLASS_ORDER[::-1]).fillna(0).astype(int)
        bars = ax.barh(counts.index, counts.values, height=0.6, color=[CLASS_COL[c] for c in counts.index])
        ax.bar_label(bars, labels=[f"{v}  ({100 * v / len(df):.1f}%)" for v in counts.values],
                     padding=4, fontsize=9)
        ax.set_title(title, loc="left")
        ax.set_xlabel("Samples")
    axes[0].set_xlim(0, df["KO_class"].value_counts().max() * 1.3)
    plt.tight_layout()
    _save(path, dpi=300)


def plot_carryover_traces(carryover, barcode_qc, meta_sorted, path):
    """z-score of each flagged barcode across the injection order."""
    n_barcodes = carryover.shape[0]
    x = meta_sorted["LC/MS_analyze_order"]
    fig, axes = plt.subplots(nrows=n_barcodes, ncols=1, figsize=(20, n_barcodes * 4), sharex=True)
    if n_barcodes == 1:
        axes = [axes]
    for ax, barcode in zip(axes, carryover.index):
        ax.plot(x, carryover.loc[barcode], marker="o", color="grey", linewidth=0.5)
        ax.set_ylabel(barcode, rotation=0, ha="right", va="center", fontsize=8)
        ax.set_ylim(-2, 4)
        if barcode_qc.loc[barcode, "has_consecutive_runs"]:
            ax.set_facecolor("#fff2f2")
    axes[-1].set_xlabel("LC/MS analyze order")
    plt.tight_layout()
    _save(path)


def plot_parameter_sweep(df_results, path):
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    fig.suptitle("Effect of Noise and DeltaZ Threshold on KO Classification", fontsize=16)
    axes = axes.flatten()
    for i, metric in enumerate(["noKO", "1KO", "2KO", ">2KO"]):
        pivot_table = df_results.pivot(index="noise", columns="deltaz_threshold", values=metric)
        pivot_table = pivot_table.sort_index(ascending=False)
        sns.heatmap(pivot_table, ax=axes[i], cmap="viridis", annot=False,
                    cbar_kws={"label": "Count"})
        # Cell labels written directly: seaborn 0.12 with matplotlib >= 3.8 labels only the first row
        mesh = axes[i].collections[0]
        rgba = mesh.cmap(mesh.norm(pivot_table.values))
        for r in range(pivot_table.shape[0]):
            for c in range(pivot_table.shape[1]):
                lum = relative_luminance(rgba[r, c])
                axes[i].text(c + 0.5, r + 0.5, f"{int(pivot_table.iat[r, c]):d}", ha="center", va="center",
                             color=".15" if lum > .408 else "w")
        axes[i].set_title(f"Count of {metric}")
        axes[i].set_xlabel("DeltaZ Threshold")
        axes[i].set_ylabel("Noise Threshold")
    plt.tight_layout()
    _save(path)


def plot_target_vs_proteome_mean(pass_mask, path):
    counts = [pass_mask.sum(), (~pass_mask).sum()]
    labels = ["Target < Proteome Mean", "Target ≥ Proteome Mean"]
    plt.figure()
    plt.pie(counts, labels=labels, autopct="%1.1f%%")
    plt.title("Target Protein Abundance vs Proteome Mean in that Sample")
    _save(path)


def plot_replicates_per_gene(replicate_counts, path):
    replicate_counts = replicate_counts.sort_values("n_replicates", ascending=False)
    plt.figure(figsize=(10, 5))
    plt.bar(replicate_counts["Target_gene"], replicate_counts["n_replicates"],
            color="lightgrey", linewidth=0.5, edgecolor="black")
    plt.xticks(rotation=90)
    plt.ylabel("Number of replicates")
    plt.xlabel("Target gene")
    plt.title("No of replicates per target gene")
    plt.grid(False)
    plt.tight_layout()
    _save(path)


def plot_target_log2fc(per_gene, path):
    df_plot = per_gene.sort_values("log2FC_targetvsKO")
    values = df_plot["log2FC_targetvsKO"]
    colors = plt.cm.Blues_r(plt.Normalize(vmin=-7, vmax=0)(values))
    plt.figure(figsize=(4, 10))
    plt.barh(df_plot.index, values, color=colors, edgecolor="black")
    plt.axvline(0, linewidth=1)
    plt.ylabel("Target gene")
    plt.xlabel("log2FC (target vs KO) ")
    plt.xticks(rotation=90, ha="right")
    plt.grid(False)
    plt.tight_layout()
    _save(path)
