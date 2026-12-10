#!/usr/bin/env python
"""
Abundance-scale comparison of single-cell proteomics (SCP) and scRNA-seq
in non-targeting control (NTC) cells.

The two modalities are compared on the same genes (genes quantified in both),
using log-scale abundances: log2 intensity for protein, log2(x + 1) normalised
expression for RNA.

Steps (each can be run on its own with --steps):

  cv       Coefficient of variation (CV) of each gene across NTC cells.
  cellcor  Cell-to-cell reproducibility: Pearson r between every pair of NTC cells.
  ksweep   Split-half reproducibility and gene-wise SD versus number of cells.
  sdstab   Gene-wise and sample-wise SD stability versus number of cells.

Every step starts from the same harmonised matrices (see load_data) and every
random step re-seeds its own generator, so steps give identical results whether
they are run together or separately.

Usage
-----
    python scripts/modalities_comparison.py                     # all steps
    python scripts/modalities_comparison.py --steps cv cellcor   # selected steps
    python scripts/modalities_comparison.py --outdir results_test
    python scripts/modalities_comparison.py --help

Run from the analysis folder (abundance_modalities_comparison/) or pass paths
explicitly; defaults are resolved relative to this script, so the working
directory does not matter.
"""

import argparse
import time
import warnings
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, NullFormatter
from scipy import stats

# ---------------------------------------------------------------------------
# Default parameters (all can be overridden on the command line)
# ---------------------------------------------------------------------------
ANALYSIS_DIR = Path(__file__).resolve().parent.parent

DEFAULTS = {
    "prot": ANALYSIS_DIR / "input" / "proteome_ntc.csv",   # UniProt accession x NTC cells, log2 intensity (NaN = not quantified)
    "rna": ANALYSIS_DIR / "input" / "RNA_ntc.csv.xz",      # gene x NTC cells, log2(x + 1) normalised expression
    "gene_map": ANALYSIS_DIR / "input" / "uniprot_to_gene.csv",  # columns: protein, gene
    "outdir": ANALYSIS_DIR / "output",
    "prot_min_detect": 0.50,   # keep proteins quantified in >= 50% of cells
    "rna_min_detect": 0.05,    # keep genes detected (> 0) in >= 5% of cells
    "prot_min_pairs": 100,     # min genes quantified in both cells for a protein cell-cell r
    "n_repeat": 1000,          # random draws per number of cells (ksweep, sdstab)
    "seed": 0,                 # seed of numpy.random.default_rng, reset at the start of each random step
}

# Numbers of cells (k) evaluated in the ksweep step
K_PROT = [1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 17, 20, 25, 30, 35, 40, 45]        # split-half: k <= n_cells / 2
K_RNA = [1, 2, 3, 5, 8, 10, 15, 20, 30, 40, 50, 60, 75, 100, 125, 150, 165, 175, 200]
K_SD_PROT = [2, 3, 5, 8, 10, 15, 20, 30, 40, 50, 60, 75, 91]                    # SD: any k up to all cells
K_SD_RNA = [2, 5, 10, 20, 40, 70, 100, 150, 200]
SPLIT_HALF_THRESHOLDS = [(0.97, "#1f6f8b"), (0.99, "#b3261e")]                 # r thresholds marked on the plot

# Numbers of cells (k) evaluated in the sdstab step
K_STEPS = {"Protein": [2, 3, 5, 8, 10, 15, 20, 30, 45, 60, 75, 91],
           "RNA": [2, 3, 5, 8, 10, 15, 20, 30, 45, 60, 75, 91, 125, 150, 200]}
SD_TOLERANCE_PCT = 5   # "stable" = mean SD within +/- this % of the value at the largest k

COLORS = {"RNA": "#2a78d6", "Protein": "#eb6834"}
STEPS = ["cv", "cellcor", "ksweep", "sdstab"]


def apply_style():
    """Figure style: editable text in Illustrator, Arial if installed."""
    mpl.rcParams["pdf.fonttype"] = 42          # embed fonts as TrueType -> text stays editable in Illustrator
    mpl.rcParams["ps.fonttype"] = 42           # same for .eps
    mpl.rcParams["svg.fonttype"] = "none"      # SVG: keep text as text, not outlines
    mpl.rcParams["font.family"] = "sans-serif"
    mpl.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]   # first one installed is used


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------
def load_data(prot_path, rna_path, map_path, prot_min_detect, rna_min_detect):
    """Read both matrices and return (prot, rna) restricted to the shared genes.

    Protein rows are mapped from UniProt accession (isoform suffix removed) to
    gene symbol; when several proteins map to one gene, the most often
    quantified protein is kept. Gene symbols are upper-cased in both matrices.
    """
    prot = pd.read_csv(prot_path, index_col=0)
    rna = pd.read_csv(rna_path, index_col=0)   # .csv, .csv.gz and .csv.xz are all read directly

    # protein IDs -> gene symbols (one row per gene: the most often quantified protein)
    acc2gene = pd.read_csv(map_path).dropna().set_index("protein")["gene"]
    prot.index = [acc2gene.get(str(a).split("-")[0]) for a in prot.index]
    prot = prot[prot.index.notna()]
    prot.index = prot.index.str.upper()
    prot = prot.loc[prot.notna().sum(axis=1).sort_values(ascending=False).index]
    prot = prot[~prot.index.duplicated()]
    rna.index = rna.index.str.upper()

    # detection filters, then keep genes measured in both so the two modalities are compared on the same genes
    prot = prot[prot.notna().mean(axis=1) >= prot_min_detect]
    rna = rna[(rna > 0).mean(axis=1) >= rna_min_detect]
    shared = prot.index.intersection(rna.index)
    prot, rna = prot.loc[shared], rna.loc[shared]
    print(f"Protein: {prot.shape[1]} NTC cells | RNA: {rna.shape[1]} NTC cells | shared genes: {len(shared):,}")
    return prot, rna


# ---------------------------------------------------------------------------
# Step "cv": CV per gene / protein in NTC
# ---------------------------------------------------------------------------
def compute_cv(prot, rna):
    """CV (%) of each gene across cells, on the linear scale.

    Protein CV uses quantified cells only (NaN skipped).
    """
    prot_lin = 2 ** prot          # log2 -> linear intensity
    rna_lin = 2 ** rna - 1        # log2(x + 1) -> normalised expression

    cv = pd.DataFrame({
        "RNA": rna_lin.std(axis=1, ddof=1) / rna_lin.mean(axis=1) * 100,
        "Protein": prot_lin.std(axis=1, ddof=1) / prot_lin.mean(axis=1) * 100,   # over quantified cells
    }).dropna()
    return cv


def report_cv(cv):
    w = stats.wilcoxon(cv["Protein"], cv["RNA"])   # paired by gene
    print(cv.describe().round(1))
    print(f"Median CV: RNA {cv.RNA.median():.1f}%, protein {cv.Protein.median():.1f}% | "
          f"protein lower for {(cv.Protein < cv.RNA).mean():.0%} of genes | Wilcoxon p = {w.pvalue:.1e}")


def plain_ticks(axis, lo, hi):
    # log-spaced axis, but labelled 10, 20, 50, 100 ... instead of 10^1, 10^2
    ticks = [t for t in (5, 10, 20, 50, 100, 200, 500, 1000) if lo <= t <= hi]
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_ticklabels([str(t) for t in ticks])
    axis.set_minor_formatter(NullFormatter())


def plot_cv(cv):
    """Left: ECDF of CV per modality. Right: protein vs RNA CV of the same gene."""
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    lo, hi = cv.min().min() * 0.9, cv.max().max() * 1.1

    # left: cumulative distribution (ECDF), linear x-axis cut at the 99th percentile
    xmax = np.percentile(cv.to_numpy(), 99)
    for k in ["RNA", "Protein"]:
        v = np.sort(cv[k].to_numpy())
        ax[0].step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=COLORS[k], lw=2,
                   label=f"{k}  (median {cv[k].median():.1f}%, n={len(v):,})")
        ax[0].axvline(cv[k].median(), color=COLORS[k], ls="--", lw=1)
    ax[0].set(xlim=(0, xmax), ylim=(0, 1.01), xlabel="CV across NTC cells (%)",
              ylabel="Cumulative fraction of genes", title="CV distribution")
    ax[0].legend(frameon=False, loc="lower right")

    ax[1].scatter(cv["RNA"], cv["Protein"], s=4, alpha=0.3, color="0.3", lw=0)
    ax[1].plot([lo, hi], [lo, hi], "k--", lw=1)
    ax[1].set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi), xlabel="RNA CV (%)", ylabel="Protein CV (%)",
              title=f"Same gene, n = {len(cv):,}")
    plain_ticks(ax[1].xaxis, lo, hi)
    plain_ticks(ax[1].yaxis, lo, hi)
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    return fig


def run_cv(prot, rna, outdir):
    cv = compute_cv(prot, rna)
    cv.to_csv(outdir / "cv_per_gene_NTC.csv")
    report_cv(cv)
    fig = plot_cv(cv)
    fig.savefig(outdir / "cv_NTC.pdf")      # vector; dpi isn't needed for PDF
    fig.savefig(outdir / "cv_NTC.svg")      # also opens in Illustrator with editable text
    return cv, fig


# ---------------------------------------------------------------------------
# Step "cellcor": cell-to-cell reproducibility
# ---------------------------------------------------------------------------
def compute_cell_cell_r(prot, rna, prot_min_pairs):
    """Every NTC cell is correlated with every other NTC cell across the shared genes (log scale)."""
    r_rna = np.corrcoef(rna.to_numpy().T)                         # n_RNA_cells x n_RNA_cells
    r_prot = prot.corr(min_periods=prot_min_pairs).to_numpy()     # pairwise-complete (skips missing values)

    pairs = {"RNA": r_rna[np.triu_indices_from(r_rna, k=1)],
             "Protein": r_prot[np.triu_indices_from(r_prot, k=1)]}
    per_cell = {"RNA": np.nanmedian(np.where(np.eye(len(r_rna), dtype=bool), np.nan, r_rna), axis=1),
                "Protein": np.nanmedian(np.where(np.eye(len(r_prot), dtype=bool), np.nan, r_prot), axis=1)}
    summary = pd.DataFrame({k: {"cells": len(per_cell[k]), "cell pairs": len(pairs[k]),
                                "median pairwise r": np.nanmedian(pairs[k]),
                                "IQR low": np.nanpercentile(pairs[k], 25), "IQR high": np.nanpercentile(pairs[k], 75)}
                            for k in pairs})
    return pairs, per_cell, summary


def plot_cell_cell_r(pairs, per_cell):
    """Left: distribution of all pairwise r. Right: per-cell median r, ranked."""
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    for i, k in enumerate(["RNA", "Protein"]):
        v = ax[0].violinplot(pairs[k][~np.isnan(pairs[k])], positions=[i], widths=0.7, showextrema=False)
        v["bodies"][0].set_facecolor(COLORS[k]); v["bodies"][0].set_alpha(0.5)
        ax[0].hlines(np.nanmedian(pairs[k]), i - 0.2, i + 0.2, color="k", lw=2)
        ax[0].text(i + 0.25, np.nanmedian(pairs[k]), f"{np.nanmedian(pairs[k]):.2f}", va="center")

        x = np.sort(per_cell[k])
        ax[1].plot(np.arange(1, len(x) + 1) / len(x) * 100, x, color=COLORS[k], lw=2, label=f"{k} ({len(x)} cells)")
    ax[0].set_xticks([0, 1], ["RNA", "Protein"])
    ax[0].set(ylabel="Pearson r between two NTC cells", title="Cell-to-cell similarity (all pairs)")
    ax[1].set(xlabel="Cells ranked by similarity (%)", ylabel="Median r of a cell to all other cells",
              title="Per-cell reproducibility")
    ax[1].legend(frameon=False)
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    return fig


def run_cellcor(prot, rna, outdir, prot_min_pairs):
    pairs, per_cell, summary = compute_cell_cell_r(prot, rna, prot_min_pairs)
    summary.to_csv(outdir / "cell_cell_reproducibility_NTC.csv")
    print(summary.round(3))
    fig = plot_cell_cell_r(pairs, per_cell)
    fig.savefig(outdir / "reproducibility_NTC.pdf", dpi=200)
    return summary, fig


# ---------------------------------------------------------------------------
# Step "ksweep": reproducibility and SD stability vs number of cells
#   split-half r: draw two NON-overlapping sets of k cells, average each set per
#                 gene, Pearson r between the two averages.
#   SD vs k     : SD of each gene across k random cells (log scale), averaged over genes.
#   Repeated n_repeat times per k.
# ---------------------------------------------------------------------------
def split_half_r(X, ks, rng, n_repeat):
    # X: genes x cells (log scale; NaN = missing). Returns mean and 2.5-97.5% range of r per k.
    rows = []
    n = X.shape[1]
    for k in ks:
        r = np.empty(n_repeat)
        for i in range(n_repeat):
            idx = rng.permutation(n)[: 2 * k]
            a, b = np.nanmean(X[:, idx[:k]], axis=1), np.nanmean(X[:, idx[k:]], axis=1)
            ok = ~np.isnan(a) & ~np.isnan(b)
            r[i] = np.corrcoef(a[ok], b[ok])[0, 1]
        rows.append({"k": k, "mean_r": r.mean(), "lo": np.percentile(r, 2.5), "hi": np.percentile(r, 97.5)})
    return pd.DataFrame(rows)


def sd_vs_k(X, ks, rng, n_repeat):
    rows = []
    n = X.shape[1]
    for k in ks:
        s = np.empty(n_repeat)
        for i in range(n_repeat):
            sub = X[:, rng.choice(n, k, replace=False)]
            s[i] = np.nanmean(np.nanstd(sub, axis=1, ddof=1))
        rows.append({"k": k, "mean_sd": s.mean(), "lo": np.percentile(s, 2.5), "hi": np.percentile(s, 97.5)})
    return pd.DataFrame(rows)


def k_reaching(df, thr):
    hit = df[df.mean_r >= thr]
    return int(hit.k.iloc[0]) if len(hit) else None


def compute_ksweep(prot, rna, seed, n_repeat):
    # one generator for the whole step; draw order: protein r, protein SD, RNA r, RNA SD
    rng = np.random.default_rng(seed)
    Xp, Xr = prot.to_numpy(float), rna.to_numpy(float)
    res = {"Protein": (split_half_r(Xp, K_PROT, rng, n_repeat), sd_vs_k(Xp, K_SD_PROT, rng, n_repeat)),
           "RNA": (split_half_r(Xr, K_RNA, rng, n_repeat), sd_vs_k(Xr, K_SD_RNA, rng, n_repeat))}
    return res


def plot_ksweep(res):
    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    for row, k_ in enumerate(["Protein", "RNA"]):
        rr, ss = res[k_]
        a = ax[row, 0]
        a.fill_between(rr.k, rr.lo, rr.hi, color=COLORS[k_], alpha=0.2, lw=0)
        a.plot(rr.k, rr.mean_r, "o-", color=COLORS[k_], ms=4)
        for thr, c in SPLIT_HALF_THRESHOLDS:
            kk = k_reaching(rr, thr)
            if kk is not None:
                a.hlines(thr, 0, kk, color=c, ls=":", lw=1)
                a.vlines(kk, rr.lo.min(), thr, color=c, ls=":", lw=1)
                a.annotate(f"r = {thr}, n = {kk}", (kk, thr), xytext=(8, -14), textcoords="offset points", color=c, fontsize=9)
        a.set(xlabel="No. of cells per set (k)", ylabel="Pearson r between two sets",
              title=f"{k_}: split-half correlation vs no. of cells")

        a = ax[row, 1]
        yerr = [(ss.mean_sd - ss.lo).clip(lower=0), (ss.hi - ss.mean_sd).clip(lower=0)]
        a.errorbar(ss.k, ss.mean_sd, yerr=yerr, fmt="o-", color=COLORS[k_], ms=4, capsize=2)
        a.set(xlabel="No. of cells", ylabel="Mean SD (gene-wise, log scale)", title=f"{k_}: SD stability vs no. of cells")
    for a in ax.ravel():
        a.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    return fig


def run_ksweep(prot, rna, outdir, seed, n_repeat):
    res = compute_ksweep(prot, rna, seed, n_repeat)
    for k_, (rr, ss) in res.items():
        rr.to_csv(outdir / f"split_half_r_vs_k_{k_}.csv", index=False)
        ss.to_csv(outdir / f"sd_vs_k_{k_}.csv", index=False)
        print(f"{k_}: r at k=1 = {rr.mean_r.iloc[0]:.3f}; cells needed for r >= 0.97: {k_reaching(rr, 0.97)}, "
              f"r >= 0.99: {k_reaching(rr, 0.99)}")
    fig = plot_ksweep(res)
    fig.savefig(outdir / "reproducibility_vs_cells_NTC.png", dpi=200)
    return res, fig


# ---------------------------------------------------------------------------
# Step "sdstab": SD stability vs number of cells, gene-wise and sample-wise
#   Gene-wise SD  : SD of each gene across k random cells, averaged over genes          (row-wise)
#   Sample-wise SD: average k random cells into one pseudo-sample, SD across all genes  (column-wise)
#   Each repeated n_repeat times per k (log scale).
#   Plots: (left)  SD as % of its final value, so protein (log2) and RNA (log2(x+1)) share one axis
#          (right) how much the SD estimate jumps between random draws (CV across repeats) = stability
# ---------------------------------------------------------------------------
def sd_draws(X, ks, mode, rng, n_repeat):
    # returns {k: array of n_repeat SD values}
    n, out = X.shape[1], {}
    for k in ks:
        vals = np.empty(n_repeat)
        for i in range(n_repeat):
            sub = X[:, rng.choice(n, k, replace=False)]
            if mode == "gene":
                vals[i] = np.nanmean(np.nanstd(sub, axis=1, ddof=1))
            else:
                vals[i] = np.nanstd(np.nanmean(sub, axis=1), ddof=1)
        out[k] = vals
    return out


def summarize(draws, n_cells):
    ref = draws[max(draws)].mean()                    # plateau = value at the largest k
    rows = []
    for k, v in draws.items():
        rows.append({"k": k, "mean_sd": v.mean(), "pct_of_final": v.mean() / ref * 100,
                     "lo_pct": np.percentile(v, 2.5) / ref * 100, "hi_pct": np.percentile(v, 97.5) / ref * 100,
                     "cv_of_estimate": v.std(ddof=1) / v.mean() * 100,
                     "independent_draws": k <= n_cells // 2})   # above n/2 draws overlap heavily
    return pd.DataFrame(rows)


def k_within(df, tol=SD_TOLERANCE_PCT):
    hit = df[(df.pct_of_final - 100).abs() <= tol]
    return int(hit.k.iloc[0]) if len(hit) else None


def compute_sdstab(prot, rna, seed, n_repeat):
    # one generator for the whole step; draw order: gene-wise protein, gene-wise RNA, sample-wise protein, sample-wise RNA
    rng = np.random.default_rng(seed)
    data = {"Protein": prot.to_numpy(float), "RNA": rna.to_numpy(float)}
    stab = {}
    for mode in ["gene", "sample"]:
        for m, X in data.items():
            stab[(mode, m)] = summarize(sd_draws(X, K_STEPS[m], mode, rng, n_repeat), X.shape[1])
    return stab


def plot_sdstab(stab):
    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    for row, mode in enumerate(["gene", "sample"]):
        for m in ["Protein", "RNA"]:
            d = stab[(mode, m)]
            a = ax[row, 0]
            a.fill_between(d.k, d.lo_pct, d.hi_pct, color=COLORS[m], alpha=0.2, lw=0)
            kk = k_within(d)
            a.plot(d.k, d.pct_of_final, "o-", color=COLORS[m], ms=4, lw=2,
                   label=f"{m} (within ±{SD_TOLERANCE_PCT}% from {kk} cells)")
            if kk is not None:
                a.axvline(kk, color=COLORS[m], ls=":", lw=1)
            a = ax[row, 1]
            di = d[d.independent_draws]
            a.plot(di.k, di.cv_of_estimate, "o-", color=COLORS[m], ms=4, lw=2, label=m)
        ax[row, 0].axhspan(100 - SD_TOLERANCE_PCT, 100 + SD_TOLERANCE_PCT, color="0.85", alpha=0.6, lw=0, zorder=0)
        ax[row, 0].axhline(100, color="k", ls="--", lw=1)
        ax[row, 0].set(xlabel="No. of cells", ylabel="SD as % of final value",
                       title=f"{mode.capitalize()}-wise SD vs no. of cells")
        ax[row, 1].set(xlabel="No. of cells", ylabel="Variation of SD between draws (CV, %)",
                       title=f"{mode.capitalize()}-wise SD: stability of the estimate", ylim=(0, None))
        ax[row, 0].legend(frameon=False, loc="lower right" if mode == "gene" else "upper right")
        ax[row, 1].legend(frameon=False)
    for a in ax.ravel():
        a.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    return fig


def run_sdstab(prot, rna, outdir, seed, n_repeat):
    stab = compute_sdstab(prot, rna, seed, n_repeat)
    for (mode, m), d in stab.items():
        d.to_csv(outdir / f"sd_stability_{mode}wise_{m}.csv", index=False)
        print(f"{mode}-wise SD, {m}: final SD = {d.mean_sd.iloc[-1]:.3f}; "
              f"within {SD_TOLERANCE_PCT}% of final from k = {k_within(d)} cells")
    fig = plot_sdstab(stab)
    fig.savefig(outdir / "sd_stability_gene_and_sample_wise_NTC.pdf")
    return stab, fig


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
def parse_args(argv=None):
    d = DEFAULTS
    p = argparse.ArgumentParser(
        description="Abundance-scale SCP vs scRNA-seq comparison in NTC cells.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    io = p.add_argument_group("input / output")
    io.add_argument("--prot", type=Path, default=d["prot"],
                    help="protein matrix: UniProt accession rows x cell columns, log2 intensity, empty = not quantified")
    io.add_argument("--rna", type=Path, default=d["rna"],
                    help="RNA matrix: gene rows x cell columns, log2(x + 1) normalised expression (.csv, .csv.gz or .csv.xz)")
    io.add_argument("--gene-map", type=Path, default=d["gene_map"],
                    help="UniProt accession -> gene symbol table with columns 'protein' and 'gene'")
    io.add_argument("--outdir", type=Path, default=d["outdir"], help="output folder (created if missing)")
    pa = p.add_argument_group("analysis parameters")
    pa.add_argument("--prot-min-detect", type=float, default=d["prot_min_detect"],
                    help="keep proteins quantified in at least this fraction of cells")
    pa.add_argument("--rna-min-detect", type=float, default=d["rna_min_detect"],
                    help="keep genes with expression > 0 in at least this fraction of cells")
    pa.add_argument("--prot-min-pairs", type=int, default=d["prot_min_pairs"],
                    help="cellcor: minimum genes quantified in both cells to compute a protein cell-cell r")
    pa.add_argument("--n-repeat", type=int, default=d["n_repeat"],
                    help="ksweep/sdstab: random draws per number of cells")
    pa.add_argument("--seed", type=int, default=d["seed"],
                    help="ksweep/sdstab: random seed (each step restarts from this seed)")
    p.add_argument("--steps", nargs="+", choices=STEPS + ["all"], default=["all"],
                   help="steps to run")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    steps = STEPS if "all" in args.steps else [s for s in STEPS if s in args.steps]
    plt.switch_backend("Agg")
    apply_style()
    warnings.filterwarnings("ignore", category=RuntimeWarning)   # empty-slice warnings for genes missing in a subset
    args.outdir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    prot, rna = load_data(args.prot, args.rna, args.gene_map, args.prot_min_detect, args.rna_min_detect)
    for step in steps:
        print(f"\n---- {step} ----")
        if step == "cv":
            run_cv(prot, rna, args.outdir)
        elif step == "cellcor":
            run_cellcor(prot, rna, args.outdir, args.prot_min_pairs)
        elif step == "ksweep":
            run_ksweep(prot, rna, args.outdir, args.seed, args.n_repeat)
        elif step == "sdstab":
            run_sdstab(prot, rna, args.outdir, args.seed, args.n_repeat)
        plt.close("all")
    print(f"\nDone in {time.time() - t0:.0f} s. Outputs in {args.outdir}")


if __name__ == "__main__":
    main()
