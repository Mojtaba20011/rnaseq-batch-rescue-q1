"""
02_qc_and_pca.py
Quality control metrics, log2(CPM+1) PCA, and batch-effect variance audit
for GSE161731 (COVID-19 vs. Seasonal CoV).

Outputs:
  - results/tables/qc_metrics.csv
  - results/figures/fig1_qc_pca_batch.png (300 DPI)
  - results/figures/fig1_qc_pca_batch.svg (vector)
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = ROOT / "data" / "processed"
TABLES_DIR = ROOT / "results" / "tables"
FIGS_DIR = ROOT / "results" / "figures"

# Okabe-Ito colorblind-safe palette
OKABE_COND = {"COVID19": "#D55E00", "CoV_other": "#0072B2"}
OKABE_BATCH = {"Batch_1": "#009E73", "Batch_2": "#CC79A7"}
BATCH_MARKERS = {"Batch_1": "o", "Batch_2": "s"}


def compute_r2(scores: np.ndarray, labels: pd.Series) -> float:
    """Proportion of variance (eta-squared / R^2) explained by a categorical factor."""
    grand_mean = scores.mean()
    ss_tot = np.sum((scores - grand_mean) ** 2)
    if ss_tot == 0:
        return 0.0
    ss_between = 0.0
    for grp in labels.unique():
        vals = scores[labels.values == grp]
        ss_between += len(vals) * (vals.mean() - grand_mean) ** 2
    return float(ss_between / ss_tot)


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGS_DIR.mkdir(parents=True, exist_ok=True)

    counts = pd.read_csv(PROC_DIR / "counts_filtered.csv", index_col=0)
    meta = pd.read_csv(PROC_DIR / "metadata_clean.csv", index_col=0)
    counts = counts.loc[:, meta.index]

    # 1. Per-sample QC metrics
    lib_sizes = counts.sum(axis=0)
    detected_genes = (counts > 0).sum(axis=0)
    qc = meta[["subject_id", "condition", "batch", "gender", "age"]].copy()
    qc["library_size_reads"] = lib_sizes.values
    qc["library_size_M"] = qc["library_size_reads"] / 1e6
    qc["detected_genes"] = detected_genes.values
    qc.to_csv(TABLES_DIR / "qc_metrics.csv")

    # 2. log2(CPM + 1) on top 2,000 most variable genes
    cpm = counts.div(lib_sizes, axis=1) * 1e6
    log_cpm = np.log2(cpm + 1.0)
    top_genes = log_cpm.var(axis=1).nlargest(2000).index
    X = log_cpm.loc[top_genes].T.to_numpy()
    X_scaled = StandardScaler().fit_transform(X)

    pca = PCA(n_components=5, random_state=42)
    pcs = pca.fit_transform(X_scaled)
    evr = pca.explained_variance_ratio_ * 100

    for i in range(5):
        meta[f"PC{i+1}"] = pcs[:, i]

    r2_cond = [compute_r2(pcs[:, i], meta["condition"]) for i in range(5)]
    r2_batch = [compute_r2(pcs[:, i], meta["batch"]) for i in range(5)]

    print("[PCA] Variance explained PC1-PC5 (%):", [round(x, 2) for x in evr])
    print("[PCA] R^2 with Condition (PC1-PC5):", [round(x, 3) for x in r2_cond])
    print("[PCA] R^2 with Batch     (PC1-PC5):", [round(x, 3) for x in r2_batch])

    # 3. Build Q1 2x2 multi-panel Figure 1
    sns.set_theme(style="ticks", font_scale=0.95)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial"],
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#444444",
            "axes.linewidth": 0.9,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.6), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel A: Library Size by Batch & Condition
    ax = axes[0, 0]
    sns.boxplot(
        data=qc,
        x="batch",
        y="library_size_M",
        hue="condition",
        palette=OKABE_COND,
        showfliers=False,
        width=0.55,
        linewidth=1.0,
        ax=ax,
    )
    sns.stripplot(
        data=qc,
        x="batch",
        y="library_size_M",
        hue="condition",
        palette=OKABE_COND,
        dodge=True,
        alpha=0.55,
        size=4.2,
        edgecolor="#222222",
        linewidth=0.4,
        legend=False,
        ax=ax,
    )
    ax.set_title("A. Library Size by Batch & Condition", loc="left", fontweight="bold", pad=10)
    ax.set_xlabel("Sequencing Batch")
    ax.set_ylabel("Total Reads (Millions)")
    ax.legend(title="Condition", frameon=False, loc="upper right")

    # Panel B: PCA colored by Condition, shaped by Batch
    ax = axes[0, 1]
    for cond, c_col in OKABE_COND.items():
        for bth, b_mk in BATCH_MARKERS.items():
            sub = meta[(meta["condition"] == cond) & (meta["batch"] == bth)]
            ax.scatter(
                sub["PC1"],
                sub["PC2"],
                c=c_col,
                marker=b_mk,
                s=52,
                alpha=0.85,
                edgecolor="white",
                linewidth=0.5,
                label=f"{cond} ({bth}, n={len(sub)})",
            )
    ax.set_title("B. PCA Colored by Condition", loc="left", fontweight="bold", pad=10)
    ax.set_xlabel(f"PC1 ({evr[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({evr[1]:.1f}% variance)")
    ax.axhline(0, color="#DDDDDD", lw=0.7, ls="--", zorder=0)
    ax.axvline(0, color="#DDDDDD", lw=0.7, ls="--", zorder=0)
    ax.legend(frameon=True, facecolor="#FAFAFA", edgecolor="#E0E0E0", fontsize=7.8, loc="best")

    # Panel C: PCA colored by Batch (exposing technical artifact)
    ax = axes[1, 0]
    for bth, b_col in OKABE_BATCH.items():
        sub = meta[meta["batch"] == bth]
        ax.scatter(
            sub["PC1"],
            sub["PC2"],
            c=b_col,
            marker=BATCH_MARKERS[bth],
            s=56,
            alpha=0.88,
            edgecolor="white",
            linewidth=0.5,
            label=f"{bth} (n={len(sub)})",
        )
    ax.set_title("C. PCA Colored by Sequencing Batch", loc="left", fontweight="bold", pad=10)
    ax.set_xlabel(f"PC1 ({evr[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({evr[1]:.1f}% variance)")
    ax.axhline(0, color="#DDDDDD", lw=0.7, ls="--", zorder=0)
    ax.axvline(0, color="#DDDDDD", lw=0.7, ls="--", zorder=0)
    ax.legend(title="Batch", frameon=True, facecolor="#FAFAFA", edgecolor="#E0E0E0", fontsize=8.5)

    # Panel D: R^2 Variance Association across PC1-PC5
    ax = axes[1, 1]
    x = np.arange(5)
    w = 0.36
    bars_b = ax.bar(x - w / 2, r2_batch, width=w, color="#009E73", label="Batch (Technical)", edgecolor="#222222", lw=0.5)
    bars_c = ax.bar(x + w / 2, r2_cond, width=w, color="#D55E00", label="Condition (Biological)", edgecolor="#222222", lw=0.5)
    for bar in list(bars_b) + list(bars_c):
        h = bar.get_height()
        if h >= 0.02:
            ax.text(bar.get_x() + bar.get_width() / 2, h + 0.012, f"{h:.2f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels([f"PC{i+1}\n({evr[i]:.1f}%)" for i in range(5)])
    ax.set_ylim(0, max(max(r2_batch), max(r2_cond), 0.35) + 0.12)
    ax.set_title("D. Technical vs. Biological Variance (PC1–PC5)", loc="left", fontweight="bold", pad=10)
    ax.set_ylabel("Variance Explained (R²)")
    ax.legend(frameon=False, loc="upper right")

    n_total = len(meta)
    fig.suptitle(
        f"GSE161731 Quality Control & Batch-Effect Diagnostics (n = {n_total} unique patients; COVID-19 vs. Seasonal CoV)",
        fontsize=12.5,
        fontweight="bold",
        y=0.985,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    png_path = FIGS_DIR / "fig1_qc_pca_batch.png"
    svg_path = FIGS_DIR / "fig1_qc_pca_batch.svg"
    fig.savefig(png_path, dpi=300)
    fig.savefig(svg_path)
    plt.close(fig)
    print(f"[DONE] Saved {png_path.name} and {svg_path.name}")


if __name__ == "__main__":
    main()
