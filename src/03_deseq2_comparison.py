"""
03_deseq2_comparison.py
Side-by-side PyDESeq2 Negative Binomial GLM comparison:
  - Model A (Naive):         ~ condition
  - Model B (Batch-Rescued): ~ batch + condition

Outputs:
  - results/tables/deseq2_naive_results.csv
  - results/tables/deseq2_rescued_results.csv
  - results/tables/model_comparison_summary.csv
  - results/figures/fig2_naive_vs_rescued_volcano.png (+ .svg)
  - results/figures/fig3_top_degs_heatmap.png (+ .svg)
"""

import argparse
import inspect
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from adjustText import adjust_text
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = ROOT / "data" / "processed"
TABLES_DIR = ROOT / "results" / "tables"
FIGS_DIR = ROOT / "results" / "figures"

PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0


def run_deseq2(counts_df: pd.DataFrame, meta_df: pd.DataFrame, use_batch: bool) -> pd.DataFrame:
    """Run PyDESeq2 supporting both design= (0.5+) and design_factors= (0.4.x) APIs."""
    sig = inspect.signature(DeseqDataSet.__init__)
    counts_t = counts_df.T.copy()  # samples x genes
    meta_sub = meta_df[["condition", "batch"]].copy()
    meta_sub["condition"] = pd.Categorical(meta_sub["condition"], categories=["CoV_other", "COVID19"])
    meta_sub["batch"] = pd.Categorical(meta_sub["batch"], categories=["Batch_1", "Batch_2"])

    if "design" in sig.parameters:
        formula = "~ batch + condition" if use_batch else "~ condition"
        dds = DeseqDataSet(
            counts=counts_t,
            metadata=meta_sub,
            design=formula,
            refit_cooks=True,
            n_cpus=1,
        )
    else:
        factors = ["batch", "condition"] if use_batch else ["condition"]
        dds = DeseqDataSet(
            counts=counts_t,
            metadata=meta_sub,
            design_factors=factors,
            refit_cooks=True,
            n_cpus=1,
        )

    dds.deseq2()
    stat_res = DeseqStats(
        dds,
        contrast=["condition", "COVID19", "CoV_other"],
        n_cpus=1,
    )
    stat_res.summary()
    res = stat_res.results_df.copy()
    res.index.name = "ensembl_id"
    return res.reset_index()


def label_volcano(ax, df: pd.DataFrame, title: str, subtitle: str) -> None:
    d = df.copy()
    d["padj_plot"] = d["padj"].fillna(1.0).clip(lower=1e-300)
    d["neg_log10_padj"] = -np.log10(d["padj_plot"])
    d["lfc"] = d["log2FoldChange"].fillna(0.0)

    sig_up = (d["padj_plot"] < PADJ_CUTOFF) & (d["lfc"] >= LFC_CUTOFF)
    sig_dn = (d["padj_plot"] < PADJ_CUTOFF) & (d["lfc"] <= -LFC_CUTOFF)
    ns = ~(sig_up | sig_dn)

    ax.scatter(d.loc[ns, "lfc"], d.loc[ns, "neg_log10_padj"], s=10, c="#BDBDBD", alpha=0.5, lw=0, label=f"NS (n={ns.sum():,})")
    ax.scatter(d.loc[sig_dn, "lfc"], d.loc[sig_dn, "neg_log10_padj"], s=16, c="#0072B2", alpha=0.82, lw=0, label=f"Down (n={sig_dn.sum():,})")
    ax.scatter(d.loc[sig_up, "lfc"], d.loc[sig_up, "neg_log10_padj"], s=16, c="#D55E00", alpha=0.82, lw=0, label=f"Up (n={sig_up.sum():,})")

    ax.axhline(-np.log10(PADJ_CUTOFF), color="#555555", ls="--", lw=0.85)
    ax.axvline(LFC_CUTOFF, color="#555555", ls="--", lw=0.85)
    ax.axvline(-LFC_CUTOFF, color="#555555", ls="--", lw=0.85)

    # Top 12 significant genes by padj
    top_df = d[sig_up | sig_dn].sort_values("padj_plot").head(12)
    texts = []
    for _, row in top_df.iterrows():
        lbl = str(row["symbol"])
        texts.append(
            ax.text(
                row["lfc"],
                row["neg_log10_padj"],
                lbl,
                fontsize=7.2,
                color="#1A1A1A",
                fontweight="medium",
            )
        )
    if texts:
        adjust_text(
            texts,
            ax=ax,
            arrowprops=dict(arrowstyle="-", color="#777777", lw=0.5),
            force_text=(0.3, 0.4),
        )

    ax.set_title(title, loc="left", fontweight="bold", fontsize=11, pad=18)
    ax.text(0.0, 1.015, subtitle, transform=ax.transAxes, fontsize=8.5, color="#444444")
    ax.set_xlabel("log₂ Fold Change (COVID-19 vs. CoV other)")
    ax.set_ylabel("−log₁₀ (adjusted p-value)")
    ax.legend(frameon=True, facecolor="#FAFAFA", edgecolor="#E0E0E0", fontsize=8, loc="upper left")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--replot", action="store_true", help="Load existing DESeq2 CSV tables and regenerate figures only.")
    args = parser.parse_args()

    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGS_DIR.mkdir(parents=True, exist_ok=True)

    counts = pd.read_csv(PROC_DIR / "counts_filtered.csv", index_col=0)
    meta = pd.read_csv(PROC_DIR / "metadata_clean.csv", index_col=0)
    sym_df = pd.read_csv(PROC_DIR / "ensembl_to_symbol.csv")
    counts = counts.loc[:, meta.index]

    naive_csv = TABLES_DIR / "deseq2_naive_results.csv"
    rescued_csv = TABLES_DIR / "deseq2_rescued_results.csv"
    if args.replot and naive_csv.exists() and rescued_csv.exists():
        print("[REPLOT] Loading saved DESeq2 tables (Model A & Model B)...")
        naive = pd.read_csv(naive_csv)
        rescued = pd.read_csv(rescued_csv)
    else:
        print("[DESEQ2] Running Model A (Naive): ~ condition ...")
        naive = run_deseq2(counts, meta, use_batch=False).merge(sym_df, on="ensembl_id", how="left")
        naive["symbol"] = naive["symbol"].fillna(naive["ensembl_id"])

        print("[DESEQ2] Running Model B (Batch-Rescued): ~ batch + condition ...")
        rescued = run_deseq2(counts, meta, use_batch=True).merge(sym_df, on="ensembl_id", how="left")
        rescued["symbol"] = rescued["symbol"].fillna(rescued["ensembl_id"])

    # Classify DEGs
    n_sig = (naive["padj"].fillna(1.0) < PADJ_CUTOFF) & (naive["log2FoldChange"].abs().fillna(0.0) >= LFC_CUTOFF)
    r_sig = (rescued["padj"].fillna(1.0) < PADJ_CUTOFF) & (rescued["log2FoldChange"].abs().fillna(0.0) >= LFC_CUTOFF)

    naive_set = set(naive.loc[n_sig, "ensembl_id"])
    rescued_set = set(rescued.loc[r_sig, "ensembl_id"])
    shared = naive_set & rescued_set
    naive_only = naive_set - rescued_set
    rescued_only = rescued_set - naive_set
    union_n = len(naive_set | rescued_set)
    jaccard = len(shared) / union_n if union_n > 0 else 0.0

    def tag_status(eid: str) -> str:
        if eid in shared:
            return "shared"
        if eid in naive_only:
            return "naive_only_removed"
        if eid in rescued_only:
            return "rescued_only_recovered"
        return "not_sig"

    if not args.replot:
        rescued["model_comparison"] = rescued["ensembl_id"].map(tag_status)
        naive["model_comparison"] = naive["ensembl_id"].map(tag_status)

        naive.sort_values("padj").to_csv(naive_csv, index=False)
        rescued.sort_values("padj").to_csv(rescued_csv, index=False)

        summary = pd.DataFrame(
            [
                {"metric": "total_genes_tested", "value": int(len(rescued))},
                {"metric": "naive_total_degs", "value": int(len(naive_set))},
                {"metric": "naive_up", "value": int(((naive["padj"].fillna(1) < PADJ_CUTOFF) & (naive["log2FoldChange"].fillna(0) >= LFC_CUTOFF)).sum())},
                {"metric": "naive_down", "value": int(((naive["padj"].fillna(1) < PADJ_CUTOFF) & (naive["log2FoldChange"].fillna(0) <= -LFC_CUTOFF)).sum())},
                {"metric": "rescued_total_degs", "value": int(len(rescued_set))},
                {"metric": "rescued_up", "value": int(((rescued["padj"].fillna(1) < PADJ_CUTOFF) & (rescued["log2FoldChange"].fillna(0) >= LFC_CUTOFF)).sum())},
                {"metric": "rescued_down", "value": int(((rescued["padj"].fillna(1) < PADJ_CUTOFF) & (rescued["log2FoldChange"].fillna(0) <= -LFC_CUTOFF)).sum())},
                {"metric": "shared_degs", "value": int(len(shared))},
                {"metric": "naive_only_removed", "value": int(len(naive_only))},
                {"metric": "naive_only_lost_padj", "value": int((rescued.loc[rescued["ensembl_id"].isin(naive_only), "padj"].fillna(1.0) >= PADJ_CUTOFF).sum())},
                {"metric": "rescued_only_recovered", "value": int(len(rescued_only))},
                {"metric": "rescued_only_gained_padj", "value": int((naive.loc[naive["ensembl_id"].isin(rescued_only), "padj"].fillna(1.0) >= PADJ_CUTOFF).sum())},
                {"metric": "jaccard_index", "value": round(float(jaccard), 4)},
                {"metric": "rescued_median_abs_lfc", "value": round(float(rescued.loc[r_sig, "log2FoldChange"].abs().median()) if r_sig.any() else 0.0, 3)},
            ]
        )
        summary.to_csv(TABLES_DIR / "model_comparison_summary.csv", index=False)
        print("\n[COMPARISON SUMMARY]")
        print(summary.to_string(index=False))

    # --- Figure 2: Side-by-side Volcano Plots ---
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial"],
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#444444",
        }
    )
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.8), dpi=300, sharey=False)
    fig.patch.set_facecolor("white")

    label_volcano(
        ax1,
        naive,
        "A. Model A — Naive (~ condition)",
        f"Total DEGs: {len(naive_set):,} | Unadjusted for sequencing batch",
    )
    label_volcano(
        ax2,
        rescued,
        "B. Model B — Batch-Rescued (~ batch + condition)",
        f"Total DEGs: {len(rescued_set):,} | Removed: {len(naive_only):,} | Recovered: {len(rescued_only):,} | Jaccard={jaccard:.2f}",
    )

    fig.suptitle(
        "GSE161731 Differential Expression: Naive vs. Batch-Rescued PyDESeq2 (padj < 0.05, |log₂FC| ≥ 1.0)",
        fontsize=12.5,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIGS_DIR / "fig2_naive_vs_rescued_volcano.png", dpi=300)
    fig.savefig(FIGS_DIR / "fig2_naive_vs_rescued_volcano.svg")
    plt.close(fig)
    print("[DONE] Saved fig2_naive_vs_rescued_volcano.png/.svg")

    # --- Figure 3: Clustered Z-score Heatmap of Top 35 Rescued DEGs ---
    top35 = (
        rescued.loc[r_sig]
        .sort_values("padj")
        .drop_duplicates(subset=["symbol"], keep="first")
        .head(35)
    )
    lib_sizes = counts.sum(axis=0)
    log_cpm = np.log2(counts.div(lib_sizes, axis=1) * 1e6 + 1.0)
    mat = log_cpm.loc[top35["ensembl_id"]].copy()
    mat.index = top35["symbol"].values
    # Row-wise Z-score clipped to [-2.5, 2.5]
    mat_z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    mat_z = mat_z.clip(-2.5, 2.5)

    cond_palette = {"COVID19": "#D55E00", "CoV_other": "#0072B2"}
    batch_palette = {"Batch_1": "#009E73", "Batch_2": "#CC79A7"}
    col_colors = pd.DataFrame(
        {
            "Condition": meta.loc[mat_z.columns, "condition"].map(cond_palette),
            "Batch": meta.loc[mat_z.columns, "batch"].map(batch_palette),
        },
        index=mat_z.columns,
    )

    g = sns.clustermap(
        mat_z,
        col_colors=col_colors,
        cmap="RdBu_r",
        vmin=-2.5,
        vmax=2.5,
        figsize=(12.2, 9.2),
        xticklabels=False,
        yticklabels=True,
        dendrogram_ratio=(0.12, 0.14),
        colors_ratio=0.032,
        cbar_pos=(0.02, 0.72, 0.020, 0.105),
        cbar_kws={"label": "Row Z-score\nlog₂(CPM+1)"},
    )
    g.fig.subplots_adjust(top=0.84, left=0.14)
    g.cax.set_position([0.025, 0.725, 0.018, 0.105])
    g.cax.tick_params(labelsize=8.0)
    g.cax.set_ylabel("Row Z-score\nlog₂(CPM+1)", fontsize=8.5, labelpad=4)
    g.ax_heatmap.set_ylabel("")
    g.ax_heatmap.tick_params(axis="y", labelsize=8.0)
    g.fig.suptitle(
        "Top 35 Batch-Rescued DEGs: COVID-19 vs. Seasonal CoV (GSE161731)",
        fontsize=13,
        fontweight="bold",
        y=0.97,
    )

    # Custom legend for Condition and Batch bars
    from matplotlib.patches import Patch
    legend_handles = [
        Patch(facecolor=cond_palette["COVID19"], label="COVID19"),
        Patch(facecolor=cond_palette["CoV_other"], label="CoV_other"),
        Patch(facecolor=batch_palette["Batch_1"], label="Batch_1"),
        Patch(facecolor=batch_palette["Batch_2"], label="Batch_2"),
    ]
    g.fig.legend(
        handles=legend_handles,
        loc="upper center",
        ncol=4,
        bbox_to_anchor=(0.54, 0.925),
        frameon=False,
        fontsize=9.5,
    )

    g.fig.savefig(FIGS_DIR / "fig3_top_degs_heatmap.png", dpi=300, bbox_inches="tight")
    g.fig.savefig(FIGS_DIR / "fig3_top_degs_heatmap.svg", bbox_inches="tight")
    plt.close(g.fig)
    print("[DONE] Saved fig3_top_degs_heatmap.png/.svg")


if __name__ == "__main__":
    main()
