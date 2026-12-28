"""
04_pathway_enrichment.py
Pre-ranked GSEA (MSigDB Hallmark 2020) and Over-Representation Analysis (ORA)
on Batch-Rescued DEGs from GSE161731.

Outputs:
  - results/tables/gsea_rescued_results.csv
  - results/tables/ora_rescued_results.csv
  - results/figures/fig4_pathway_enrichment_dotplot.png (+ .svg)
"""

from pathlib import Path

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES_DIR = ROOT / "results" / "tables"
FIGS_DIR = ROOT / "results" / "figures"

PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGS_DIR.mkdir(parents=True, exist_ok=True)

    rescued = pd.read_csv(TABLES_DIR / "deseq2_rescued_results.csv")

    # Deduplicate to unique HGNC symbols (keep highest |stat|)
    df_valid = rescued.dropna(subset=["stat", "symbol"]).copy()
    df_valid = df_valid[~df_valid["symbol"].str.startswith("ENSG")]
    df_valid["abs_stat"] = df_valid["stat"].abs()
    df_valid = (
        df_valid.sort_values("abs_stat", ascending=False)
        .drop_duplicates(subset=["symbol"], keep="first")
    )

    # 1. Pre-ranked GSEA against MSigDB Hallmark 2020 (1,000 permutations)
    rnk = df_valid[["symbol", "stat"]].sort_values("stat", ascending=False)
    n_perm = 1000
    print(f"[GSEA] Running pre-ranked GSEA on {len(rnk):,} ranked genes (MSigDB_Hallmark_2020, {n_perm} permutations) ...")
    pre_res = gp.prerank(
        rnk=rnk,
        gene_sets="MSigDB_Hallmark_2020",
        threads=1,
        min_size=15,
        max_size=500,
        permutation_num=n_perm,
        seed=42,
        outdir=None,
        verbose=False,
    )
    gsea_df = pre_res.res2d.copy()
    gsea_df["NES"] = pd.to_numeric(gsea_df["NES"], errors="coerce")
    gsea_df["FDR q-val"] = pd.to_numeric(gsea_df["FDR q-val"], errors="coerce")
    gsea_df["NOM p-val"] = pd.to_numeric(gsea_df["NOM p-val"], errors="coerce")
    gsea_df["lead_edge_count"] = gsea_df["Lead_genes"].fillna("").apply(
        lambda s: len([x for x in str(s).split(";") if x.strip()])
    )
    gsea_df = gsea_df.sort_values(["FDR q-val", "NES"], ascending=[True, False])
    gsea_df.to_csv(TABLES_DIR / "gsea_rescued_results.csv", index=False)
    print(f"[GSEA] Saved {len(gsea_df)} Hallmark terms. Significant (FDR < 0.05): {(gsea_df['FDR q-val'] < 0.05).sum()}")

    # 2. ORA on significant rescued Up/Down DEGs against expressed whole-blood background
    up_genes = df_valid.loc[(df_valid["padj"] < PADJ_CUTOFF) & (df_valid["log2FoldChange"] >= LFC_CUTOFF), "symbol"].tolist()
    dn_genes = df_valid.loc[(df_valid["padj"] < PADJ_CUTOFF) & (df_valid["log2FoldChange"] <= -LFC_CUTOFF), "symbol"].tolist()
    bg_genes = df_valid["symbol"].tolist()
    ora_frames = []
    for direction, glist in [("Upregulated", up_genes), ("Downregulated", dn_genes)]:
        if len(glist) >= 5:
            print(f"[ORA] Running Enrichr (MSigDB_Hallmark_2020, expressed background={len(bg_genes):,}) on {len(glist)} {direction} DEGs ...")
            try:
                enr = gp.enrichr(
                    gene_list=glist,
                    gene_sets="MSigDB_Hallmark_2020",
                    background=bg_genes,
                    outdir=None,
                )
                edf = enr.results.copy()
                edf["direction"] = direction
                ora_frames.append(edf)
            except Exception as exc:
                print(f"[WARN] ORA {direction} failed: {exc}")

    if ora_frames:
        ora_df = pd.concat(ora_frames, ignore_index=True)
        ora_df.to_csv(TABLES_DIR / "ora_rescued_results.csv", index=False)
        print(f"[ORA] Saved {len(ora_df)} rows to ora_rescued_results.csv")
    else:
        pd.DataFrame().to_csv(TABLES_DIR / "ora_rescued_results.csv", index=False)

    # 3. Build Figure 4: Q1 Pathway Enrichment Dotplot
    top_pos = gsea_df[gsea_df["NES"] > 0].head(10)
    top_neg = gsea_df[gsea_df["NES"] < 0].head(10)
    plot_df = pd.concat([top_pos, top_neg], ignore_index=True).drop_duplicates(subset=["Term"])
    plot_df = plot_df.sort_values("NES", ascending=True).copy()
    plot_df["neg_log10_fdr"] = -np.log10(plot_df["FDR q-val"].clip(lower=1e-4))
    plot_df["Term_clean"] = plot_df["Term"].str.replace("_", " ", regex=False)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial"],
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#444444",
        }
    )
    fig, ax = plt.subplots(figsize=(10.5, 7.2), dpi=300)
    fig.patch.set_facecolor("white")

    sc = ax.scatter(
        plot_df["NES"],
        range(len(plot_df)),
        s=plot_df["lead_edge_count"].clip(lower=5) * 9.5,
        c=plot_df["neg_log10_fdr"],
        cmap="viridis",
        edgecolor="#222222",
        linewidth=0.6,
        alpha=0.92,
        zorder=3,
    )
    ax.axvline(0, color="#555555", ls="--", lw=0.9, zorder=1)
    ax.grid(axis="x", color="#EEEEEE", lw=0.7, zorder=0)
    ax.set_yticks(range(len(plot_df)))
    ax.set_yticklabels(plot_df["Term_clean"], fontsize=8.8)
    ax.set_xlabel("Normalized Enrichment Score (NES)\n← Enriched in CoV_other   |   Enriched in COVID-19 →", fontsize=10)
    ax.set_title(
        "MSigDB Hallmark GSEA — Batch-Rescued RNA-seq Signature (GSE161731)",
        loc="left",
        fontweight="bold",
        fontsize=11.5,
        pad=14,
    )

    cbar = fig.colorbar(sc, ax=ax, shrink=0.75, pad=0.02)
    cbar.set_label("−log₁₀ (FDR q-value)", fontsize=9)

    # Size legend
    for sz in [10, 25, 40]:
        ax.scatter([], [], s=sz * 9.5, c="#777777", edgecolor="#222222", lw=0.6, label=f"{sz} genes")
    ax.legend(title="Lead-edge size", frameon=True, facecolor="#FAFAFA", edgecolor="#E0E0E0", fontsize=8, loc="lower right")

    plt.tight_layout()
    fig.savefig(FIGS_DIR / "fig4_pathway_enrichment_dotplot.png", dpi=300)
    fig.savefig(FIGS_DIR / "fig4_pathway_enrichment_dotplot.svg")
    plt.close(fig)
    print("[DONE] Saved fig4_pathway_enrichment_dotplot.png/.svg")


if __name__ == "__main__":
    main()
