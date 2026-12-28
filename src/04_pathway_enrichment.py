"""
04_pathway_enrichment.py
Pre-ranked GSEA (MSigDB Hallmark 2020, 10,000 permutations, ranked by signed Wald stat)
executed on both Batch-Rescued Model B (n=95) and Clean Clinical Model C (n=91),
plus side-by-side NES concordance comparison and expressed-background ORA on GSE161731.

Outputs:
  - results/tables/gsea_rescued_results.csv
  - results/tables/gsea_modelC_results.csv
  - results/tables/gsea_modelB_vs_modelC_comparison.csv
  - results/tables/gsea_summary.json
  - results/tables/ora_rescued_results.csv
  - results/figures/fig4_pathway_enrichment_dotplot.png (+ .svg)
"""

import json
from pathlib import Path

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adjustText import adjust_text
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parent.parent
TABLES_DIR = ROOT / "results" / "tables"
FIGS_DIR = ROOT / "results" / "figures"

PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0
N_PERM = 10000
GENE_SET_LIB = "MSigDB_Hallmark_2020"
SEED = 42


def prepare_unique_symbols(df: pd.DataFrame) -> pd.DataFrame:
    """Drop missing stats/symbols, remove unmapped ENSG IDs, deduplicate by max |stat|."""
    df_valid = df.dropna(subset=["stat", "symbol"]).copy()
    df_valid["symbol"] = df_valid["symbol"].astype(str)
    df_valid = df_valid[~df_valid["symbol"].str.startswith("ENSG")].copy()
    df_valid["abs_stat"] = df_valid["stat"].abs()
    df_valid = (
        df_valid.sort_values("abs_stat", ascending=False)
        .drop_duplicates(subset=["symbol"], keep="first")
    )
    return df_valid


def run_prerank_gsea(df: pd.DataFrame, n_perm: int = N_PERM, label: str = "Model") -> tuple[pd.DataFrame, int]:
    """Run deterministic pre-ranked GSEA ranked by signed Wald statistic."""
    df_valid = prepare_unique_symbols(df)
    rnk = df_valid[["symbol", "stat"]].sort_values("stat", ascending=False)
    print(
        f"[GSEA:{label}] Running pre-ranked GSEA on {len(rnk):,} ranked genes "
        f"({GENE_SET_LIB}, {n_perm:,} permutations, ranked by signed Wald stat) ..."
    )
    pre_res = gp.prerank(
        rnk=rnk,
        gene_sets=GENE_SET_LIB,
        threads=1,
        min_size=15,
        max_size=500,
        permutation_num=n_perm,
        seed=SEED,
        outdir=None,
        verbose=False,
    )
    gsea_df = pre_res.res2d.copy()
    for col in ["NES", "FDR q-val", "NOM p-val", "FWER p-val"]:
        if col in gsea_df.columns:
            gsea_df[col] = pd.to_numeric(gsea_df[col], errors="coerce")
    gsea_df["lead_edge_count"] = gsea_df["Lead_genes"].fillna("").apply(
        lambda s: len([x for x in str(s).split(";") if x.strip()])
    )
    gsea_df = gsea_df.sort_values(["FDR q-val", "NES"], ascending=[True, False]).reset_index(drop=True)
    n_sig = int((gsea_df["FDR q-val"] < PADJ_CUTOFF).sum())
    print(f"[GSEA:{label}] Completed: {len(gsea_df)} Hallmark terms tested | Significant (FDR < 0.05): {n_sig}")
    return gsea_df, len(rnk)


def build_model_comparison(gsea_b: pd.DataFrame, gsea_c: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Compare NES, FDR, and direction concordance between Model B and Clean Model C."""
    cols_keep = ["Term", "NES", "NOM p-val", "FDR q-val", "lead_edge_count"]
    b_sub = gsea_b[cols_keep].rename(
        columns={
            "NES": "NES_B",
            "NOM p-val": "NOM_p_B",
            "FDR q-val": "FDR_B",
            "lead_edge_count": "lead_edge_B",
        }
    )
    c_sub = gsea_c[cols_keep].rename(
        columns={
            "NES": "NES_C",
            "NOM p-val": "NOM_p_C",
            "FDR q-val": "FDR_C",
            "lead_edge_count": "lead_edge_C",
        }
    )
    comp = b_sub.merge(c_sub, on="Term", how="inner")
    comp["same_direction"] = (comp["NES_B"] * comp["NES_C"]) > 0
    comp["sig_B"] = comp["FDR_B"] < PADJ_CUTOFF
    comp["sig_C"] = comp["FDR_C"] < PADJ_CUTOFF

    def classify_status(row: pd.Series) -> str:
        if row["sig_B"] and row["sig_C"]:
            return "Conserved_Sig"
        if row["sig_B"] and not row["sig_C"]:
            return "ModelB_Only"
        if not row["sig_B"] and row["sig_C"]:
            return "ModelC_Only"
        return "NS"

    comp["status"] = comp.apply(classify_status, axis=1)
    comp = comp.sort_values(["FDR_C", "NES_C"], ascending=[True, False]).reset_index(drop=True)

    r_pearson, _ = pearsonr(comp["NES_B"], comp["NES_C"])
    r_spearman, _ = spearmanr(comp["NES_B"], comp["NES_C"])
    n_same_dir = int(comp["same_direction"].sum())
    stats = {
        "n_terms_matched": int(len(comp)),
        "sig_pathways_B": int(comp["sig_B"].sum()),
        "sig_pathways_C": int(comp["sig_C"].sum()),
        "conserved_sig_pathways": int((comp["status"] == "Conserved_Sig").sum()),
        "modelB_only_sig": int((comp["status"] == "ModelB_Only").sum()),
        "modelC_only_sig": int((comp["status"] == "ModelC_Only").sum()),
        "direction_concordant_terms": n_same_dir,
        "direction_concordance_pct": round(100.0 * n_same_dir / len(comp), 1) if len(comp) else 0.0,
        "nes_pearson_r": round(float(r_pearson), 4),
        "nes_spearman_rho": round(float(r_spearman), 4),
    }
    return comp, stats


def clean_term_name(term: str) -> str:
    return str(term).replace("_", " ").strip()


def build_figure4(gsea_c: pd.DataFrame, comp_df: pd.DataFrame, comp_stats: dict, model_c_n: int) -> None:
    """Render Q1 2-panel Figure 4: Clean Model C dotplot + Model B vs. Model C NES scatter."""
    top_pos = gsea_c[gsea_c["NES"] > 0].head(10)
    top_neg = gsea_c[gsea_c["NES"] < 0].head(10)
    plot_df = pd.concat([top_pos, top_neg], ignore_index=True).drop_duplicates(subset=["Term"])
    plot_df = plot_df.sort_values("NES", ascending=True).copy()
    plot_df["neg_log10_fdr"] = -np.log10(plot_df["FDR q-val"].clip(lower=1.0 / N_PERM))
    plot_df["Term_clean"] = plot_df["Term"].map(clean_term_name)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial"],
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#444444",
        }
    )

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(15.5, 7.6), dpi=300, gridspec_kw={"width_ratios": [1.18, 1.0]}
    )
    fig.patch.set_facecolor("white")

    # Panel A: Clean Model C Dotplot
    sc = ax1.scatter(
        plot_df["NES"],
        range(len(plot_df)),
        s=plot_df["lead_edge_count"].clip(lower=5) * 9.0,
        c=plot_df["neg_log10_fdr"],
        cmap="viridis",
        vmin=0.0,
        vmax=4.0,
        edgecolor="#222222",
        linewidth=0.6,
        alpha=0.92,
        zorder=3,
    )
    ax1.axvline(0, color="#555555", ls="--", lw=0.9, zorder=1)
    ax1.grid(axis="x", color="#EEEEEE", lw=0.7, zorder=0)
    ax1.set_yticks(range(len(plot_df)))
    ax1.set_yticklabels(plot_df["Term_clean"], fontsize=8.4)
    ax1.set_xlabel("Normalized Enrichment Score (NES) — Clean Model C\n← Enriched in CoV_other   |   Enriched in COVID-19 →", fontsize=9.6)
    ax1.set_title(
        f"A. Clean Model C Hallmark GSEA (n={model_c_n}, {N_PERM:,} perms)",
        loc="left",
        fontweight="bold",
        fontsize=11.0,
        pad=12,
    )

    cbar = fig.colorbar(sc, ax=ax1, shrink=0.72, pad=0.02)
    cbar.set_label("−log₁₀ (FDR q-value; floor < 10⁻⁴)", fontsize=8.6)

    for sz in [10, 25, 40]:
        ax1.scatter([], [], s=sz * 9.0, c="#777777", edgecolor="#222222", lw=0.6, label=f"{sz} genes")
    ax1.legend(
        title="Lead-edge size",
        frameon=True,
        facecolor="#FAFAFA",
        edgecolor="#E0E0E0",
        fontsize=7.8,
        loc="lower right",
    )

    # Panel B: Model B vs. Clean Model C NES Concordance
    palette = {
        "Conserved_Sig": ("#009E73", f"Conserved Sig (n={comp_stats['conserved_sig_pathways']})"),
        "ModelB_Only": ("#E69F00", f"Model B Only (n={comp_stats['modelB_only_sig']})"),
        "ModelC_Only": ("#0072B2", f"Model C Only (n={comp_stats['modelC_only_sig']})"),
        "NS": ("#BDBDBD", f"NS Both (n={int((comp_df['status'] == 'NS').sum())})"),
    }
    for st, (col, lbl) in palette.items():
        sub = comp_df[comp_df["status"] == st]
        if len(sub) > 0:
            ax2.scatter(
                sub["NES_B"],
                sub["NES_C"],
                c=col,
                s=52 if st != "NS" else 34,
                alpha=0.88,
                edgecolor="#222222" if st != "NS" else "white",
                lw=0.5,
                label=lbl,
                zorder=4 if st == "Conserved_Sig" else 3,
            )

    lims = [
        min(comp_df["NES_B"].min(), comp_df["NES_C"].min()) - 0.35,
        max(comp_df["NES_B"].max(), comp_df["NES_C"].max()) + 0.35,
    ]
    ax2.plot(lims, lims, color="#D55E00", ls="--", lw=1.0, zorder=1, label="y = x (identical NES)")
    ax2.axhline(0, color="#CCCCCC", ls=":", lw=0.8, zorder=0)
    ax2.axvline(0, color="#CCCCCC", ls=":", lw=0.8, zorder=0)
    ax2.set_xlim(lims)
    ax2.set_ylim(lims)

    highlight_terms = {
        "MYC_TARGETS_V1": "Myc Targets V1",
        "Myc Targets V1": "Myc Targets V1",
        "E2F_TARGETS": "E2F Targets",
        "E2F Targets": "E2F Targets",
        "OXIDATIVE_PHOSPHORYLATION": "OxPhos",
        "Oxidative Phosphorylation": "OxPhos",
        "G2M_CHECKPOINT": "G2-M Checkpoint",
        "G2-M Checkpoint": "G2-M Checkpoint",
        "INTERFERON_ALPHA_RESPONSE": "IFN-α Response",
        "Interferon Alpha Response": "IFN-α Response",
        "INTERFERON_GAMMA_RESPONSE": "IFN-γ Response",
        "Interferon Gamma Response": "IFN-γ Response",
        "IL6_JAK_STAT3_SIGNALING": "IL-6/JAK/STAT3",
        "IL-6/JAK/STAT3 Signaling": "IL-6/JAK/STAT3",
    }
    texts = []
    seen_labels = set()
    for _, row in comp_df.iterrows():
        t_raw = str(row["Term"])
        lbl = highlight_terms.get(t_raw)
        if lbl and lbl not in seen_labels:
            seen_labels.add(lbl)
            texts.append(
                ax2.text(
                    row["NES_B"],
                    row["NES_C"],
                    lbl,
                    fontsize=7.8,
                    fontweight="bold",
                    color="#1A1A1A",
                )
            )
    if texts:
        adjust_text(
            texts,
            ax=ax2,
            arrowprops=dict(arrowstyle="-", color="#555555", lw=0.6),
            force_text=(0.45, 0.55),
        )

    ax2.text(
        0.03,
        0.95,
        f"Pearson r = {comp_stats['nes_pearson_r']:.3f}\n"
        f"Spearman ρ = {comp_stats['nes_spearman_rho']:.3f}\n"
        f"Direction match: {comp_stats['direction_concordant_terms']}/{comp_stats['n_terms_matched']} ({comp_stats['direction_concordance_pct']:.1f}%)",
        transform=ax2.transAxes,
        va="top",
        ha="left",
        fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.8),
    )
    ax2.grid(color="#EEEEEE", lw=0.7, zorder=0)
    ax2.set_xlabel("Model B NES (~ batch + condition, n=95)", fontsize=9.6)
    ax2.set_ylabel(f"Clean Model C NES (~ batch + sex + age + condition, n={model_c_n})", fontsize=9.6)
    ax2.set_title(
        "B. Pathway Concordance: Model B vs. Clean Model C",
        loc="left",
        fontweight="bold",
        fontsize=11.0,
        pad=12,
    )
    ax2.legend(frameon=True, facecolor="#FAFAFA", edgecolor="#E0E0E0", fontsize=7.8, loc="lower right")

    fig.suptitle(
        f"MSigDB Hallmark GSEA (Signed Wald Stat, {N_PERM:,} Permutations) — GSE161731 Model B vs. Clean Model C",
        fontsize=12.4,
        fontweight="bold",
        y=0.985,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(FIGS_DIR / "fig4_pathway_enrichment_dotplot.png", dpi=300)
    fig.savefig(FIGS_DIR / "fig4_pathway_enrichment_dotplot.svg")
    plt.close(fig)
    print("[DONE] Saved 2-panel fig4_pathway_enrichment_dotplot.png/.svg")


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGS_DIR.mkdir(parents=True, exist_ok=True)

    rescued = pd.read_csv(TABLES_DIR / "deseq2_rescued_results.csv")
    model_c = pd.read_csv(TABLES_DIR / "deseq2_clinical_modelC_results.csv")

    clin_json_path = TABLES_DIR / "clinical_hypothesis_summary.json"
    model_c_n = 91
    if clin_json_path.exists():
        clin = json.loads(clin_json_path.read_text(encoding="utf-8"))
        model_c_n = int(clin.get("model_b_vs_c", {}).get("model_c_n_samples", 91))

    # 1. Pre-ranked GSEA on Model B (n=95) and Clean Model C (n=91) with 10,000 permutations
    gsea_b, n_ranked_b = run_prerank_gsea(rescued, n_perm=N_PERM, label="ModelB_n95")
    gsea_b.to_csv(TABLES_DIR / "gsea_rescued_results.csv", index=False)

    gsea_c, n_ranked_c = run_prerank_gsea(model_c, n_perm=N_PERM, label=f"ModelC_n{model_c_n}")
    gsea_c.to_csv(TABLES_DIR / "gsea_modelC_results.csv", index=False)

    # 2. Direct Model B vs. Clean Model C pathway comparison
    comp_df, comp_stats = build_model_comparison(gsea_b, gsea_c)
    comp_df.to_csv(TABLES_DIR / "gsea_modelB_vs_modelC_comparison.csv", index=False)
    print(
        f"[GSEA COMPARE] Matched={comp_stats['n_terms_matched']} | "
        f"Sig B={comp_stats['sig_pathways_B']} | Sig C={comp_stats['sig_pathways_C']} | "
        f"Conserved={comp_stats['conserved_sig_pathways']} | "
        f"Pearson r={comp_stats['nes_pearson_r']:.4f} | Spearman rho={comp_stats['nes_spearman_rho']:.4f}"
    )

    top_pos_c = [
        {"Term": str(r["Term"]), "NES": round(float(r["NES"]), 3), "FDR": float(r["FDR q-val"])}
        for _, r in gsea_c[gsea_c["NES"] > 0].head(5).iterrows()
    ]
    top_neg_c = [
        {"Term": str(r["Term"]), "NES": round(float(r["NES"]), 3), "FDR": float(r["FDR q-val"])}
        for _, r in gsea_c[gsea_c["NES"] < 0].head(5).iterrows()
    ]

    summary = {
        "n_perm": N_PERM,
        "perm_p_floor": 1.0 / N_PERM,
        "ranking_metric": "signed Wald stat",
        "gene_set_library": GENE_SET_LIB,
        "seed": SEED,
        "model_c_n_samples": model_c_n,
        "n_genes_ranked_B": n_ranked_b,
        "n_genes_ranked_C": n_ranked_c,
        "n_terms_tested": comp_stats["n_terms_matched"],
        "sig_pathways_B": comp_stats["sig_pathways_B"],
        "sig_pathways_C": comp_stats["sig_pathways_C"],
        "conserved_sig_pathways": comp_stats["conserved_sig_pathways"],
        "modelB_only_sig": comp_stats["modelB_only_sig"],
        "modelC_only_sig": comp_stats["modelC_only_sig"],
        "direction_concordant_terms": comp_stats["direction_concordant_terms"],
        "direction_concordance_pct": comp_stats["direction_concordance_pct"],
        "nes_pearson_r": comp_stats["nes_pearson_r"],
        "nes_spearman_rho": comp_stats["nes_spearman_rho"],
        "top_positive_modelC": top_pos_c,
        "top_negative_modelC": top_neg_c,
    }
    with open(TABLES_DIR / "gsea_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print("[GSEA] Saved gsea_summary.json and gsea_modelB_vs_modelC_comparison.csv")

    # 3. Expressed-background ORA on significant rescued Up/Down DEGs
    df_valid_b = prepare_unique_symbols(rescued)
    up_genes = df_valid_b.loc[
        (df_valid_b["padj"] < PADJ_CUTOFF) & (df_valid_b["log2FoldChange"] >= LFC_CUTOFF), "symbol"
    ].tolist()
    dn_genes = df_valid_b.loc[
        (df_valid_b["padj"] < PADJ_CUTOFF) & (df_valid_b["log2FoldChange"] <= -LFC_CUTOFF), "symbol"
    ].tolist()
    bg_genes = df_valid_b["symbol"].tolist()
    ora_frames = []
    for direction, glist in [("Upregulated", up_genes), ("Downregulated", dn_genes)]:
        if len(glist) >= 5:
            print(
                f"[ORA] Running Enrichr ({GENE_SET_LIB}, expressed background={len(bg_genes):,}) "
                f"on {len(glist)} {direction} DEGs ..."
            )
            try:
                enr = gp.enrichr(
                    gene_list=glist,
                    gene_sets=GENE_SET_LIB,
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

    # 4. Build upgraded 2-panel Figure 4
    build_figure4(gsea_c, comp_df, comp_stats, model_c_n=model_c_n)


if __name__ == "__main__":
    main()
