"""
04b_clinical_hypothesis_and_sexcheck.py
Clinical metadata audit, genetic sex-check (sample-swap audit + missing sex
imputation via XIST vs. Y-chr markers), age confounder testing, Model C
PyDESeq2 (~ batch + sex_inferred + age_z + condition), and immune cell-type
marker signature scoring on GSE161731.

Outputs:
  - results/tables/sex_audit_results.csv
  - results/tables/deseq2_clinical_modelC_results.csv
  - results/tables/immune_signatures.csv
  - results/tables/clinical_hypothesis_summary.json
  - results/figures/fig5_sexcheck_and_clinical_hypothesis.png (+ .svg)
"""

import argparse
import inspect
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from adjustText import adjust_text
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import fisher_exact, mannwhitneyu, pearsonr, spearmanr

ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = ROOT / "data" / "processed"
TABLES_DIR = ROOT / "results" / "tables"
FIGS_DIR = ROOT / "results" / "figures"

PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0

OKABE_COND = {"COVID19": "#D55E00", "CoV_other": "#0072B2"}
SIGNATURES = {
    "Plasmablasts": ["MZB1", "JCHAIN", "IGHG1", "SEC11C"],
    "Antiviral / ISG": ["IFIT1", "GBP5", "GBP4", "RSAD2"],
    "T-Cells": ["CD3D", "CD3E", "CD247", "TRAC"],
    "Monocytes": ["CD14", "LYZ", "S100A9", "CSF1R"],
    "Neutrophils": ["FCGR3B", "CXCR2", "CSF3R", "NAMPT"],
}


def run_deseq2_model_c(counts_df: pd.DataFrame, meta_df: pd.DataFrame) -> pd.DataFrame:
    sig = inspect.signature(DeseqDataSet.__init__)
    counts_t = counts_df.T.copy()
    m = meta_df[["batch", "sex_inferred", "age_z", "condition"]].copy()
    m["condition"] = pd.Categorical(m["condition"], categories=["CoV_other", "COVID19"])
    m["batch"] = pd.Categorical(m["batch"], categories=["Batch_1", "Batch_2"])
    m["sex_inferred"] = pd.Categorical(m["sex_inferred"], categories=["Female", "Male"])

    if "design" in sig.parameters:
        dds = DeseqDataSet(
            counts=counts_t,
            metadata=m,
            design="~ batch + sex_inferred + age_z + condition",
            refit_cooks=True,
            n_cpus=1,
        )
    else:
        dds = DeseqDataSet(
            counts=counts_t,
            metadata=m,
            design_factors=["batch", "sex_inferred", "age_z", "condition"],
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


def p_to_stars(p: float) -> str:
    if p < 1e-4:
        return "****"
    if p < 1e-3:
        return "***"
    if p < 1e-2:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--replot", action="store_true", help="Load saved Model C CSV and regenerate Figure 5 only.")
    args = parser.parse_args()

    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGS_DIR.mkdir(parents=True, exist_ok=True)

    counts = pd.read_csv(PROC_DIR / "counts_filtered.csv", index_col=0)
    meta = pd.read_csv(PROC_DIR / "metadata_clean.csv", index_col=0)
    sym_df = pd.read_csv(PROC_DIR / "ensembl_to_symbol.csv")
    model_b = pd.read_csv(TABLES_DIR / "deseq2_rescued_results.csv")
    counts = counts.loc[:, meta.index]

    # log2(CPM + 1) mapped to unique HGNC symbols
    lib_sizes = counts.sum(axis=0)
    log_cpm = np.log2(counts.div(lib_sizes, axis=1) * 1e6 + 1.0)
    sym_map = dict(zip(sym_df["ensembl_id"], sym_df["symbol"]))
    expr_sym = log_cpm.copy()
    expr_sym.index = [sym_map.get(g, g) for g in expr_sym.index]
    expr_sym = expr_sym.groupby(level=0).mean()

    # ------------------------------------------------------------------
    # Part A: Genetic Sex-Check (Sample-Swap Audit) & Missing Imputation
    # ------------------------------------------------------------------
    xist = expr_sym.loc["XIST"]
    y_genes = [g for g in ["RPS4Y1", "KDM5D", "DDX3Y"] if g in expr_sym.index]
    y_score = expr_sym.loc[y_genes].mean(axis=0)

    def call_sex(x_val: float, y_val: float) -> str:
        if x_val > 3.0 and y_val < 2.0:
            return "Female"
        if y_val >= 2.0 and x_val <= 3.0:
            return "Male"
        if x_val > 3.0 and y_val >= 2.0:
            return "Dual_Positive_Suspected_Contamination"
        return "Dual_Negative_Ambiguous"

    sex_audit = pd.DataFrame(
        {
            "subject_id": meta["subject_id"],
            "condition": meta["condition"],
            "batch": meta["batch"],
            "reported_gender": meta["gender"].where(meta["gender"].notna(), "Missing"),
            "XIST_log2CPM": xist.values,
            "Y_score_log2CPM": y_score.values,
        },
        index=meta.index,
    )
    sex_audit["genetic_sex"] = [
        call_sex(x, y) for x, y in zip(sex_audit["XIST_log2CPM"], sex_audit["Y_score_log2CPM"])
    ]
    sex_audit["status"] = "OK"
    sex_audit.loc[sex_audit["reported_gender"] == "Missing", "status"] = "Imputed_Missing"
    contam_mask = sex_audit["genetic_sex"] == "Dual_Positive_Suspected_Contamination"
    swap_mask = (
        sex_audit["reported_gender"].isin(["Female", "Male"])
        & sex_audit["genetic_sex"].isin(["Female", "Male"])
        & (sex_audit["genetic_sex"] != sex_audit["reported_gender"])
    )
    sex_audit.loc[swap_mask, "status"] = "MISMATCH_LABEL_SWAP"
    sex_audit.loc[contam_mask, "status"] = "EXCLUDED_SUSPECTED_CONTAMINATION"
    mismatch_mask = swap_mask | contam_mask
    sex_audit.to_csv(TABLES_DIR / "sex_audit_results.csv")

    excluded_ids = list(sex_audit.index[contam_mask])
    swap_ids = list(sex_audit.index[swap_mask])
    n_reported = int(sex_audit["reported_gender"].isin(["Female", "Male"]).sum())
    n_missing = int((sex_audit["reported_gender"] == "Missing").sum())
    n_contam = int(contam_mask.sum())
    n_swap = int(swap_mask.sum())
    n_mismatch = int(mismatch_mask.sum())
    print(
        f"[SEX AUDIT] Reported: {n_reported} | Missing imputed: {n_missing} | "
        f"Excluded suspected contaminations: {n_contam} ({excluded_ids}) | "
        f"Single-direction label swaps corrected: {n_swap} ({swap_ids})"
    )

    # Exclude the 4 dual-positive suspected cross-contamination samples before Model C
    meta["sex_inferred"] = np.where(
        sex_audit["genetic_sex"].isin(["Female", "Male"]),
        sex_audit["genetic_sex"],
        meta["gender"].fillna("Female"),
    )
    meta_c = meta.loc[~contam_mask].copy()
    counts_c = counts.loc[:, meta_c.index].copy()
    print(f"[MODEL C COHORT] Retained n={len(meta_c)} clean samples after excluding {n_contam} suspected cross-contaminations.")

    # ------------------------------------------------------------------
    # Part B: Clinical Confounder Audit (Age & Sex on Clean Model C Cohort)
    # ------------------------------------------------------------------
    meta["age_clean"] = pd.to_numeric(
        meta["age"].astype(str).str.strip().str.replace(">89", "90", regex=False),
        errors="coerce",
    )
    meta_c["age_clean"] = meta.loc[meta_c.index, "age_clean"]
    age_covid = meta_c.loc[meta_c["condition"] == "COVID19", "age_clean"].dropna()
    age_cov = meta_c.loc[meta_c["condition"] == "CoV_other", "age_clean"].dropna()
    age_stat, age_p = mannwhitneyu(age_covid, age_cov, alternative="two-sided")
    print(
        f"[AGE AUDIT (Clean n={len(meta_c)})] COVID19 median={age_covid.median():.1f}y (mean={age_covid.mean():.1f}y) vs. "
        f"CoV_other median={age_cov.median():.1f}y (mean={age_cov.mean():.1f}y) | Mann-Whitney p={age_p:.2e}"
    )

    # Standardize age for GLM numerical stability (on clean cohort)
    meta_c["age_z"] = (meta_c["age_clean"] - meta_c["age_clean"].mean()) / meta_c["age_clean"].std()
    sex_ct_c = pd.crosstab(meta_c["sex_inferred"], meta_c["condition"])
    _, sex_p_c = fisher_exact(sex_ct_c.to_numpy())
    print(f"[SEX x COND (Clean n={len(meta_c)})] Fisher exact p={sex_p_c:.4f}")
    print(sex_ct_c)

    # ------------------------------------------------------------------
    # Part C: Model C (Full Clinical Hypothesis Model, n=93 Clean Cohort)
    # ------------------------------------------------------------------
    model_c_csv = TABLES_DIR / "deseq2_clinical_modelC_results.csv"
    if args.replot and model_c_csv.exists():
        print("[REPLOT] Loading saved Model C table...")
        model_c = pd.read_csv(model_c_csv)
    else:
        print(f"\n[DESEQ2] Running Model C (n={len(meta_c)}): ~ batch + sex_inferred + age_z + condition ...")
        model_c = run_deseq2_model_c(counts_c, meta_c).merge(sym_df, on="ensembl_id", how="left")
        model_c["symbol"] = model_c["symbol"].fillna(model_c["ensembl_id"])
        model_c.sort_values("padj").to_csv(model_c_csv, index=False)

    # Compare Model B vs Model C
    merged = model_b[["ensembl_id", "symbol", "log2FoldChange", "padj"]].merge(
        model_c[["ensembl_id", "log2FoldChange", "padj"]],
        on="ensembl_id",
        suffixes=("_B", "_C"),
    )
    valid = merged.dropna(subset=["log2FoldChange_B", "log2FoldChange_C"])
    r_pearson, _ = pearsonr(valid["log2FoldChange_B"], valid["log2FoldChange_C"])
    r_spearman, _ = spearmanr(valid["log2FoldChange_B"], valid["log2FoldChange_C"])

    sig_b = (merged["padj_B"].fillna(1) < PADJ_CUTOFF) & (merged["log2FoldChange_B"].abs().fillna(0) >= LFC_CUTOFF)
    sig_c = (merged["padj_C"].fillna(1) < PADJ_CUTOFF) & (merged["log2FoldChange_C"].abs().fillna(0) >= LFC_CUTOFF)
    n_b, n_c = int(sig_b.sum()), int(sig_c.sum())
    n_shared_bc = int((sig_b & sig_c).sum())
    print(f"[MODEL B vs C] DEGs B={n_b} | C={n_c} | Shared={n_shared_bc} | Pearson r={r_pearson:.4f} | Spearman rho={r_spearman:.4f}")

    # Key hypothesis marker checks (including RNASE1 age-confounded artifact)
    hyp_genes = {}
    for g in ["MZB1", "IGHG1", "JCHAIN", "GBP5", "GBP4", "IGHV1-24", "RNASE1"]:
        row = merged[merged["symbol"] == g].sort_values("padj_B").head(1)
        if len(row) == 1:
            rr = row.iloc[0]
            hyp_genes[g] = {
                "lfc_modelB": round(float(rr["log2FoldChange_B"]), 3),
                "padj_modelB": float(rr["padj_B"]) if pd.notna(rr["padj_B"]) else None,
                "lfc_modelC": round(float(rr["log2FoldChange_C"]), 3),
                "padj_modelC": float(rr["padj_C"]) if pd.notna(rr["padj_C"]) else None,
            }

    # ------------------------------------------------------------------
    # Part D: Whole-Blood Immune Compartment Signatures (Clean Cohort + Early/MidLate Kinetics)
    # ------------------------------------------------------------------
    expr_sym_c = expr_sym.loc[:, meta_c.index]
    sig_rows = []
    sig_stats = {}
    early_mask = meta_c["time_since_onset"].astype(str).str.strip() == "early"
    midlate_mask = meta_c["time_since_onset"].astype(str).str.strip().isin(["middle", "late"])

    for sig_name, genes in SIGNATURES.items():
        present = [g for g in genes if g in expr_sym_c.index]
        sub = expr_sym_c.loc[present]
        z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
        score = z.mean(axis=0)
        s_covid = score.loc[meta_c["condition"] == "COVID19"]
        s_cov = score.loc[meta_c["condition"] == "CoV_other"]
        s_early = score.loc[early_mask]
        s_midlate = score.loc[midlate_mask]
        _, pval = mannwhitneyu(s_covid, s_cov, alternative="two-sided")
        _, p_early_cov = mannwhitneyu(s_early, s_cov, alternative="two-sided")
        _, p_midlate_cov = mannwhitneyu(s_midlate, s_cov, alternative="two-sided")
        sig_stats[sig_name] = {
            "genes": present,
            "mean_covid19": round(float(s_covid.mean()), 3),
            "mean_cov_other": round(float(s_cov.mean()), 3),
            "p_value": float(pval),
            "mean_early_covid19": round(float(s_early.mean()), 3),
            "p_early_vs_cov_other": float(p_early_cov),
            "mean_midlate_covid19": round(float(s_midlate.mean()), 3),
            "p_midlate_vs_cov_other": float(p_midlate_cov),
        }
        # Export scores across all pre-Model-C QC-passed samples too so perturbation_audit can join on counts_filtered
        sub_all = expr_sym.loc[present]
        z_all = sub_all.sub(sub_all.mean(axis=1), axis=0).div(sub_all.std(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
        score_all = z_all.mean(axis=0)
        for sid, val in score_all.items():
            sig_rows.append(
                {
                    "rna_id": sid,
                    "condition": meta.loc[sid, "condition"],
                    "clean_cohort": bool(sid in meta_c.index),
                    "signature": sig_name,
                    "score": float(val),
                }
            )
    sig_df = pd.DataFrame(sig_rows)
    sig_df.to_csv(TABLES_DIR / "immune_signatures.csv", index=False)
    sig_df_clean = sig_df[sig_df["clean_cohort"]].copy()

    # Save JSON summary
    summary = {
        "sex_audit": {
            "reported_checked": n_reported,
            "missing_imputed": n_missing,
            "mismatches_found": n_mismatch,
            "excluded_suspected_contaminations": n_contam,
            "excluded_sample_ids": excluded_ids,
            "label_swaps_corrected": n_swap,
            "label_swap_sample_ids": swap_ids,
            "y_genes_used": y_genes,
            "sex_by_condition_fisher_p": round(float(sex_p_c), 4),
        },
        "age_confounder": {
            "covid19_median": round(float(age_covid.median()), 1),
            "covid19_mean": round(float(age_covid.mean()), 1),
            "cov_other_median": round(float(age_cov.median()), 1),
            "cov_other_mean": round(float(age_cov.mean()), 1),
            "mann_whitney_p": float(age_p),
        },
        "model_b_vs_c": {
            "model_b_formula": "~ batch + condition",
            "model_c_formula": "~ batch + sex_inferred + age_z + condition",
            "model_c_n_samples": int(len(meta_c)),
            "model_b_degs": n_b,
            "model_c_degs": n_c,
            "shared_bc_degs": n_shared_bc,
            "lfc_pearson_r": round(float(r_pearson), 4),
            "lfc_spearman_rho": round(float(r_spearman), 4),
            "key_genes": hyp_genes,
        },
        "immune_signatures": sig_stats,
    }
    if not args.replot:
        with open(TABLES_DIR / "clinical_hypothesis_summary.json", "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2)

    # ------------------------------------------------------------------
    # Part E: Build Q1 Figure 5 (2x2 Multi-Panel)
    # ------------------------------------------------------------------
    sns.set_theme(style="ticks", font_scale=0.92)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial"],
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#444444",
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.8), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel A: Sex-Check & Sample-Swap Audit
    ax = axes[0, 0]
    pal_sex = {"Female": "#CC79A7", "Male": "#0072B2", "Missing": "#E69F00"}
    for grp, col in pal_sex.items():
        sub = sex_audit[sex_audit["reported_gender"] == grp]
        ax.scatter(
            sub["XIST_log2CPM"],
            sub["Y_score_log2CPM"],
            c=col,
            s=52,
            alpha=0.86,
            edgecolor="white",
            lw=0.5,
            label=f"Reported: {grp} (n={len(sub)})",
        )
    if n_contam > 0:
        cc = sex_audit[contam_mask]
        ax.scatter(
            cc["XIST_log2CPM"],
            cc["Y_score_log2CPM"],
            facecolors="none",
            edgecolors="#D55E00",
            s=165,
            lw=2.1,
            label=f"Excluded Contamination (n={n_contam})",
        )
    if n_swap > 0:
        sw = sex_audit[swap_mask]
        ax.scatter(
            sw["XIST_log2CPM"],
            sw["Y_score_log2CPM"],
            facecolors="none",
            edgecolors="#000000",
            s=165,
            lw=1.8,
            ls="--",
            label=f"Label Swap Fixed (n={n_swap})",
        )
    ax.axvline(3.0, color="#777777", ls="--", lw=0.8)
    ax.axhline(2.0, color="#777777", ls="--", lw=0.8)
    ax.set_title("A. Genetic Sex-Check & Sample-Swap Audit", loc="left", fontweight="bold", pad=10)
    ax.set_xlabel("XIST Expression — log₂(CPM+1)")
    ax.set_ylabel("Mean Y-Chr Score (RPS4Y1/KDM5D/DDX3Y)")
    ax.set_ylim(-0.4, 6.9)
    ax.legend(frameon=True, facecolor="#FAFAFA", edgecolor="#E0E0E0", fontsize=7.6, loc="center left", bbox_to_anchor=(0.01, 0.33))

    # Panel B: Age Confounder (Clean Cohort)
    ax = axes[0, 1]
    sns.boxplot(
        data=meta_c,
        x="condition",
        y="age_clean",
        hue="condition",
        palette=OKABE_COND,
        showfliers=False,
        width=0.5,
        legend=False,
        ax=ax,
    )
    sns.stripplot(
        data=meta_c,
        x="condition",
        y="age_clean",
        color="#222222",
        alpha=0.45,
        size=4.5,
        jitter=0.18,
        ax=ax,
    )
    ax.set_title(
        f"B. Clinical Age Confounder (Clean n={len(meta_c)}, p = {age_p:.2e})",
        loc="left",
        fontweight="bold",
        pad=10,
    )
    ax.set_xlabel("Condition")
    ax.set_ylabel("Patient Age (years; '>89' → 90)")
    ax.text(
        0.5,
        0.93,
        f"Median: COVID19 = {age_covid.median():.0f}y | CoV_other = {age_cov.median():.0f}y",
        transform=ax.transAxes,
        ha="center",
        fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF7ED", edgecolor="#D55E00", lw=0.7),
    )

    # Panel C: log2FC Concordance (Model B vs Model C)
    ax = axes[1, 0]
    ax.scatter(valid["log2FoldChange_B"], valid["log2FoldChange_C"], s=8, c="#94A3B8", alpha=0.35, lw=0)
    sig_both = valid[
        (valid["padj_B"].fillna(1) < PADJ_CUTOFF) & (valid["padj_C"].fillna(1) < PADJ_CUTOFF)
        & (valid["log2FoldChange_B"].abs() >= LFC_CUTOFF) & (valid["log2FoldChange_C"].abs() >= LFC_CUTOFF)
    ]
    ax.scatter(sig_both["log2FoldChange_B"], sig_both["log2FoldChange_C"], s=14, c="#009E73", alpha=0.75, lw=0, label=f"Surviving DEGs (n={n_shared_bc})")
    lims = [
        min(valid["log2FoldChange_B"].min(), valid["log2FoldChange_C"].min()) - 0.5,
        max(valid["log2FoldChange_B"].max(), valid["log2FoldChange_C"].max()) + 0.5,
    ]
    ax.plot(lims, lims, color="#D55E00", ls="--", lw=1.0, label="y = x (identical effect)")
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    texts = []
    for g in ["MZB1", "IGHG1", "JCHAIN", "GBP5", "GBP4", "RNASE1"]:
        row = valid[valid["symbol"] == g].sort_values("padj_B").head(1)
        if len(row) == 1:
            rr = row.iloc[0]
            if g == "RNASE1":
                ax.scatter([rr["log2FoldChange_B"]], [rr["log2FoldChange_C"]], s=48, c="#D55E00", edgecolor="white", lw=0.7, zorder=5, label="Age Artifact (RNASE1)")
                texts.append(ax.text(rr["log2FoldChange_B"], rr["log2FoldChange_C"], "RNASE1 (Artifact)", fontsize=8, fontweight="bold", color="#D55E00"))
            else:
                texts.append(ax.text(rr["log2FoldChange_B"], rr["log2FoldChange_C"], g, fontsize=8, fontweight="bold", color="#1A1A1A"))
    if texts:
        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color="#555555", lw=0.6))
    ax.set_title(f"C. Model B vs. Model C (n={len(meta_c)}, Pearson r = {r_pearson:.3f})", loc="left", fontweight="bold", pad=10)
    ax.set_xlabel("Model B log₂FC (~ batch + condition)")
    ax.set_ylabel("Model C log₂FC (~ batch + sex + age + condition)")
    ax.legend(frameon=True, facecolor="#FAFAFA", edgecolor="#E0E0E0", fontsize=8, loc="upper left")

    # Panel D: Immune Compartment Signature Scores (Clean Cohort)
    ax = axes[1, 1]
    order = list(SIGNATURES.keys())
    sns.boxplot(
        data=sig_df_clean,
        x="signature",
        y="score",
        hue="condition",
        order=order,
        palette=OKABE_COND,
        showfliers=False,
        width=0.62,
        ax=ax,
    )
    ax.axhline(0, color="#CCCCCC", ls="--", lw=0.8)
    ymax = sig_df_clean["score"].quantile(0.98) + 0.6
    for i, sname in enumerate(order):
        stars = p_to_stars(sig_stats[sname]["p_value"])
        ax.text(i, ymax, stars, ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#222222")
    ax.set_ylim(sig_df_clean["score"].quantile(0.02) - 0.95, ymax + 0.55)
    ax.set_title(f"D. Whole-Blood Immune Signatures (Clean n={len(meta_c)})", loc="left", fontweight="bold", pad=10)
    ax.set_xlabel("")
    ax.set_ylabel("Mean Z-scored Expression")
    ax.tick_params(axis="x", rotation=18)
    ax.legend(title=None, frameon=True, facecolor="#FAFAFA", edgecolor="#E0E0E0", loc="lower center", ncol=2, fontsize=8.2)

    fig.suptitle(
        f"GSE161731 Sample-Swap Audit (n={len(meta)}) & Clean Clinical Model C Validation (n={len(meta_c)})",
        fontsize=12.5,
        fontweight="bold",
        y=0.985,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(FIGS_DIR / "fig5_sexcheck_and_clinical_hypothesis.png", dpi=300)
    fig.savefig(FIGS_DIR / "fig5_sexcheck_and_clinical_hypothesis.svg")
    plt.close(fig)
    print("[DONE] Saved fig5_sexcheck_and_clinical_hypothesis.png/.svg and clinical_hypothesis_summary.json")


if __name__ == "__main__":
    main()
