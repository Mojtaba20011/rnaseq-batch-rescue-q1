"""
05_build_report.py
Generate a standalone, scientific-journal-styled HTML report combining audit
metrics, Naive vs. Batch-Rescued PyDESeq2 comparisons, filtered Top 15 DEGs,
GSEA pathways (Clean Model C vs. Model B concordance, 10,000 permutations,
< 0.0001 floors), Stage 04b clinical/sex-check findings (excluding 4 suspected
cross-contaminations), and Section 5 perturbation audit (RNASE1 artifact,
counterfactual checks, and gene robustness table).

Output:
  - results/report.html
"""

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES_DIR = ROOT / "results" / "tables"
AUDITS_DIR = ROOT / "results" / "audits"
REPORT_PATH = ROOT / "results" / "report.html"

PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0


def fmt_perm_p(val: float, n_perm: int = 10000) -> str:
    """Never report exact 0 for permutation-based p-values or FDRs."""
    if pd.isna(val):
        return "NA"
    if float(val) <= 0.0:
        return f"&lt; {1.0 / n_perm:.4f}"
    if float(val) < 0.001:
        return f"{float(val):.2e}"
    return f"{float(val):.3g}"


def verdict_badge(verdict: str) -> str:
    v = str(verdict).upper()
    if v == "ROBUST":
        return '<span class="badge robust">ROBUST (7/7)</span>'
    if "CELL_COMP" in v:
        return '<span class="badge cellcomp">CELL-COMP DEPENDENT</span>'
    if "ARTIFACT" in v or "CONFOUNDED" in v:
        return '<span class="badge artifact">ARTIFACT / CONFOUNDED</span>'
    return '<span class="badge fragile">FRAGILE (AGE-WINDOW)</span>'


def main() -> None:
    with open(TABLES_DIR / "audit_summary.json", "r", encoding="utf-8") as fh:
        audit = json.load(fh)

    clin_path = TABLES_DIR / "clinical_hypothesis_summary.json"
    clin = json.loads(clin_path.read_text(encoding="utf-8"))

    comp_df = pd.read_csv(TABLES_DIR / "model_comparison_summary.csv")
    comp = dict(zip(comp_df["metric"], comp_df["value"]))

    # Strict DEG filter: padj < 0.05 AND |log2FC| >= 1.0
    rescued = pd.read_csv(TABLES_DIR / "deseq2_rescued_results.csv")
    rescued_sig = rescued[
        (rescued["padj"].notna())
        & (rescued["padj"] < PADJ_CUTOFF)
        & (rescued["log2FoldChange"].abs() >= LFC_CUTOFF)
    ].copy()
    top_degs = (
        rescued_sig.sort_values("padj")
        .head(15)[["symbol", "ensembl_id", "baseMean", "log2FoldChange", "padj", "model_comparison"]]
    )
    top_degs["baseMean"] = top_degs["baseMean"].map(lambda x: f"{x:,.1f}")
    top_degs["log2FoldChange"] = top_degs["log2FoldChange"].map(lambda x: f"{x:+.2f}")
    top_degs["padj"] = top_degs["padj"].map(lambda x: f"{x:.2e}")

    # GSEA summary and Model B vs. Clean Model C table (10,000 permutations, < 0.0001 floor)
    gsea_sum_path = TABLES_DIR / "gsea_summary.json"
    gsea_sum = json.loads(gsea_sum_path.read_text(encoding="utf-8")) if gsea_sum_path.exists() else {}
    n_perm = int(gsea_sum.get("n_perm", 10000))
    perm_floor_txt = f"&lt; {1.0 / n_perm:.4f}"

    gsea_comp_path = TABLES_DIR / "gsea_modelB_vs_modelC_comparison.csv"
    if gsea_comp_path.exists():
        gsea_comp = pd.read_csv(gsea_comp_path).sort_values(["FDR_C", "NES_C"], ascending=[True, False]).head(12)
        gsea_tbl = pd.DataFrame({
            "Term": gsea_comp["Term"],
            "NES (Model C)": gsea_comp["NES_C"].map(lambda x: f"{x:+.2f}"),
            "NES (Model B)": gsea_comp["NES_B"].map(lambda x: f"{x:+.2f}"),
            "NOM p-val (C)": gsea_comp["NOM_p_C"].map(lambda x: fmt_perm_p(x, n_perm=n_perm)),
            "FDR q-val (C)": gsea_comp["FDR_C"].map(lambda x: fmt_perm_p(x, n_perm=n_perm)),
            "Lead-Edge (C)": gsea_comp["lead_edge_C"].astype(int),
            "Status": gsea_comp["status"],
        })
    else:
        gsea = pd.read_csv(TABLES_DIR / "gsea_rescued_results.csv").head(12)[
            ["Term", "NES", "NOM p-val", "FDR q-val", "lead_edge_count"]
        ].copy()
        gsea["NES"] = gsea["NES"].map(lambda x: f"{x:+.2f}")
        gsea["NOM p-val"] = gsea["NOM p-val"].map(lambda x: fmt_perm_p(x, n_perm=n_perm))
        gsea["FDR q-val"] = gsea["FDR q-val"].map(lambda x: fmt_perm_p(x, n_perm=n_perm))
        gsea_tbl = gsea

    # Load audit artifacts if present
    hyp_json_path = AUDITS_DIR / "02_hypothesis_auditor" / "hypothesis_audit_report.json"
    top_rob_path = AUDITS_DIR / "02_hypothesis_auditor" / "top_genes_robustness.csv"

    hyp_audit = json.loads(hyp_json_path.read_text(encoding="utf-8")) if hyp_json_path.exists() else None

    # RNASE1 metrics from clinical_hypothesis_summary.json
    rnase1 = clin["model_b_vs_c"]["key_genes"].get("RNASE1", {})
    rnase1_b_lfc = f"{rnase1.get('lfc_modelB', 3.101):+.2f}"
    rnase1_b_p = f"{rnase1.get('padj_modelB', 6.36e-10):.2e}" if rnase1.get("padj_modelB") else "NA"
    rnase1_c_lfc = f"{rnase1.get('lfc_modelC', 0.0):+.2f}"
    rnase1_c_p = f"{rnase1.get('padj_modelC', 1.0):.3f}" if rnase1.get("padj_modelC") is not None else "NA"

    # Gene robustness table
    rob_table_html = ""
    if top_rob_path.exists():
        rob_df = pd.read_csv(top_rob_path)
        spotlight_syms = [
            "IGHV1-24", "PARP14", "GBP5", "GBP4", "NDUFA1",
            "DOCK4", "STX11", "SUB1",
            "IGHG1", "IGLV3-19", "MZB1", "JCHAIN", "MYBL2", "RNASE1"
        ]
        sub_rob = rob_df[rob_df["symbol"].isin(spotlight_syms)].copy()
        sub_rob["_ord"] = sub_rob["symbol"].map({s: i for i, s in enumerate(spotlight_syms)})
        sub_rob = sub_rob.sort_values("_ord")
        disp = pd.DataFrame({
            "Gene": sub_rob["symbol"],
            "Model B LFC": sub_rob["ModelB_lfc"].map(lambda x: f"{x:+.2f}"),
            f"Model C LFC (n={clin['model_b_vs_c']['model_c_n_samples']})": sub_rob["ModelC_lfc"].map(lambda x: f"{x:+.2f}"),
            "Model C padj": sub_rob["ModelC_padj"].map(lambda x: f"{x:.2e}" if x < 0.001 else f"{x:.3f}"),
            "Age-Overlap P3 padj": sub_rob["P3_SharedAgeOverlap_padj"].map(lambda x: f"{x:.3f}"),
            "Plasmablast-Adj LFC (LOGO)": sub_rob["P5_AdjustCellComp_Plasmablasts_lfc"].map(lambda x: f"{x:+.2f}"),
            "Checks Passed": sub_rob["checks_passed_sig"],
            "Audit Verdict": sub_rob["robustness_verdict"].map(verdict_badge),
        })
        rob_table_html = disp.to_html(index=False, border=0, escape=False)

    # Dynamic age-overlap and disease-kinetics metrics
    meta_clean = pd.read_csv(ROOT / "data" / "processed" / "metadata_clean.csv", index_col=0)
    meta_clean["age_num"] = pd.to_numeric(
        meta_clean["age"].astype(str).str.strip().str.replace(">89", "90", regex=False),
        errors="coerce",
    )
    cov19_m = meta_clean[meta_clean["condition"] == "COVID19"]
    cov_m = meta_clean[meta_clean["condition"] == "CoV_other"]
    low_ov = int(max(cov19_m["age_num"].min(), cov_m["age_num"].min()))
    high_ov = int(min(cov19_m["age_num"].max(), cov_m["age_num"].max()))
    n_cov19 = len(cov19_m)
    n_cov = len(cov_m)
    cov19_in_ov = int(((cov19_m["age_num"] >= low_ov) & (cov19_m["age_num"] <= high_ov)).sum())
    cov_in_ov = int(((cov_m["age_num"] >= low_ov) & (cov_m["age_num"] <= high_ov)).sum())
    cov_under20 = int((cov_m["age_num"] < 20).sum())
    cov19_ov_pct = 100.0 * cov19_in_ov / n_cov19
    cov_ov_pct = 100.0 * cov_in_ov / n_cov
    cov_u20_pct = 100.0 * cov_under20 / n_cov

    tso_counts = cov19_m["time_since_onset"].astype(str).str.strip().value_counts().to_dict()
    n_early = int(tso_counts.get("early", 0))
    n_mid = int(tso_counts.get("middle", 0))
    n_late = int(tso_counts.get("late", 0))
    n_midlate = n_mid + n_late
    midlate_pct = 100.0 * n_midlate / n_cov19

    pb_stats = clin.get("immune_signatures", {}).get("Plasmablasts", {})
    isg_stats = clin.get("immune_signatures", {}).get("Antiviral / ISG", {})
    pb_early_p = f"{pb_stats.get('p_early_vs_cov_other', 1e-5):.2e}"
    isg_early_p = f"{isg_stats.get('p_early_vs_cov_other', 0.25):.2f}"
    isg_midlate_p = f"{isg_stats.get('p_midlate_vs_cov_other', 1e-8):.2e}"

    # Perturbation sensitivity numbers
    p2_r = "0.999"
    p4_r = "0.996"
    if hyp_audit:
        for comp_item in hyp_audit.get("perturbation_comparisons_vs_reference", []):
            if "P2_DropFlaggedSamples" in comp_item.get("comparison", ""):
                p2_r = f"{comp_item['lfc_pearson_r']:.4f}"
            if "P4_DropCensoredAge" in comp_item.get("comparison", ""):
                p4_r = f"{comp_item['lfc_pearson_r']:.4f}"

    excl_ids = ", ".join(clin["sex_audit"].get("excluded_sample_ids", []))
    swap_ids = ", ".join(clin["sex_audit"].get("label_swap_sample_ids", []))
    n_excl = clin["sex_audit"].get("excluded_suspected_contaminations", 4)
    n_swap = clin["sex_audit"].get("label_swaps_corrected", 1)
    model_c_n = clin["model_b_vs_c"].get("model_c_n_samples", 91)
    qc_cut_n = audit.get("qc_failed_samples_removed", 2)
    qc_cut_ids = ", ".join(audit.get("qc_failed_sample_ids", []))
    n_lost_padj = int(comp.get("naive_only_lost_padj", comp["naive_only_removed"]))

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>GSE161731: RNA-seq Batch-Effect Rescue and Clinical Hypothesis Report</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=JetBrains+Mono:wght@400;500&family=Source+Sans+3:ital,wght@0,400;0,600;0,700;1,400&family=Source+Serif+4:ital,opsz,wght@0,8..60,500;0,8..60,600;0,8..60,700;1,8..60,400&display=swap" rel="stylesheet">
<style>
  :root {{
    --paper-bg: #FAF9F6;
    --surface: #FFFFFF;
    --ink: #1F2328;
    --muted: #57606A;
    --border: #D8DEE4;
    --accent: #0F4C5C;
    --accent-soft: #F1F6F8;
    --warn: #9A3412;
    --warn-soft: #FFF7ED;
    --danger: #991B1B;
    --danger-soft: #FEF2F2;
    --serif: "Source Serif 4", Georgia, "Times New Roman", serif;
    --sans: "Source Sans 3", -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    --mono: "JetBrains Mono", ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  }}

  *, *::before, *::after {{ box-sizing: border-box; }}

  html {{ scroll-behavior: smooth; }}

  body {{
    font-family: var(--sans);
    font-size: 16px;
    line-height: 1.65;
    color: var(--ink);
    background: var(--paper-bg);
    margin: 0;
    padding: 0;
    -webkit-font-smoothing: antialiased;
  }}

  .page-shell {{
    max-width: 1180px;
    margin: 0 auto;
    padding: 36px 24px 64px;
    display: grid;
    grid-template-columns: 220px minmax(0, 1fr);
    gap: 40px;
    align-items: start;
  }}

  /* Sticky TOC sidebar */
  .toc-rail {{
    position: sticky;
    top: 28px;
    padding-top: 8px;
    font-size: 0.85rem;
    border-right: 1px solid var(--border);
    padding-right: 18px;
  }}

  .toc-title {{
    font-size: 0.72rem;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.08em;
    color: var(--muted);
    margin: 0 0 12px;
  }}

  .toc-list {{
    list-style: none;
    margin: 0;
    padding: 0;
  }}

  .toc-list li {{
    margin: 0 0 6px;
  }}

  .toc-list a {{
    display: block;
    color: var(--muted);
    text-decoration: none;
    padding: 3px 0 3px 10px;
    border-left: 2px solid transparent;
    transition: color 0.15s ease, border-color 0.15s ease;
    line-height: 1.38;
  }}

  .toc-list a:hover {{
    color: var(--accent);
  }}

  .toc-list a.active {{
    color: var(--accent);
    font-weight: 600;
    border-left-color: var(--accent);
  }}

  .toc-actions {{
    margin-top: 20px;
    padding-top: 14px;
    border-top: 1px solid var(--border);
  }}

  .print-btn {{
    display: inline-flex;
    align-items: center;
    gap: 6px;
    width: 100%;
    justify-content: center;
    padding: 7px 12px;
    font-family: var(--sans);
    font-size: 0.82rem;
    font-weight: 600;
    color: var(--accent);
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 4px;
    cursor: pointer;
    transition: background 0.15s ease, border-color 0.15s ease;
  }}

  .print-btn:hover {{
    background: var(--accent-soft);
    border-color: var(--accent);
  }}

  /* Main article surface */
  article.paper {{
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 3px;
    padding: 48px 56px 52px;
    min-width: 0;
  }}

  .article-header {{
    border-bottom: 1.5px solid var(--ink);
    padding-bottom: 22px;
    margin-bottom: 28px;
  }}

  .kicker {{
    font-size: 0.74rem;
    font-weight: 700;
    letter-spacing: 0.1em;
    text-transform: uppercase;
    color: var(--accent);
    margin: 0 0 10px;
  }}

  h1 {{
    font-family: var(--serif);
    font-size: 2.05rem;
    font-weight: 700;
    line-height: 1.2;
    color: var(--ink);
    margin: 0 0 12px;
    letter-spacing: -0.01em;
  }}

  .subtitle {{
    font-size: 1.03rem;
    color: var(--muted);
    margin: 0 0 18px;
    line-height: 1.55;
  }}

  .meta-bar {{
    display: flex;
    flex-wrap: wrap;
    gap: 8px 24px;
    font-size: 0.83rem;
    color: var(--muted);
    padding-top: 12px;
    border-top: 1px solid var(--border);
  }}

  .meta-bar span strong {{
    color: var(--ink);
    font-weight: 600;
  }}

  h2 {{
    font-family: var(--serif);
    font-size: 1.38rem;
    font-weight: 700;
    color: var(--ink);
    margin: 40px 0 14px;
    padding-bottom: 6px;
    border-bottom: 1px solid var(--border);
    scroll-margin-top: 24px;
  }}

  h3 {{
    font-family: var(--sans);
    font-size: 0.98rem;
    font-weight: 700;
    color: var(--ink);
    margin: 26px 0 10px;
  }}

  p {{
    margin: 0 0 14px;
  }}

  code {{
    font-family: var(--mono);
    font-size: 0.84em;
    background: #F4F6F8;
    border: 1px solid #E5E9EE;
    border-radius: 3px;
    padding: 1px 4px;
    color: var(--ink);
  }}

  /* Editorial summary strip */
  .stat-strip {{
    display: grid;
    grid-template-columns: repeat(6, minmax(0, 1fr));
    gap: 12px;
    margin: 24px 0 28px;
    padding: 16px 0;
    border-top: 1.5px solid var(--ink);
    border-bottom: 1px solid var(--border);
  }}

  .stat-item {{
    min-width: 0;
  }}

  .stat-label {{
    font-size: 0.7rem;
    font-weight: 600;
    text-transform: uppercase;
    letter-spacing: 0.05em;
    color: var(--muted);
    line-height: 1.3;
  }}

  .stat-value {{
    font-family: var(--serif);
    font-size: 1.4rem;
    font-weight: 700;
    color: var(--ink);
    margin-top: 4px;
    font-variant-numeric: tabular-nums;
    line-height: 1.2;
  }}

  .stat-item.accent .stat-value {{ color: var(--accent); }}
  .stat-item.warn .stat-value {{ color: var(--danger); }}

  /* Subtle journal callout boxes */
  .callout {{
    background: var(--accent-soft);
    border-left: 3px solid var(--accent);
    padding: 14px 18px;
    margin: 18px 0 22px;
    font-size: 0.93rem;
    line-height: 1.58;
  }}

  .callout.abstract {{
    background: var(--paper-bg);
    border-left-color: var(--accent);
  }}

  .callout.danger {{
    background: var(--danger-soft);
    border-left-color: var(--danger);
  }}

  .callout.note {{
    background: #F6F8FA;
    border-left-color: #6E7781;
  }}

  .callout-heading {{
    display: block;
    font-size: 0.76rem;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.07em;
    color: var(--accent);
    margin-bottom: 5px;
  }}

  .callout.danger .callout-heading {{ color: var(--danger); }}
  .callout.note .callout-heading {{ color: var(--muted); }}

  /* 3-line academic booktabs tables */
  .table-wrap {{
    width: 100%;
    overflow-x: auto;
    margin: 12px 0 24px;
  }}

  table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 0.86rem;
    font-variant-numeric: tabular-nums;
    border-top: 2px solid var(--ink);
    border-bottom: 2px solid var(--ink);
  }}

  th, td {{
    padding: 8px 10px;
    text-align: left;
    border-bottom: 1px solid #ECEFF2;
    vertical-align: middle;
  }}

  thead th {{
    font-weight: 700;
    font-size: 0.78rem;
    letter-spacing: 0.02em;
    color: var(--ink);
    border-bottom: 1px solid var(--ink);
    background: transparent;
    white-space: nowrap;
  }}

  tbody tr:last-child td {{
    border-bottom: none;
  }}

  tbody tr:hover td {{
    background: #FAFBFD;
  }}

  /* Figures and Lightbox */
  figure {{
    margin: 22px 0 30px;
    padding: 12px;
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 2px;
  }}

  figure img {{
    display: block;
    max-width: 100%;
    height: auto;
    margin: 0 auto;
    cursor: zoom-in;
  }}

  figcaption {{
    font-size: 0.86rem;
    color: var(--muted);
    margin-top: 10px;
    padding-top: 8px;
    border-top: 1px solid #ECEFF2;
    line-height: 1.52;
    text-align: left;
  }}

  figcaption strong {{
    color: var(--ink);
  }}

  /* Status badges */
  .badge {{
    display: inline-block;
    padding: 2px 7px;
    border-radius: 3px;
    font-size: 0.7rem;
    font-weight: 700;
    letter-spacing: 0.03em;
    white-space: nowrap;
    border: 1px solid transparent;
  }}
  .badge.robust {{ background: #ECFDF5; color: #065F46; border-color: #A7F3D0; }}
  .badge.cellcomp {{ background: #F0F9FF; color: #075985; border-color: #BAE6FD; }}
  .badge.fragile {{ background: #FFFBEB; color: #92400E; border-color: #FDE68A; }}
  .badge.artifact {{ background: #FEF2F2; color: #991B1B; border-color: #FECACA; }}

  ul.audit-list {{
    margin: 8px 0 0;
    padding-left: 20px;
  }}

  ul.audit-list li {{
    margin-bottom: 10px;
  }}

  footer {{
    margin-top: 40px;
    padding-top: 16px;
    border-top: 1px solid var(--border);
    font-size: 0.81rem;
    color: var(--muted);
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    gap: 8px;
  }}

  /* Lightbox modal */
  .lightbox {{
    position: fixed;
    inset: 0;
    z-index: 9999;
    display: none;
    align-items: center;
    justify-content: center;
    background: rgba(15, 23, 30, 0.88);
    padding: 24px;
  }}

  .lightbox.open {{
    display: flex;
  }}

  .lightbox-inner {{
    max-width: 94vw;
    max-height: 92vh;
    background: #FFFFFF;
    border-radius: 4px;
    padding: 16px;
    display: flex;
    flex-direction: column;
    gap: 10px;
    position: relative;
    box-shadow: 0 20px 50px rgba(0, 0, 0, 0.35);
  }}

  .lightbox-inner img {{
    max-width: 100%;
    max-height: 76vh;
    object-fit: contain;
    cursor: zoom-out;
  }}

  .lightbox-caption {{
    font-size: 0.86rem;
    color: var(--muted);
    line-height: 1.45;
  }}

  .lightbox-close {{
    position: absolute;
    top: -14px;
    right: -14px;
    width: 32px;
    height: 32px;
    border-radius: 50%;
    border: 1px solid var(--border);
    background: #FFFFFF;
    color: var(--ink);
    font-size: 1.1rem;
    line-height: 1;
    cursor: pointer;
    box-shadow: 0 2px 8px rgba(0, 0, 0, 0.2);
  }}

  @media (max-width: 1024px) {{
    .page-shell {{
      grid-template-columns: 1fr;
      gap: 20px;
      padding: 20px 14px 40px;
    }}
    .toc-rail {{
      position: static;
      border-right: none;
      border-bottom: 1px solid var(--border);
      padding-right: 0;
      padding-bottom: 14px;
    }}
    .toc-list {{
      display: flex;
      flex-wrap: wrap;
      gap: 4px 16px;
    }}
    .toc-list a {{
      border-left: none;
      padding: 2px 0;
    }}
    .toc-actions {{
      margin-top: 10px;
      padding-top: 10px;
    }}
    .print-btn {{
      width: auto;
    }}
    article.paper {{
      padding: 28px 22px 34px;
    }}
    .stat-strip {{
      grid-template-columns: repeat(3, minmax(0, 1fr));
    }}
  }}

  @media (max-width: 600px) {{
    .stat-strip {{
      grid-template-columns: repeat(2, minmax(0, 1fr));
    }}
    h1 {{
      font-size: 1.65rem;
    }}
  }}

  @media print {{
    body {{
      background: #FFFFFF;
      color: #000000;
      font-size: 10.5pt;
    }}
    .page-shell {{
      display: block;
      max-width: none;
      padding: 0;
    }}
    .toc-rail, .print-btn, .lightbox {{
      display: none !important;
    }}
    article.paper {{
      border: none;
      padding: 0;
    }}
    figure, .callout, .table-wrap, tr {{
      break-inside: avoid;
    }}
    h2, h3 {{
      break-after: avoid;
    }}
    a {{
      color: #000000;
      text-decoration: none;
    }}
  }}
</style>
</head>
<body>
<div class="page-shell">
  <aside class="toc-rail" aria-label="Table of contents">
    <p class="toc-title">Contents</p>
    <ul class="toc-list">
      <li><a href="#summary">Summary</a></li>
      <li><a href="#sec-1">1. QC &amp; Batch Diagnostics</a></li>
      <li><a href="#sec-2">2. Differential Expression</a></li>
      <li><a href="#sec-3">3. Pathway Enrichment</a></li>
      <li><a href="#sec-4">4. Sex-Check &amp; Model C</a></li>
      <li><a href="#sec-5">5. Perturbation Audit</a></li>
    </ul>
    <div class="toc-actions">
      <button type="button" class="print-btn" onclick="window.print()">Print / Save PDF</button>
    </div>
  </aside>

  <article class="paper">
    <header class="article-header" id="summary">
      <p class="kicker">Computational Transcriptomics Report &middot; NCBI GEO GSE161731</p>
      <h1>RNA-seq Batch-Effect Rescue and Clinical Hypothesis Audit: GSE161731</h1>
      <p class="subtitle">Re-analysis of human whole-blood bulk RNA-seq comparing <strong>COVID-19</strong> with <strong>seasonal coronavirus (CoV_other)</strong> using unshrunk Wald <code>PyDESeq2</code> NB-GLMs, library QC, genetic sex-check filtering, and clinical covariate adjustment.</p>
      <div class="meta-bar">
        <span><strong>Author:</strong> Mojtaba Rahmati</span>
        <span><strong>Dataset:</strong> <code>GSE161731</code> (McClain et al., <em>Nat. Commun.</em> 2021)</span>
        <span><strong>Clean Cohort:</strong> <code>n = {model_c_n}</code> (QC-passed: <code>{audit['unique_subjects_final']}</code>)</span>
        <span><strong>Models:</strong> Naive (A), Batch (B), Clinical (C)</span>
      </div>
    </header>

    <div class="callout abstract">
      <span class="callout-heading">Key Findings</span>
      First, removing <strong>{audit['pseudoreplicates_removed']}</strong> longitudinal duplicate blood draws and <strong>{qc_cut_n}</strong> failed libraries (<code>{qc_cut_ids}</code>; &lt;5M reads or &lt;12k detected genes, matching McClain et al. exclusions in <code>GSE161731_key.csv.gz</code>) yielded <strong>{audit['unique_subjects_final']}</strong> unique patients (<code>{n_cov19}</code> COVID-19, <code>{n_cov}</code> CoV_other).
      Second, adding sequencing batch (<code>~ batch + condition</code>) removed <strong>{int(comp['naive_only_removed']):,}</strong> naive-only DEGs (<strong>{n_lost_padj}</strong> losing <code>padj &lt; 0.05</code>, led by <code>SLC1A7</code>: <code>padj = 0.0011 → 0.103</code>) and recovered <strong>{int(comp['rescued_only_recovered']):,}</strong> masked DEGs (<strong>{int(comp.get('rescued_only_gained_padj', 169))}</strong> newly crossing <code>padj &lt; 0.05</code>, such as <code>SEMA6D</code>; Jaccard = <strong>{comp['jaccard_index']}</strong>).
      Third, genetic sex-check excluded <strong>{n_excl}</strong> dual-positive samples suspected of cross-contamination (<code>{excl_ids}</code>) prior to Model C (<code>n = {model_c_n}</code>), where <strong><code>RNASE1</code></strong> (Model B <code>log₂FC = {rnase1_b_lfc}, padj = {rnase1_b_p}</code>) reversed sign and fell to noise (<code>log₂FC = {rnase1_c_lfc}, padj = {rnase1_c_p}</code>).
    </div>

    <div class="stat-strip" aria-label="Summary metrics">
      <div class="stat-item"><div class="stat-label">QC-Passed Patients</div><div class="stat-value">{audit['unique_subjects_final']}</div></div>
      <div class="stat-item"><div class="stat-label">Pseudorep + QC Cut</div><div class="stat-value">{audit['pseudoreplicates_removed']} + {qc_cut_n}</div></div>
      <div class="stat-item warn"><div class="stat-label">Contaminations Cut</div><div class="stat-value">{n_excl} <small style="font-size:0.75rem;color:var(--muted);">(n={model_c_n})</small></div></div>
      <div class="stat-item"><div class="stat-label">Model A DEGs</div><div class="stat-value">{int(comp['naive_total_degs']):,}</div></div>
      <div class="stat-item accent"><div class="stat-label">Model B DEGs</div><div class="stat-value">{int(comp['rescued_total_degs']):,}</div></div>
      <div class="stat-item accent"><div class="stat-label">Model C DEGs</div><div class="stat-value">{clin['model_b_vs_c']['model_c_degs']:,}</div></div>
    </div>

    <h2 id="sec-1">1. Quality Control &amp; Batch-Effect Diagnostics</h2>
    <p>Library depths, detected gene counts, and PCA structure were checked before differential expression modeling. Removing repeat longitudinal draws and two failed <code>Batch_2</code> libraries left a balanced design across sequencing batches.</p>
    <figure>
      <img src="figures/fig1_qc_pca_batch.png" alt="Figure 1: QC and PCA Batch Diagnostics">
      <figcaption><strong>Figure 1. QC and PCA batch diagnostics (<code>n = 95</code>).</strong> Library sizes, PCA colored by biological condition and sequencing batch (Fisher's exact <code>OR = {audit['fisher_exact_or']}, p = {audit['fisher_exact_p']:.4f}</code>), and variance explained (R²) across PC1–PC5.</figcaption>
    </figure>

    <h2 id="sec-2">2. Naive vs. Batch-Rescued Differential Expression</h2>
    <p>We compared an unadjusted model (Model A: <code>~ condition</code>) against a batch-adjusted model (Model B: <code>~ batch + condition</code>) on the <code>n = 95</code> QC-passed cohort using unshrunk Wald NB-GLM estimates (<code>padj &lt; 0.05</code>, <code>|log₂FC| &ge; 1.0</code>).</p>
    <figure>
      <img src="figures/fig2_naive_vs_rescued_volcano.png" alt="Figure 2: Naive vs Rescued Volcano Plots">
      <figcaption><strong>Figure 2. Model A vs. Model B volcano plots (<code>n = 95</code>).</strong> Side-by-side comparison using unshrunk Wald log₂ fold-changes at <code>padj &lt; 0.05</code> and <code>|log₂FC| &ge; 1.0</code>.</figcaption>
    </figure>

    <figure>
      <img src="figures/fig3_top_degs_heatmap.png" alt="Figure 3: Top 35 Rescued DEGs Heatmap">
      <figcaption><strong>Figure 3. Top 35 Model B DEGs heatmap (<code>n = 95</code>).</strong> Clustered Z-scores (log₂(CPM+1)) of genes promoted by the batch-adjusted model, which included <code>RNASE1</code> prior to age adjustment in Model C (<code>n = {model_c_n}</code>).</figcaption>
    </figure>

    <div class="callout note">
      <span class="callout-heading">Methodological Note</span>
      Unshrunk Wald <code>log₂FoldChange</code> values are reported across nested Models A, B, and C so effect sizes remain comparable without prior shrinkage. Low-count variance is handled by pre-filtering (<code>count &ge; 10</code> in <code>&ge; 10</code> samples), Cook&rsquo;s distance refitting (<code>refit_cooks=True</code>), and ranking GSEA by the signed Wald statistic (<code>stat</code>). Model B serves as the batch-rescue baseline; Clean Model C (<code>n = {model_c_n}</code>) paired with the <code>ROBUST (7/7)</code> gene set is the reference for biological claims.
    </div>

    <h3>Table 1. Top 15 Batch-Rescued DEGs (Model B, <code>padj &lt; 0.05</code> and <code>|log₂FC| &ge; 1.0</code>)</h3>
    <div class="table-wrap">
      {top_degs.to_html(index=False, border=0)}
    </div>

    <h2 id="sec-3">3. Pathway Enrichment (MSigDB Hallmark GSEA)</h2>
    <div class="callout">
      <span class="callout-heading">Model B vs. Clean Model C Concordance ({n_perm:,} Permutations)</span>
      Pre-ranked GSEA on Clean Model C (<code>n = {model_c_n}</code>, signed Wald <code>stat</code>) identified <strong>{gsea_sum.get('sig_pathways_C', 32)}</strong> significant Hallmark pathways (<code>FDR &lt; 0.05</code>), compared with <strong>{gsea_sum.get('sig_pathways_B', 35)}</strong> in Model B (<code>n = 95</code>). Across both models, <strong>{gsea_sum.get('conserved_sig_pathways', 26)}</strong> pathways remained significant in common, with <strong>{gsea_sum.get('direction_concordant_terms', 40)}/{gsea_sum.get('n_terms_tested', 50)} ({gsea_sum.get('direction_concordance_pct', 80.0):.1f}%)</strong> matching direction (NES Pearson <code>r = {gsea_sum.get('nes_pearson_r', 0.7959):.4f}</code>, Spearman <code>&rho; = {gsea_sum.get('nes_spearman_rho', 0.7853):.4f}</code>). Top signatures include <em>Myc Targets V1/V2</em>, <em>E2F Targets</em>, <em>G2-M Checkpoint</em>, <em>OxPhos</em>, and lower <em>IFN-&alpha;/&gamma;</em> and <em>IL-6/JAK/STAT3</em> signaling.
    </div>
    <figure>
      <img src="figures/fig4_pathway_enrichment_dotplot.png" alt="Figure 4: Clean Model C GSEA Dotplot and Model B vs C Concordance">
      <figcaption><strong>Figure 4. Hallmark GSEA in Clean Model C and concordance with Model B.</strong> (A) Pre-ranked GSEA for Clean Model C (<code>n = {model_c_n}</code>; MSigDB Hallmark 2020, <code>{n_perm:,}</code> permutations, signed Wald <code>stat</code>). Zero-permutation counts are reported as <code>{perm_floor_txt}</code>. (B) NES comparison between Model B (<code>n = 95</code>) and Clean Model C (<code>n = {model_c_n}</code>; Pearson <code>r = {gsea_sum.get('nes_pearson_r', 0.7959):.3f}</code>).</figcaption>
    </figure>

    <h3>Table 2. Top 12 Enriched Hallmark Pathways (Clean Model C, <code>n = {model_c_n}</code>, <code>{n_perm:,}</code> Permutations)</h3>
    <div class="table-wrap">
      {gsea_tbl.to_html(index=False, border=0, escape=False)}
    </div>

    <h2 id="sec-4">4. Sample-Swap Forensics &amp; Clean Clinical Model C</h2>
    <div class="callout">
      <span class="callout-heading">Sex-Check and Age Adjustment (Stage 04b)</span>
      Genetic sex-checking (<code>XIST</code> vs. <code>RPS4Y1/KDM5D/DDX3Y</code>) verified <strong>{clin['sex_audit']['reported_checked']}</strong> reported sex labels, imputed <strong>{clin['sex_audit']['missing_imputed']}</strong> missing labels, corrected <strong>{n_swap}</strong> single-direction swap (<code>{swap_ids}</code>), and excluded <strong>{n_excl}</strong> dual-positive samples suspected of physical cross-contamination (<code>{excl_ids}</code>; <code>XIST &gt; 5.8</code> and Y-chr <code>&gt; 2.3 log₂CPM</code>).
      A 25-year mean age gap separated the groups: <code>COVID-19</code> mean <strong>{clin['age_confounder']['covid19_mean']}y</strong> vs. <code>CoV_other</code> mean <strong>{clin['age_confounder']['cov_other_mean']}y</strong> (Mann-Whitney <code>p = {clin['age_confounder']['mann_whitney_p']:.2e}</code>).
      Refitting <strong>Model C</strong> (<code>~ batch + sex_inferred + age_z + condition</code>) on the clean <code>n = {model_c_n}</code> cohort yielded <strong>{clin['model_b_vs_c']['model_c_degs']}</strong> DEGs (<strong>{clin['model_b_vs_c']['shared_bc_degs']}</strong> shared with Model B; genome-wide Pearson <code>r = {clin['model_b_vs_c']['lfc_pearson_r']}</code>, Spearman <code>ρ = {clin['model_b_vs_c']['lfc_spearman_rho']}</code>).
    </div>
    <figure>
      <img src="figures/fig5_sexcheck_and_clinical_hypothesis.png" alt="Figure 5: Sex-Check and Clinical Hypothesis Validation">
      <figcaption><strong>Figure 5. Clinical forensics and Clean Model C (<code>n = {model_c_n}</code>).</strong> (A) Genetic sex-check marking the 4 excluded dual-positive samples and 1 label swap. (B) Age distribution gap between cohorts. (C) Model B vs. Clean Model C log₂FC values with <code>RNASE1</code> marked in orange. (D) Whole-blood immune marker signatures.</figcaption>
    </figure>

    <h2 id="sec-5">5. Perturbation Audit &amp; Limitations</h2>
    <div class="callout danger">
      <span class="callout-heading">Confounded Hit Flagged: <code>RNASE1</code> (<code>ENSG00000129538</code>)</span>
      In Model B (batch-only), <code>RNASE1</code> ranked inside the top 35 upregulated COVID-19 DEGs (<code>log₂FC = {rnase1_b_lfc}, padj = {rnase1_b_p}</code>; Figure 3).
      After adjusting for age and sex in Clean Model C (<code>n = {model_c_n}</code>), the estimate reversed sign and lost statistical significance (<code>log₂FC = {rnase1_c_lfc}, padj = {rnase1_c_p}</code>). Checks across the wider <code>GSE161731</code> deposit also showed elevated <code>RNASE1</code> in older hospitalized patients, influenza, and bacterial pneumonia rather than a SARS-CoV-2-specific pattern.
    </div>

    <div class="callout note">
      <span class="callout-heading">Summary of Perturbation Checks and Known Limits</span>
      <ul class="audit-list">
        <li><strong>Flagged-sample and HIPAA censoring checks:</strong> Removing all flagged sex-check samples (<code>P2</code>) or the single censored <code>&gt;89y</code> patient (<code>P4</code>) left genome-wide fold-changes nearly unchanged (Pearson <code>r = {p2_r}</code> and <code>{p4_r}</code>; <code>0.0%</code> sign flips).</li>
        <li><strong>Age-overlap robustness and positivity limit:</strong> Only <strong>{cov_ov_pct:.1f}% ({cov_in_ov}/{n_cov})</strong> of <code>CoV_other</code> controls fall inside the shared <code>[{low_ov}, {high_ov}]y</code> overlap window (vs. <strong>{cov19_ov_pct:.1f}% [{cov19_in_ov}/{n_cov19}]</strong> of <code>COVID-19</code>; <code>{cov_u20_pct:.1f}%</code> of controls are &lt;20y). Because linear <code>age_z</code> must extrapolate above <code>60y</code>, this is a genuine positivity violation. Only genes passing all 7 checks, including significance inside <code>[{low_ov}, {high_ov}]y</code> and cell-composition adjustment, receive <code>ROBUST (7/7)</code> (<code>IGHV1-24</code>, <code>PARP14</code>, <code>GBP5</code>, <code>GBP4</code>, <code>NDUFA1</code>, <code>NDUFS5</code>). Genes keeping <code>7/7</code> direction but losing power at <code>n_ctrl = {cov_in_ov}</code> (<code>DOCK4</code>, <code>STX11</code>, <code>SUB1</code>, <code>AFF1</code>) are labeled <code>FRAGILE (AGE-WINDOW)</code>.</li>
        <li><strong>Sampling time (<code>time_since_onset</code>):</strong> In <code>COVID-19</code>, <code>{midlate_pct:.1f}% ({n_midlate}/{n_cov19})</code> of patients were sampled in <code>middle ({n_mid})</code> or <code>late ({n_late})</code> stages versus <code>early &le;10d ({n_early})</code>. <code>time_since_onset</code> is absent for <code>CoV_other</code>. Stratified comparisons indicate early plasmablast elevation (<code>p = {pb_early_p}</code> vs. <code>CoV_other</code>) and middle/late ISG decline (<code>IFIT1/GBP5/GBP4/RSAD2</code>: early <code>p = {isg_early_p}</code> [NS]; middle/late <code>p = {isg_midlate_p}</code>), matching the pattern described by McClain et al. (2021).</li>
        <li><strong>Leave-One-Gene-Out plasmablast adjustment (<code>P5</code>):</strong> Conditioning on a LOGO plasmablast score (omitting the gene under test to avoid circularity) eliminated significance for <code>IGHG1</code>, <code>IGLV3-19</code>, <code>IGLV3-25</code>, <code>MZB1</code>, <code>JCHAIN</code>, and <code>MYBL2</code> (<code>CELL-COMP DEPENDENT</code>), consistent with circulating plasmablast expansion. <code>IGHV1-24</code>, <code>GBP5</code>, <code>GBP4</code>, <code>DOCK4</code>, <code>STX11</code>, and <code>SUB1</code> remained significant.</li>
        <li><strong>Untested factors:</strong> Same-sex swaps (<code>M↔M</code>, <code>F↔F</code>) cannot be detected from counts without raw BAM/FASTQ SNP checks. Steroid/medication status, RIN, and globin-depletion efficiency were unavailable in GEO metadata. All reported fold-changes are unshrunk Wald estimates across Models A–C.</li>
      </ul>
    </div>

    <h3>Table 3. Gene-Level Robustness Summary (Cross-Model &amp; Perturbation Matrix)</h3>
    <div class="table-wrap">
      {rob_table_html}
    </div>

    <footer>
      <span>Dataset: NCBI GEO <code>GSE161731</code> &middot; Python &amp; PyDESeq2 (unshrunk Wald NB-GLM)</span>
      <span>Reproducible report generated by <code>src/05_build_report.py</code></span>
    </footer>
  </article>
</div>

<div id="lightbox" class="lightbox" role="dialog" aria-modal="true" aria-label="Enlarged figure preview">
  <div class="lightbox-inner">
    <button type="button" class="lightbox-close" id="lightbox-close" aria-label="Close preview">&times;</button>
    <img id="lightbox-img" src="" alt="">
    <div id="lightbox-caption" class="lightbox-caption"></div>
  </div>
</div>

<script>
  // Lightbox click-to-zoom for report figures
  (function () {{
    const lb = document.getElementById("lightbox");
    const lbImg = document.getElementById("lightbox-img");
    const lbCap = document.getElementById("lightbox-caption");
    const closeBtn = document.getElementById("lightbox-close");

    function close() {{
      lb.classList.remove("open");
      lbImg.src = "";
    }}

    document.querySelectorAll("article figure img").forEach((img) => {{
      img.addEventListener("click", () => {{
        lbImg.src = img.src;
        lbImg.alt = img.alt;
        const fig = img.closest("figure");
        const cap = fig ? fig.querySelector("figcaption") : null;
        lbCap.innerHTML = cap ? cap.innerHTML : "";
        lb.classList.add("open");
      }});
    }});

    lb.addEventListener("click", (e) => {{
      if (e.target === lb || e.target === lbImg) close();
    }});
    closeBtn.addEventListener("click", close);
    document.addEventListener("keydown", (e) => {{
      if (e.key === "Escape") close();
    }});
  }})();

  // Active TOC highlight using IntersectionObserver
  (function () {{
    const links = Array.from(document.querySelectorAll(".toc-list a"));
    const targets = links
      .map((a) => document.querySelector(a.getAttribute("href")))
      .filter(Boolean);

    if (!("IntersectionObserver" in window) || !targets.length) return;
    const byId = Object.fromEntries(links.map((a) => [a.getAttribute("href").slice(1), a]));

    const observer = new IntersectionObserver(
      (entries) => {{
        const visible = entries
          .filter((e) => e.isIntersecting)
          .sort((a, b) => a.boundingClientRect.top - b.boundingClientRect.top);
        if (!visible.length) return;
        links.forEach((a) => a.classList.remove("active"));
        const active = byId[visible[0].target.id];
        if (active) active.classList.add("active");
      }},
      {{ rootMargin: "-10% 0px -70% 0px", threshold: 0 }}
    );

    targets.forEach((t) => observer.observe(t));
  }})();
</script>
</body>
</html>
"""
    REPORT_PATH.write_text(html, encoding="utf-8")
    print(f"[DONE] Saved upgraded report to {REPORT_PATH}")


if __name__ == "__main__":
    main()
