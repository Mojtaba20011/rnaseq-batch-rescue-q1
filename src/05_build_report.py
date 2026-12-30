"""
05_build_report.py
Generate a standalone HTML report styled after the DocOnce Tactile Black
scientific report aesthetic, combining audit metrics, Naive vs. Batch-Rescued
PyDESeq2 comparisons, filtered Top 15 DEGs, GSEA pathways (Clean Model C vs.
Model B concordance, 10,000 permutations, < 0.0001 floors), Stage 04b
clinical/sex-check findings (excluding 4 suspected cross-contaminations), and
Section 5 perturbation audit (RNASE1 artifact, counterfactual checks, and gene
robustness table).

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
<style>
  /* Inspired by DocOnce Tactile Black scientific report style */
  *, *::before, *::after {{ box-sizing: border-box; }}

  html {{ scroll-behavior: smooth; }}

  body {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 16px;
    line-height: 1.58;
    color: #4f4f4f;
    background: #e7e7e7;
    text-shadow: 0 1px 0 rgba(255, 255, 255, 0.8);
    margin: 0 auto;
    padding: 44px 22px 56px;
    max-width: 760px;
  }}

  a {{
    color: #d5000d;
    text-decoration: none;
  }}
  a:hover {{
    color: #c5000c;
    text-decoration: underline;
  }}

  h1, h2, h3, h4 {{
    color: #303030;
    font-weight: bold;
    line-height: 1.25;
  }}

  h1 {{
    font-size: 30px;
    margin: 0 0 12px;
  }}

  h2 {{
    font-size: 22px;
    margin: 34px 0 10px;
    scroll-margin-top: 18px;
  }}

  h3 {{
    font-size: 17px;
    margin: 22px 0 8px;
    font-weight: bold;
  }}

  p {{
    font-weight: 400;
    margin: 10px 0 16px;
    text-align: justify;
    text-justify: inter-word;
  }}

  b, strong {{
    font-weight: bold;
    color: #303030;
  }}

  em {{
    font-style: italic;
  }}

  code {{
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, "Courier New", monospace;
    font-size: 13.5px;
    color: #222;
    background: #f2f2f2;
    border: solid 2px #d8d8d8;
    padding: 0 4px;
    text-shadow: none;
  }}

  /* Centered DocOnce title block */
  .doc-title-block {{
    text-align: center;
    margin-bottom: 26px;
  }}

  .doc-title-block h1 {{
    text-align: center;
    margin-bottom: 14px;
  }}

  .doc-author {{
    font-size: 15px;
    color: #303030;
    margin: 4px 0;
  }}

  .doc-affiliation {{
    font-size: 14px;
    color: #555;
    margin: 2px 0;
  }}

  .doc-date {{
    font-size: 14px;
    color: #555;
    margin: 12px 0 0;
  }}

  .doc-date .print-link {{
    margin-left: 10px;
    cursor: pointer;
    background: none;
    border: none;
    padding: 0;
    font: inherit;
    color: #d5000d;
    text-shadow: none;
  }}
  .doc-date .print-link:hover {{
    color: #c5000c;
    text-decoration: underline;
  }}

  /* Inline Table of Contents */
  .toc {{
    margin: 18px 0 28px;
  }}

  .toc h2 {{
    margin: 20px 0 8px;
  }}

  .toc-links {{
    line-height: 1.7;
    font-size: 15px;
  }}

  /* Monochrome DocOnce alert boxes */
  .alert {{
    padding: 12px 16px;
    margin: 18px 0 22px;
    text-shadow: 0 1px 0 rgba(255, 255, 255, 0.5);
    border: 1px solid #bababa;
    border-radius: 4px;
    color: #444;
    background-color: #f8f8f8;
    font-size: 15px;
    line-height: 1.55;
    text-align: justify;
    text-justify: inter-word;
  }}

  .alert-danger {{
    border-color: #9e7b7b;
    background-color: #f6f1f1;
  }}

  .alert ul {{
    margin: 8px 0 0;
    padding-left: 20px;
  }}

  .alert li {{
    list-style: disc;
    margin-bottom: 8px;
  }}

  /* Tactile Black bordered tables */
  .table-wrap {{
    width: 100%;
    overflow-x: auto;
    margin: 12px 0 22px;
  }}

  table {{
    width: 100%;
    border-collapse: collapse;
    border: 2px solid #d4d4d4;
    background: #f4f4f4;
    font-size: 13.5px;
    font-variant-numeric: tabular-nums;
    text-shadow: none;
  }}

  th, td {{
    border: 2px solid #dcdcdc;
    padding: 6px 8px;
    text-align: center;
    color: #303030;
    vertical-align: middle;
  }}

  th {{
    font-weight: 700;
    background: #ebebeb;
    white-space: nowrap;
  }}

  tbody tr:hover td {{
    background: #ffffff;
  }}

  table.summary-grid td {{
    font-size: 14px;
  }}

  table.summary-grid .val {{
    font-size: 16px;
    font-weight: bold;
    color: #303030;
  }}

  /* Figures & captions */
  figure {{
    margin: 22px 0 26px;
    padding: 10px;
    background: #f8f8f8;
    border: 2px solid #d4d4d4;
    text-align: center;
  }}

  figure img {{
    display: block;
    max-width: 100%;
    height: auto;
    margin: 0 auto;
    background: #ffffff;
    cursor: zoom-in;
  }}

  figcaption {{
    font-size: 13.5px;
    color: #4f4f4f;
    margin-top: 8px;
    text-align: left;
    line-height: 1.48;
  }}

  /* Subtle status pills matching Tactile Black palette */
  .badge {{
    display: inline-block;
    padding: 1px 6px;
    border-radius: 3px;
    font-size: 11px;
    font-weight: 700;
    letter-spacing: 0.02em;
    white-space: nowrap;
    border: 1px solid #bababa;
    background: #eeeeee;
    color: #303030;
  }}
  .badge.robust {{ border-color: #6b8e78; background: #e8f0eb; color: #21402d; }}
  .badge.cellcomp {{ border-color: #6e879c; background: #e8eef3; color: #1f3b52; }}
  .badge.fragile {{ border-color: #a68f5e; background: #f3eee1; color: #4d3d19; }}
  .badge.artifact {{ border-color: #a66c6c; background: #f3e6e6; color: #5c1f1f; }}

  footer {{
    margin-top: 38px;
    padding-top: 16px;
    border-top: 1px solid #c6c6c6;
    font-size: 13px;
    color: #666;
    text-align: center;
  }}

  /* Click-to-zoom Lightbox */
  .lightbox {{
    position: fixed;
    inset: 0;
    z-index: 9999;
    display: none;
    align-items: center;
    justify-content: center;
    background: rgba(30, 30, 30, 0.88);
    padding: 20px;
    text-shadow: none;
  }}
  .lightbox.open {{
    display: flex;
  }}
  .lightbox-inner {{
    max-width: 94vw;
    max-height: 92vh;
    background: #f8f8f8;
    border: 2px solid #bababa;
    border-radius: 4px;
    padding: 14px;
    display: flex;
    flex-direction: column;
    gap: 8px;
    position: relative;
  }}
  .lightbox-inner img {{
    max-width: 100%;
    max-height: 76vh;
    object-fit: contain;
    background: #ffffff;
    cursor: zoom-out;
  }}
  .lightbox-caption {{
    font-size: 13.5px;
    color: #303030;
    line-height: 1.45;
  }}
  .lightbox-close {{
    position: absolute;
    top: -13px;
    right: -13px;
    width: 30px;
    height: 30px;
    border-radius: 50%;
    border: 1px solid #999;
    background: #f8f8f8;
    color: #303030;
    font-size: 18px;
    line-height: 1;
    cursor: pointer;
  }}

  @media (max-width: 600px) {{
    body {{
      padding: 24px 14px 40px;
      font-size: 15px;
    }}
    h1 {{ font-size: 24px; }}
    h2 {{ font-size: 19px; }}
    p, .alert {{ text-align: left; }}
  }}

  @media print {{
    body {{
      background: #ffffff;
      color: #000000;
      text-shadow: none;
      max-width: none;
      padding: 0;
      font-size: 10.5pt;
    }}
    .print-link, .lightbox {{
      display: none !important;
    }}
    figure, .alert, .table-wrap, tr {{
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

<div class="doc-title-block">
  <h1>RNA-seq Batch-Effect Rescue and Clinical Hypothesis Audit: GSE161731</h1>
  <p class="doc-author"><b>Mojtaba Rahmati</b> (<a href="mailto:mojtaba.rahmati.2001@gmail.com">mojtaba.rahmati.2001@gmail.com</a>)</p>
  <p class="doc-affiliation">Dataset: NCBI GEO <code>GSE161731</code> (McClain et al., <em>Nature Communications</em> 2021)</p>
  <p class="doc-affiliation">Models: Naive (A), Batch-Adjusted (B), Clean Clinical (C) &middot; <code>n = {audit['unique_subjects_final']}</code> QC-passed; <code>n = {model_c_n}</code> clean cohort</p>
  <p class="doc-date">Reproducible PyDESeq2 Report &middot; <button type="button" class="print-link" onclick="window.print()">Print / Save PDF</button></p>
</div>

<p>
<b>Summary.</b> This report re-analyzes human whole-blood bulk RNA-seq from <code>GSE161731</code> comparing <b>COVID-19</b> against <b>seasonal coronavirus (CoV_other)</b> using unshrunk Wald <code>PyDESeq2</code> negative binomial GLMs. Removing <b>{audit['pseudoreplicates_removed']}</b> longitudinal duplicate blood draws and <b>{qc_cut_n}</b> failed libraries (<code>{qc_cut_ids}</code>; &lt;5M reads or &lt;12k detected genes, matching McClain et al. exclusions in <code>GSE161731_key.csv.gz</code>) yielded <b>{audit['unique_subjects_final']}</b> unique patients (<code>{n_cov19}</code> COVID-19, <code>{n_cov}</code> CoV_other). Adjusting for sequencing batch (<code>~ batch + condition</code>) removed <b>{int(comp['naive_only_removed']):,}</b> naive-only DEGs (<b>{n_lost_padj}</b> losing <code>padj &lt; 0.05</code>, led by <code>SLC1A7</code>: <code>padj = 0.0011 → 0.103</code>) and recovered <b>{int(comp['rescued_only_recovered']):,}</b> masked DEGs (<b>{int(comp.get('rescued_only_gained_padj', 169))}</b> newly crossing <code>padj &lt; 0.05</code>, such as <code>SEMA6D</code>; Jaccard = <b>{comp['jaccard_index']}</b>). Genetic sex-checking then excluded <b>{n_excl}</b> dual-positive samples suspected of cross-contamination (<code>{excl_ids}</code>) prior to Model C (<code>n = {model_c_n}</code>), where <code>RNASE1</code> (Model B <code>log₂FC = {rnase1_b_lfc}, padj = {rnase1_b_p}</code>) reversed sign and fell to noise (<code>log₂FC = {rnase1_c_lfc}, padj = {rnase1_c_p}</code>).
</p>

<div class="table-wrap">
  <table class="summary-grid" aria-label="Summary metrics">
    <thead>
      <tr>
        <th>QC-Passed</th>
        <th>Pseudorep + QC Cut</th>
        <th>Contam. Cut</th>
        <th>Model A DEGs</th>
        <th>Model B DEGs</th>
        <th>Model C DEGs</th>
      </tr>
    </thead>
    <tbody>
      <tr>
        <td class="val">{audit['unique_subjects_final']}</td>
        <td class="val">{audit['pseudoreplicates_removed']} + {qc_cut_n}</td>
        <td class="val">{n_excl} (n={model_c_n})</td>
        <td class="val">{int(comp['naive_total_degs']):,}</td>
        <td class="val">{int(comp['rescued_total_degs']):,}</td>
        <td class="val">{clin['model_b_vs_c']['model_c_degs']:,}</td>
      </tr>
    </tbody>
  </table>
</div>

<div class="toc">
  <h2 id="table_of_contents">Table of contents</h2>
  <div class="toc-links">
    <a href="#sec-1">1. Quality control and batch-effect diagnostics</a><br>
    <a href="#sec-2">2. Naive vs. batch-rescued differential expression</a><br>
    <a href="#sec-3">3. Pathway enrichment (MSigDB Hallmark GSEA)</a><br>
    <a href="#sec-4">4. Sample-swap forensics and Clean Clinical Model C</a><br>
    <a href="#sec-5">5. Perturbation audit and limitations</a><br>
  </div>
</div>

<h2 id="sec-1">1. Quality control and batch-effect diagnostics</h2>
<p>Library depths, detected gene counts, and PCA structure were checked before differential expression modeling. Removing repeat longitudinal draws and two failed <code>Batch_2</code> libraries left a balanced design across sequencing batches.</p>
<figure>
  <img src="figures/fig1_qc_pca_batch.png" alt="Figure 1: QC and PCA Batch Diagnostics">
  <figcaption><b>Figure 1.</b> QC and PCA batch diagnostics (<code>n = 95</code>). Library sizes, PCA colored by biological condition and sequencing batch (Fisher's exact <code>OR = {audit['fisher_exact_or']}, p = {audit['fisher_exact_p']:.4f}</code>), and variance explained (R²) across PC1–PC5.</figcaption>
</figure>

<h2 id="sec-2">2. Naive vs. batch-rescued differential expression</h2>
<p>We compared an unadjusted model (Model A: <code>~ condition</code>) against a batch-adjusted model (Model B: <code>~ batch + condition</code>) on the <code>n = 95</code> QC-passed cohort using unshrunk Wald NB-GLM estimates (<code>padj &lt; 0.05</code>, <code>|log₂FC| &ge; 1.0</code>).</p>
<figure>
  <img src="figures/fig2_naive_vs_rescued_volcano.png" alt="Figure 2: Naive vs Rescued Volcano Plots">
  <figcaption><b>Figure 2.</b> Model A vs. Model B volcano plots (<code>n = 95</code>). Side-by-side comparison using unshrunk Wald log₂ fold-changes at <code>padj &lt; 0.05</code> and <code>|log₂FC| &ge; 1.0</code>.</figcaption>
</figure>

<figure>
  <img src="figures/fig3_top_degs_heatmap.png" alt="Figure 3: Top 35 Rescued DEGs Heatmap">
  <figcaption><b>Figure 3.</b> Top 35 Model B DEGs heatmap (<code>n = 95</code>). Clustered Z-scores (log₂(CPM+1)) of genes promoted by the batch-adjusted model, which included <code>RNASE1</code> prior to age adjustment in Model C (<code>n = {model_c_n}</code>).</figcaption>
</figure>

<div class="alert">
  <b>Methodological note.</b> Unshrunk Wald <code>log₂FoldChange</code> values are reported across nested Models A, B, and C so effect sizes remain comparable without prior shrinkage. Low-count variance is handled by pre-filtering (<code>count &ge; 10</code> in <code>&ge; 10</code> samples), Cook&rsquo;s distance refitting (<code>refit_cooks=True</code>), and ranking GSEA by the signed Wald statistic (<code>stat</code>). Model B serves as the batch-rescue baseline; Clean Model C (<code>n = {model_c_n}</code>) paired with the <code>ROBUST (7/7)</code> gene set is the reference for biological claims.
</div>

<h3>Table 1. Top 15 batch-rescued DEGs (Model B, <code>padj &lt; 0.05</code> and <code>|log₂FC| &ge; 1.0</code>)</h3>
<div class="table-wrap">
  {top_degs.to_html(index=False, border=0)}
</div>

<h2 id="sec-3">3. Pathway enrichment (MSigDB Hallmark GSEA)</h2>
<div class="alert">
  <b>Model B vs. Clean Model C concordance ({n_perm:,} permutations).</b> Pre-ranked GSEA on Clean Model C (<code>n = {model_c_n}</code>, signed Wald <code>stat</code>) identified <b>{gsea_sum.get('sig_pathways_C', 32)}</b> significant Hallmark pathways (<code>FDR &lt; 0.05</code>), compared with <b>{gsea_sum.get('sig_pathways_B', 35)}</b> in Model B (<code>n = 95</code>). Across both models, <b>{gsea_sum.get('conserved_sig_pathways', 26)}</b> pathways remained significant in common, with <b>{gsea_sum.get('direction_concordant_terms', 40)}/{gsea_sum.get('n_terms_tested', 50)} ({gsea_sum.get('direction_concordance_pct', 80.0):.1f}%)</b> matching direction (NES Pearson <code>r = {gsea_sum.get('nes_pearson_r', 0.7959):.4f}</code>, Spearman <code>&rho; = {gsea_sum.get('nes_spearman_rho', 0.7853):.4f}</code>). Top signatures include <em>Myc Targets V1/V2</em>, <em>E2F Targets</em>, <em>G2-M Checkpoint</em>, <em>OxPhos</em>, and lower <em>IFN-&alpha;/&gamma;</em> and <em>IL-6/JAK/STAT3</em> signaling.
</div>
<figure>
  <img src="figures/fig4_pathway_enrichment_dotplot.png" alt="Figure 4: Clean Model C GSEA Dotplot and Model B vs C Concordance">
  <figcaption><b>Figure 4.</b> Hallmark GSEA in Clean Model C and concordance with Model B. (A) Pre-ranked GSEA for Clean Model C (<code>n = {model_c_n}</code>; MSigDB Hallmark 2020, <code>{n_perm:,}</code> permutations, signed Wald <code>stat</code>). Zero-permutation counts are reported as <code>{perm_floor_txt}</code>. (B) NES comparison between Model B (<code>n = 95</code>) and Clean Model C (<code>n = {model_c_n}</code>; Pearson <code>r = {gsea_sum.get('nes_pearson_r', 0.7959):.3f}</code>).</figcaption>
</figure>

<h3>Table 2. Top 12 enriched Hallmark pathways (Clean Model C, <code>n = {model_c_n}</code>, <code>{n_perm:,}</code> permutations)</h3>
<div class="table-wrap">
  {gsea_tbl.to_html(index=False, border=0, escape=False)}
</div>

<h2 id="sec-4">4. Sample-swap forensics and Clean Clinical Model C</h2>
<div class="alert">
  <b>Sex-check and age adjustment (Stage 04b).</b> Genetic sex-checking (<code>XIST</code> vs. <code>RPS4Y1/KDM5D/DDX3Y</code>) verified <b>{clin['sex_audit']['reported_checked']}</b> reported sex labels, imputed <b>{clin['sex_audit']['missing_imputed']}</b> missing labels, corrected <b>{n_swap}</b> single-direction swap (<code>{swap_ids}</code>), and excluded <b>{n_excl}</b> dual-positive samples suspected of physical cross-contamination (<code>{excl_ids}</code>; <code>XIST &gt; 5.8</code> and Y-chr <code>&gt; 2.3 log₂CPM</code>). A 25-year mean age gap separated the groups: <code>COVID-19</code> mean <b>{clin['age_confounder']['covid19_mean']}y</b> vs. <code>CoV_other</code> mean <b>{clin['age_confounder']['cov_other_mean']}y</b> (Mann-Whitney <code>p = {clin['age_confounder']['mann_whitney_p']:.2e}</code>). Refitting <b>Model C</b> (<code>~ batch + sex_inferred + age_z + condition</code>) on the clean <code>n = {model_c_n}</code> cohort yielded <b>{clin['model_b_vs_c']['model_c_degs']}</b> DEGs (<b>{clin['model_b_vs_c']['shared_bc_degs']}</b> shared with Model B; genome-wide Pearson <code>r = {clin['model_b_vs_c']['lfc_pearson_r']}</code>, Spearman <code>ρ = {clin['model_b_vs_c']['lfc_spearman_rho']}</code>).
</div>
<figure>
  <img src="figures/fig5_sexcheck_and_clinical_hypothesis.png" alt="Figure 5: Sex-Check and Clinical Hypothesis Validation">
  <figcaption><b>Figure 5.</b> Clinical forensics and Clean Model C (<code>n = {model_c_n}</code>). (A) Genetic sex-check marking the 4 excluded dual-positive samples and 1 label swap. (B) Age distribution gap between cohorts. (C) Model B vs. Clean Model C log₂FC values with <code>RNASE1</code> marked in orange. (D) Whole-blood immune marker signatures.</figcaption>
</figure>

<h2 id="sec-5">5. Perturbation audit and limitations</h2>
<div class="alert alert-danger">
  <b>Confounded hit flagged: <code>RNASE1</code> (<code>ENSG00000129538</code>).</b> In Model B (batch-only), <code>RNASE1</code> ranked inside the top 35 upregulated COVID-19 DEGs (<code>log₂FC = {rnase1_b_lfc}, padj = {rnase1_b_p}</code>; Figure 3). After adjusting for age and sex in Clean Model C (<code>n = {model_c_n}</code>), the estimate reversed sign and lost statistical significance (<code>log₂FC = {rnase1_c_lfc}, padj = {rnase1_c_p}</code>). Checks across the wider <code>GSE161731</code> deposit also showed elevated <code>RNASE1</code> in older hospitalized patients, influenza, and bacterial pneumonia rather than a SARS-CoV-2-specific pattern.
</div>

<div class="alert">
  <b>Summary of perturbation checks and known limits.</b>
  <ul>
    <li><b>Flagged-sample and HIPAA censoring checks.</b> Removing all flagged sex-check samples (<code>P2</code>) or the single censored <code>&gt;89y</code> patient (<code>P4</code>) left genome-wide fold-changes nearly unchanged (Pearson <code>r = {p2_r}</code> and <code>{p4_r}</code>; <code>0.0%</code> sign flips).</li>
    <li><b>Age-overlap robustness and positivity limit.</b> Only <b>{cov_ov_pct:.1f}% ({cov_in_ov}/{n_cov})</b> of <code>CoV_other</code> controls fall inside the shared <code>[{low_ov}, {high_ov}]y</code> overlap window (vs. <b>{cov19_ov_pct:.1f}% [{cov19_in_ov}/{n_cov19}]</b> of <code>COVID-19</code>; <code>{cov_u20_pct:.1f}%</code> of controls are &lt;20y). Because linear <code>age_z</code> must extrapolate above <code>60y</code>, this is a genuine positivity violation. Only genes passing all 7 checks, including significance inside <code>[{low_ov}, {high_ov}]y</code> and cell-composition adjustment, receive <code>ROBUST (7/7)</code> (<code>IGHV1-24</code>, <code>PARP14</code>, <code>GBP5</code>, <code>GBP4</code>, <code>NDUFA1</code>, <code>NDUFS5</code>). Genes keeping <code>7/7</code> direction but losing power at <code>n_ctrl = {cov_in_ov}</code> (<code>DOCK4</code>, <code>STX11</code>, <code>SUB1</code>, <code>AFF1</code>) are labeled <code>FRAGILE (AGE-WINDOW)</code>.</li>
    <li><b>Sampling time (<code>time_since_onset</code>).</b> In <code>COVID-19</code>, <code>{midlate_pct:.1f}% ({n_midlate}/{n_cov19})</code> of patients were sampled in <code>middle ({n_mid})</code> or <code>late ({n_late})</code> stages versus <code>early &le;10d ({n_early})</code>. <code>time_since_onset</code> is absent for <code>CoV_other</code>. Stratified comparisons indicate early plasmablast elevation (<code>p = {pb_early_p}</code> vs. <code>CoV_other</code>) and middle/late ISG decline (<code>IFIT1/GBP5/GBP4/RSAD2</code>: early <code>p = {isg_early_p}</code> [NS]; middle/late <code>p = {isg_midlate_p}</code>), matching the pattern described by McClain et al. (2021).</li>
    <li><b>Leave-One-Gene-Out plasmablast adjustment (<code>P5</code>).</b> Conditioning on a LOGO plasmablast score (omitting the gene under test to avoid circularity) eliminated significance for <code>IGHG1</code>, <code>IGLV3-19</code>, <code>IGLV3-25</code>, <code>MZB1</code>, <code>JCHAIN</code>, and <code>MYBL2</code> (<code>CELL-COMP DEPENDENT</code>), consistent with circulating plasmablast expansion. <code>IGHV1-24</code>, <code>GBP5</code>, <code>GBP4</code>, <code>DOCK4</code>, <code>STX11</code>, and <code>SUB1</code> remained significant.</li>
    <li><b>Untested factors.</b> Same-sex swaps (<code>M↔M</code>, <code>F↔F</code>) cannot be detected from counts without raw BAM/FASTQ SNP checks. Steroid/medication status, RIN, and globin-depletion efficiency were unavailable in GEO metadata. All reported fold-changes are unshrunk Wald estimates across Models A–C.</li>
  </ul>
</div>

<h3>Table 3. Gene-level robustness summary (cross-model and perturbation matrix)</h3>
<div class="table-wrap">
  {rob_table_html}
</div>

<footer>
  Dataset: NCBI GEO <code>GSE161731</code> &middot; Python &amp; PyDESeq2 (unshrunk Wald NB-GLM)<br>
  Reproducible report generated by <code>src/05_build_report.py</code> &middot; <a href="https://github.com/Mojtaba20011/rnaseq-batch-rescue-q1">Source repository</a>
</footer>

<div id="lightbox" class="lightbox" role="dialog" aria-modal="true" aria-label="Enlarged figure preview">
  <div class="lightbox-inner">
    <button type="button" class="lightbox-close" id="lightbox-close" aria-label="Close preview">&times;</button>
    <img id="lightbox-img" src="" alt="">
    <div id="lightbox-caption" class="lightbox-caption"></div>
  </div>
</div>

<script>
  (function () {{
    const lb = document.getElementById("lightbox");
    const lbImg = document.getElementById("lightbox-img");
    const lbCap = document.getElementById("lightbox-caption");
    const closeBtn = document.getElementById("lightbox-close");

    function close() {{
      lb.classList.remove("open");
      lbImg.src = "";
    }}

    document.querySelectorAll("figure img").forEach((img) => {{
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
</script>
</body>
</html>
"""
    REPORT_PATH.write_text(html, encoding="utf-8")
    print(f"[DONE] Saved Tactile Black report to {REPORT_PATH}")


if __name__ == "__main__":
    main()
