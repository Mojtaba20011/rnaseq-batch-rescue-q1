# Pipeline Specification & Verification Gates (`GSE161731`)

This document specifies the implemented modular pipeline in `src/` (Stages `00` through `05`) together with its automated verification and self-audit gates.

---

## Module Overview

### `src/00_fastq_to_counts.sh` *(Optional Upstream HPC/Linux Stage)*
- **Purpose:** Production defensive Bash template (`set -euo pipefail`) converting raw paired-end `FASTQ` files to transcript/gene quantifications via `fastp` → `FastQC` → `salmon quant --validateMappings --gcBias --seqBias` → `MultiQC`.
- **Execution Mode:** Provided for upstream raw-read deployments; laptop runs start directly at Stage `01` using verified GEO `STAR v2.7.1a` integer gene counts.

### `src/01_fetch_and_audit.py`
- **Inputs:** NCBI GEO `GSE161731` raw count matrix (`GSE161731_counts.csv.gz`), raw sample key (`GSE161731_counts_key.csv.gz`), and official author post-QC key (`GSE161731_key.csv.gz`).
- **Responsibilities:** Verify non-negative integer counts (`60,675 × 201`), harmonize sample IDs (`198` matched; `3` healthy `_batch2` bridging replicates dropped), remove `41` longitudinal pseudoreplicates (`138 → 97` unique subjects in `COVID-19` vs. `CoV_other`), enforce quantitative Library Depth & Complexity QC (`raw_reads >= 5M`, `raw_detected_genes >= 12k` → excludes `434741` and `434482`, 100% concordant with `GSE161731_key.csv.gz` → **`95` QC-passed unique subjects**: `46` COVID-19, `49` CoV_other), audit `batch × condition` balance (Fisher exact `OR = 0.6375, p = 0.4600`), filter lowly expressed genes (`count >= 10` in `>= 10` samples → **`23,247` genes**), and map `19,908` Ensembl IDs to HGNC symbols.
- **Outputs:** `data/processed/counts_filtered.csv`, `data/processed/metadata_clean.csv`, `data/processed/ensembl_to_symbol.csv`, `results/tables/audit_summary.json`.

### `src/02_qc_and_pca.py`
- **Inputs:** Filtered counts (`23,247 × 95`) and cleaned metadata (`n = 95`).
- **Responsibilities:** Compute per-sample library sizes and detected gene counts, `log2(CPM+1)` PCA (PC1–PC5) on top 2,000 variable genes, and variance-explained (`R²`) diagnostics for `condition` (`PC2 R² = 0.385`) vs. `batch`.
- **Outputs:** `results/tables/qc_metrics.csv`, `results/figures/fig1_qc_pca_batch.png` (+ `.svg`).

### `src/03_deseq2_comparison.py`
- **Inputs:** Filtered counts, cleaned metadata, HGNC mapping.
- **Responsibilities:** Fit **Model A (Naive `~ condition`, `578` DEGs)** and **Model B (Batch-Rescued `~ batch + condition`, `707` DEGs)** using `PyDESeq2` unshrunk Wald NB-GLMs (`padj < 0.05`, `|log2FC| >= 1.0`), compute Jaccard overlap (`0.6864`), pruned (`55`; `35` losing `padj < 0.05`) and recovered (`184`; `169` newly crossing `padj < 0.05`) DEGs, and render Figures 2 & 3.
- **Outputs:** `deseq2_naive_results.csv`, `deseq2_rescued_results.csv`, `model_comparison_summary.csv`, `fig2_naive_vs_rescued_volcano.png/.svg`, `fig3_top_degs_heatmap.png/.svg`.

### `src/04b_clinical_hypothesis_and_sexcheck.py` *(Executed before Stage `04`)*
- **Inputs:** Filtered counts, cleaned metadata (`n = 95`), HGNC mapping, Model B results.
- **Responsibilities:**
  1. Perform genetic sex-check (`XIST` vs. `RPS4Y1/KDM5D/DDX3Y`), audit `82` reported labels, impute `13` missing sex labels, correct `1` single-direction label swap (`DU18-02S0011675`), and **exclude `4` dual-positive suspected cross-contamination samples** (`434740`, `434766`, `434794`, `434777`) → **`n = 91` clean cohort**.
  2. Audit clinical age confounding on the clean `n = 91` cohort (`Mann-Whitney p = 2.86e-15`; HIPAA `>89 → 90`; notes lack of age overlap / positivity violation in `[20, 59]y`).
  3. Fit clean **Model C (`~ batch + sex_inferred + age_z + condition`, `n = 91` → `582` DEGs, `211` shared with Model B)** using unshrunk Wald `PyDESeq2` NB-GLM, track key markers including the **`RNASE1` age/severity-confounded artifact** (`+3.01 → -0.45`), compute 4-gene whole-blood immune compartment signatures with `early` vs. `middle/late` stratification, and render Figure 5.
- **Outputs:** `sex_audit_results.csv`, `deseq2_clinical_modelC_results.csv`, `immune_signatures.csv`, `clinical_hypothesis_summary.json`, `fig5_sexcheck_and_clinical_hypothesis.png/.svg`.

### `src/04_pathway_enrichment.py` *(Executed after Stage `04b`)*
- **Inputs:** Model B DEG table (`deseq2_rescued_results.csv`, `n = 95`) and Clean Model C DEG table (`deseq2_clinical_modelC_results.csv`, `n = 91`).
- **Responsibilities:** Run pre-ranked GSEA (`gseapy.prerank`, `MSigDB_Hallmark_2020`, **`10,000` permutations**, `seed=42`, `19,844` unique symbol-ranked genes ranked by **signed Wald `stat`**) on both **Model B** (`35` pathways at `FDR < 0.05`) and **Clean Model C** (`32` pathways at `FDR < 0.05`; `26` conserved, NES Pearson `r = 0.7959`, Spearman `ρ = 0.7853`), generate direct B-vs-C comparison table + JSON summary, run expressed-background ORA (`gseapy.enrichr`, `19,844`-gene background), and render 2-panel Figure 4.
- **Outputs:** `gsea_rescued_results.csv`, `gsea_modelC_results.csv`, `gsea_modelB_vs_modelC_comparison.csv`, `gsea_summary.json`, `ora_rescued_results.csv`, `fig4_pathway_enrichment_dotplot.png/.svg`.

### `src/05_build_report.py`
- **Inputs:** All `results/tables/*`, `results/figures/*`, and `results/audits/*` artifacts.
- **Responsibilities:** Build standalone `results/report.html` with strictly filtered Top 15 DEGs (`padj < 0.05` & `|log2FC| >= 1.0`), Clean Model C vs. Model B GSEA table with properly floored permutation p-values (`< 0.0001` for `10,000` permutations), unshrunk LFC / Model B vs. Model C role rationale, positivity violation framing, and Section 5 Self-Audit (`RNASE1` artifact callout, Leave-One-Gene-Out `P5` deconvolution, and 4-tier gene robustness badges).
- **Outputs:** `results/report.html`.

---

## Verification & Self-Audit Gates

| Stage | Mandatory Gate Verified |
|---|---|
| `01_fetch_and_audit.py` | SHA-256 verified raw integer counts, `41` pseudoreplicates + `2` failed-QC runs (`434741`, `434482`) removed (`n = 95`), `batch × condition` non-confounded (`p = 0.4600`) |
| `02_qc_and_pca.py` | Uncrushed PCA (`PC2 Condition R² = 0.385`); Figure 1 rendered at 300 DPI + SVG |
| `03_deseq2_comparison.py` | Models A & B converge cleanly (`578` vs. `707` DEGs, `+184` rescued, `523` shared); Figures 2–3 rendered at 300 DPI + SVG |
| `04b_clinical_hypothesis_and_sexcheck.py` | `4` dual-positive suspected cross-contaminations excluded (`n = 91`), `RNASE1` artifact tracked (`+3.01 → -0.45`), Figure 5 panels & title 100% consistent |
| `04_pathway_enrichment.py` | `19,844` ranked genes tested (`10,000` permutations, signed Wald `stat`) on both Model B (`35` sig) and Clean Model C (`32` sig; `26` conserved, NES `r = 0.7959`); expressed-background ORA; 2-panel Figure 4 rendered at 300 DPI + SVG |
| `05_build_report.py` | Strictly filtered Top 15 DEGs (`0` `not_sig` rows), `< 0.0001` permutation floors, Clean Model C GSEA table, positivity violation note, 4-tier LOGO robustness badges embedded |
| **Unified Runner & CI** | `run_pipeline.py` (`01→02→03→04b→04→05`), `Makefile`, `.github/workflows/ci.yml`, `.github/workflows/pages.yml` |
| **Post-Run Audit Skills (Run LAST)** | `bio-metadata-forensics`, `bio-hypothesis-auditor`, and `bio-reviewer2-critic` pass with **`BLOCKER = 0`**, **`MAJOR = 0`** |
