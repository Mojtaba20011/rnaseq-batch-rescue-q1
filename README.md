# RNA-seq Batch-Effect Rescue & Audited Clinical Hypothesis Pipeline

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![PyDESeq2](https://img.shields.io/badge/Stats-PyDESeq2%20%7C%20Wald%20NB--GLM-0072B2)
![Self-Audited](https://img.shields.io/badge/QA-Reviewer%20%232%20Self--Audited-009E73)
![Hardware](https://img.shields.io/badge/Compute-Laptop--Friendly%20(No%20HPC)-E69F00)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

An end-to-end, reproducible, and **counterfactually self-audited** bulk RNA-seq differential expression pipeline that diagnoses technical batch effects, removes longitudinal pseudoreplication and failed-sequencing libraries, flags and excludes suspected cross-contaminated samples, controls for clinical confounders, separates cell-composition shifts from cell-intrinsic expression using non-circular Leave-One-Gene-Out (LOGO) models, and exports **Q1 journal-ready multi-panel figures** (*Nature/Cell* aesthetic standards) — designed to run locally on standard laptop hardware without HPC.

---

## The "10% Biological Insight" — Pitfalls Caught

Most automated RNA-seq scripts blindly run a naive `~ condition` differential expression model. On real clinical cohorts, five layered pitfalls routinely corrupt biological conclusions:

1. **Pseudoreplication & Failed-Library PCA Hijacking:** Longitudinal repeat blood draws from the same patient artificially shrink variance (`41` duplicate draws removed: `138 → 97` unique subjects), while `2` failed-sequencing `Batch_2` runs (`434741` with `1.63M` reads [`3.2%` of median] and `434482` with `11,320` detected genes [`54.2%` of median] — 100% matching McClain et al.'s official post-QC exclusions in `GSE161731_key.csv.gz`) hijack PCA axes if left unfiltered (`97 → 95` QC-passed unique patients: `46` COVID-19, `49` CoV_other).
2. **Technical Batch Masking & Leakage:** Unmodeled sequencing batches inflate residual dispersion (`Model A: ~ condition` vs. `Model B: ~ batch + condition`), masking **`184` genuine DEGs** (`169` newly crossing `padj < 0.05`, e.g., `SEMA6D`) and leaking **`55` batch-inflated hits** (`35` losing `padj < 0.05`, led by `SLC1A7`: `padj = 0.0011 → 0.103`), delivering a **`+22.3%` net sensitivity rescue** (`578 → 707` DEGs).
3. **Sample Cross-Contamination & Sex Swaps:** Genetic sex-check (`XIST` vs. `RPS4Y1/KDM5D/DDX3Y`) exposed **`4` dual-positive samples suspected of physical plate cross-contamination** (`434740`, `434766`, `434794`, `434777` in `Batch_1` block `4347xx` — excluded prior to clean Model C, `n = 91`) plus `1` clinical label swap (`DU18-02S0011675`: `2,042` `XIST` reads, `0` Y-chr reads) and `13` missing sex labels.
4. **Clinical Age Confounding & Artifact Detection (`RNASE1`):** A **25-year age gap** separated `COVID-19` (mean `45.1y`, median `34y`) from `CoV_other` (mean `20.2y`, median `18y`, Duke undergraduate cohort `Pro00082317`; Mann-Whitney `p = 2.86e-15`). Fitting clean **Model C (`~ batch + sex_inferred + age_z + condition`, `n = 91`)** proved that top-35 Model B hit **`RNASE1`** (`log₂FC = +3.01, padj = 1.30e-09`) is an **age/severity-confounded artifact** whose effect reverses sign and collapses (`log₂FC = -0.45, padj = 0.622`).
5. **Non-Circular Cell-Composition vs. Cell-Intrinsic Separation:** Leave-One-Gene-Out (LOGO) plasmablast adjustment separated cell-proportion expansion (`IGHG1`, `IGLV3-19`, `IGLV3-25`, `MZB1`, `JCHAIN`, `MYBL2` → `CELL_COMP_DEPENDENT`) from true **`7/7` `ROBUST`** markers (`IGHV1-24`, `PARP14`, `GBP5`, `GBP4`, `NDUFA1`, `NDUFS5`).

---

## Pipeline Architecture

```mermaid
flowchart LR
    Z["00_fastq_to_counts.sh\nfastp + Salmon + MultiQC\n(Optional Upstream)"] -.-> A["GEO Count Matrix\n+ Official Post-QC Key"]
    A --> B["01_fetch_and_audit.py\nPseudorep, Library QC (n=95)\n& Batch Balance"]
    B --> C["02_qc_and_pca.py\nLibrary Audit & Clean PCA"]
    C --> D["03_deseq2_comparison.py\nModel A (578) vs. Model B (707)\nUnshrunk Wald NB-GLM"]
    D --> E["04_pathway_enrichment.py\nGSEA (1,000 Perms) & Expressed-BG ORA"]
    E --> E2["04b_clinical_hypothesis_and_sexcheck.py\nExclude 4 Contaminations (n=91)\nClean Model C & RNASE1 Check"]
    E2 --> F["05_build_report.py\nQ1 Figures & Audited HTML Report"]
```

---

## Executed Results Summary (`GSE161731`)

Executed end-to-end on real public human whole-blood bulk RNA-seq (**NCBI GEO: `GSE161731`**, McClain et al., *Nature Communications* 2021, *"Dysregulated transcriptional responses to SARS-CoV-2 in the periphery"*, DOI: `10.1038/s41467-021-21289-y`, PMID: `33597532`, PMCID: `PMC7889643` — `COVID-19` vs. `Seasonal CoV / CoV_other`):

- **Raw matrix & provenance audited:** `60,675` Ensembl genes × `201` raw integer count columns (`PAXgene` whole blood + `NuGEN AnyDeplete Globin` + `STAR v2.7.1a` on `GRCh38`; `198` matched to `counts_key.csv.gz`; `3` cross-batch healthy bridging replicates excluded).
- **Pseudoreplication & failed-library QC fixed:** Removed **`41`** longitudinal duplicate blood draws (`138 → 97` unique subjects) and **`2`** failed-sequencing runs (`434741` at `1.63M` reads; `434482` at `11,320` detected genes — 100% concordant with author post-QC `GSE161731_key.csv.gz`), retaining **`95` QC-passed unique patients** (`46` COVID-19, `49` CoV_other — matching the exact published paper cohort counts).
- **Balanced non-confounded batch design (`n = 95`):** `Batch_1` (`34` COVID-19 / `40` CoV_other) & `Batch_2` (`12` COVID-19 / `9` CoV_other); Fisher's exact test `OR = 0.6375, p = 0.4600`.
- **Differential Expression (`23,247` filtered genes, unshrunk Wald NB-GLM, `padj < 0.05`, `|log₂FC| ≥ 1.0`):**
  - **Model A (Naive `~ condition`, `n = 95`):** **`578`** DEGs (`332` Up, `246` Down)
  - **Model B (Batch-Rescued `~ batch + condition`, `n = 95`):** **`707`** DEGs (`380` Up, `327` Down) — `523` shared | **`55` naive-only pruned** (`35` losing `padj < 0.05`, e.g., `SLC1A7`) | **`184` masked DEGs recovered** (`169` newly crossing `padj < 0.05`, e.g., `SEMA6D`) | Jaccard = **`0.6864`**
  - **Model C (Clean Clinical `~ batch + sex_inferred + age_z + condition`, `n = 91` after excluding `4` suspected cross-contaminations):** **`582`** DEGs (**`211`** shared with Model B; genome-wide Pearson `r = 0.7522`, Spearman `ρ = 0.6978`).
- **Sample-Swap & Contamination Audit (`Stage 04b`):** Audited `82` reported sex labels, imputed `13` missing labels, corrected `1` label swap (`DU18-02S0011675`), and **excluded `4` dual-positive suspected cross-contaminations** (`434740`, `434766`, `434794`, `434777`).
- **Counterfactual Self-Audit (`Top 35` Model B DEGs — 4-Tier Classification):**
  - **`RNASE1` flagged as `ARTIFACT_OR_CONFOUNDED`:** Model B `log₂FC = +3.01 (padj = 1.30e-09)` → Clean Model C `log₂FC = -0.45 (padj = 0.622)` (`1/7` direction stability).
  - **Strict `7/7` `ROBUST` core (`6/35`):** **`IGHV1-24`**, **`PARP14`**, **`GBP5`**, **`GBP4`**, **`NDUFA1`**, and **`NDUFS5`** pass 100% of perturbations including the `[20, 59]y` shared age window (`P3`) and Leave-One-Gene-Out plasmablast adjustment (`P5`).
  - **Narrow age-window `FRAGILE` (`10/35`):** **`DOCK4`**, **`STX11`**, **`SUB1`**, and **`AFF1`** survive clean Model C (`padj ≤ 1.77e-06`) and `P5` (`padj ≤ 0.0055`) with `7/7` direction consistency, but lose power inside the narrow `n_ctrl = 6` (`12.2%` [`6/49`]) `[20, 59]y` control age overlap.
  - **Stratified disease kinetics (`time_since_onset`):** `67.4%` (`31/46`) of `COVID-19` samples are `middle/late`; stratified testing confirms **early (`≤10d`, `n = 15`) plasmablast elevation** (`p = 8.36e-06` vs. `CoV_other`) alongside **middle/late ISG decline** (`early p = 0.41` [NS] vs. `middle/late p = 4.64e-08`).
- **Pathway Enrichment (`MSigDB Hallmark 2020`, `1,000` permutations, `19,844` ranked genes):** **`35`** significant pathways (`FDR < 0.05`; zero-permutation counts reported properly as `< 0.001`), led by *Myc Targets V1* (`NES = +3.04`), *E2F Targets* (`NES = +3.03`), *Oxidative Phosphorylation* (`NES = +2.97`), and *G2-M Checkpoint* (`NES = +2.43`), with muted *Interferon Gamma/Alpha Response* (`NES = -3.11 / -3.02`) and *IL-6/JAK/STAT3 Signaling* (`NES = -2.31`).
- **Interactive Audited Report:** Open [`results/report.html`](./results/report.html).

---

## Scope & Concordance with the Original Paper (McClain et al. 2021)

**Scope:** this repo is a *methodological re-analysis* of one contrast (`COVID-19` vs. `CoV_other`), **not** a replication of the paper. The paper compares COVID-19 against all groups (CoV, influenza, bacterial pneumonia, healthy), uses limma on log2-TMM data with repeated-measures handling, and adds CIBERSORTx deconvolution, severity analysis, 139-/23-gene diagnostic classifiers and external validation (`GSE150728`) — none of which are reproduced here. Paper DEG counts appear only in a Venn diagram (Fig 1B), so DEG totals are **not** numerically comparable.

**Directionally concordant (verified against `PMC7889643` text):**
- Cohort counts: `46` COVID-19 / `49` CoV_other.
- Interferon response is muted vs. seasonal CoV (Hallmark IFN-α/γ `NES ≈ -3.0`); `RSAD2`, `IFIT2`, `LAMP3` down in Model C (`padj < 1e-4`).
- Immunoglobulin up-regulation (`IGHG1`, `IGHV2-5`, `IGLV3-19`, `IGLV3-25`; Model C `padj < 0.001`) and early plasmablast elevation (`≤10d`, `p = 8.36e-06`).
- Muted IL-6/JAK/STAT3 signaling (`NES = -2.31`).

**Not reproduced / weaker than the paper:**
- Thrombosis genes: `KLKB1` / `F12` are significant in Model B but **not** after age adjustment (Model C); `SERPINE1` / `PROS1` NS; Hallmark *Coagulation* NS (`FDR = 0.90`). The paper describes this as a subset of early cases, which a whole-group Wald test cannot detect.
- `CD79A/B`: weak (`CD79B` only in Model B, `padj = 0.04`).
- `IFI27`, `LY6E`, `OASL`, `IFI6` ("relatively over-expressed" in the paper) are **not** over-expressed here; the paper's metric is a ratio relative to other ISGs, so this is not a direct contradiction.

**Beyond the paper (exploratory, not independently validated):** batch-effect masking/leakage quantification (Model A vs. B), age confounding (≈25-year gap; `RNASE1` artifact), sex-check / suspected cross-contamination, quantitative library-QC gates, LOGO cell-composition separation, and early-vs-late ISG kinetics (`early n = 15`).

---

## Generated Key Figures (`results/figures/`)

All figures adhere to Q1 publication standards: **300 DPI PNG + vector SVG**, colorblind-safe palettes (**Okabe-Ito** / **Viridis**), clean sans-serif typography, non-overlapping gene labels (`adjustText`), and explicit sample-size (`n=`) annotations.

![Figure 1: QC and PCA Batch Diagnostics](results/figures/fig1_qc_pca_batch.png)
![Figure 2: Naive vs Rescued Volcano Plots](results/figures/fig2_naive_vs_rescued_volcano.png)
![Figure 3: Top 35 Batch-Rescued DEGs Heatmap](results/figures/fig3_top_degs_heatmap.png)
![Figure 4: GSEA Pathway Enrichment Dotplot](results/figures/fig4_pathway_enrichment_dotplot.png)
![Figure 5: Sex-Check, Contamination Exclusion & Clean Model C Validation](results/figures/fig5_sexcheck_and_clinical_hypothesis.png)

---

## Repository Structure

```text
rnaseq-batch-rescue-q1/
├── data/
│   ├── raw/                     # Verified GEO count matrix, counts_key & post-QC key.csv.gz
│   └── processed/               # Audited, QC-passed (n=95), integer count matrix & metadata
├── docs/
│   ├── STUDY_DESIGN.md          # Locked GSE161731 hypotheses, NB-GLM specs & limitations
│   └── PIPELINE_SPEC.md         # Modular script specs (00–05) & verification gates
├── results/
│   ├── audits/                  # Metadata forensics, LOGO perturbation matrix & Reviewer #2 critic
│   ├── figures/                 # Publication-ready PNG (300 DPI) + vector SVG figures (Fig 1–5)
│   ├── tables/                  # Model A/B/C DEG tables, sex-check audit, GSEA/ORA & JSON summaries
│   └── report.html              # Standalone audited HTML report with Section 5 Self-Audit
├── src/
│   ├── 00_fastq_to_counts.sh    # Optional upstream fastp + FastQC + Salmon + MultiQC template
│   ├── 01_fetch_and_audit.py    # GEO ingestion, pseudorep & failed-library QC (n=95), batch balance
│   ├── 02_qc_and_pca.py         # Library QC, clean PCA & variance explained (R²)
│   ├── 03_deseq2_comparison.py  # Model A (578) vs. Model B (707) unshrunk Wald NB-GLM
│   ├── 04_pathway_enrichment.py # Pre-ranked GSEA (1,000 perms) & expressed-background ORA
│   ├── 04b_clinical_hypothesis_and_sexcheck.py  # Sex-check, 4 contaminations cut, clean Model C (n=91)
│   └── 05_build_report.py       # Standalone HTML report generator
├── environment.yml              # Conda/Mamba environment
├── requirements.txt             # Pinned Python dependencies (==)
├── .gitignore
├── LICENSE
└── README.md
```

---

## Quickstart

### Option 1: Using `pip` (Windows / macOS / Linux)
```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1
# Linux / macOS:
source .venv/bin/activate

pip install -r requirements.txt

# Run stages 01 through 05 end-to-end:
python src/01_fetch_and_audit.py
python src/02_qc_and_pca.py
python src/03_deseq2_comparison.py
python src/04_pathway_enrichment.py
python src/04b_clinical_hypothesis_and_sexcheck.py
python src/05_build_report.py
```

### Option 2: Using `mamba` / `conda`
```bash
mamba env create -f environment.yml
mamba activate rnaseq-batch-rescue-q1
```

---

## Statistical & Reproducibility Standards

- **Integer Count & Provenance Integrity:** Raw `STAR v2.7.1a` integer counts verified byte-for-byte against NCBI GEO prior to Negative Binomial GLM fitting (never TPM/FPKM), cross-validated against author post-QC `GSE161731_key.csv.gz`.
- **Pre-Filtering & Library QC:** Failed libraries (`<5M` reads or `<12,000` raw detected genes) excluded prior to PCA/GLM; low-count genes removed (`count >= 10` in `>= 10` samples → `23,247` tested genes).
- **Multiple Testing & Effect Sizes:** Benjamini-Hochberg FDR control (`padj < 0.05`, `|log2FC| >= 1.0`) with **unshrunk Wald `log2FoldChange`** reported consistently across Models A, B, and C.
- **Non-Circular Contamination & Confounder Auditing:** Automatic `batch × condition` balance test, genetic sex-check exclusion of dual-positive cross-contaminants (`n = 91`), Leave-One-Gene-Out (LOGO) cell-composition testing, and strict `7/7` `ROBUST` classification (`RNASE1` artifact caught).
- **Pinned Reproducibility & Zero-HPC Execution:** Exact `==` version pins in `requirements.txt`; runs locally on standard laptops.

---

## Documentation & Audit Reports

- [Study Design & Statistical Methodology](docs/STUDY_DESIGN.md)
- [Pipeline Specification & Verification Gates](docs/PIPELINE_SPEC.md)
- [Standalone Audited HTML Report](results/report.html)
- [Reviewer #2 Self-Audit & Oral Defense Report](results/audits/03_reviewer2_critic/reviewer2_critic_report.md)

---

## About & Consulting

Built as part of a production-grade Bioinformatics Portfolio covering bulk RNA-seq, clinical variant auditing, phylogenetics/structural biology, and wet-lab sequence analysis.

Available for freelance **GEO/TCGA analysis**, **batch-effect & clinical confounder troubleshooting**, and **Q1 publication-ready figure generation**.
