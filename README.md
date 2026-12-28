# RNA-seq Batch-Effect Rescue & Audited Clinical Hypothesis Pipeline

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![PyDESeq2](https://img.shields.io/badge/Stats-PyDESeq2%20%7C%20Wald%20NB--GLM-0072B2)
![Self-Audited](https://img.shields.io/badge/QA-Reviewer%20%232%20Self--Audited-009E73)
![Live Report](https://img.shields.io/badge/Report-GitHub%20Pages%20Live-228B22?logo=githubpages&logoColor=white)
![Hardware](https://img.shields.io/badge/Compute-Laptop--Friendly%20(~18m%20CPU)-E69F00)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

An end-to-end, reproducible, and **counterfactually self-audited** bulk RNA-seq differential expression pipeline that diagnoses technical batch effects, removes longitudinal pseudoreplication and failed-sequencing libraries, flags and excludes suspected cross-contaminated samples, controls for clinical confounders, separates cell-composition shifts from cell-intrinsic expression using non-circular Leave-One-Gene-Out (LOGO) models, validates pathway enrichment on the **cleaned Model C cohort (`10,000` permutations)**, and exports **Q1 journal-ready multi-panel figures** (*Nature/Cell* aesthetic standards) — designed to run locally on standard laptop hardware without HPC.

> **Interactive Report:** [View Live HTML Report (GitHub Pages)](https://mojtaba20011.github.io/rnaseq-batch-rescue-q1/) · Local file: [`results/report.html`](./results/report.html)

---

## The "10% Biological Insight" — Pitfalls Caught

Most automated RNA-seq scripts blindly run a naive `~ condition` differential expression model. On real clinical cohorts, five layered pitfalls routinely corrupt biological conclusions:

1. **Pseudoreplication & Failed-Library PCA Hijacking:** Longitudinal repeat blood draws from the same patient artificially shrink variance (`41` duplicate draws removed: `138 → 97` unique subjects), while `2` failed-sequencing `Batch_2` runs (`434741` with `1.63M` reads [`3.2%` of median] and `434482` with `11,320` detected genes [`54.2%` of median] — 100% matching McClain et al.'s official post-QC exclusions in `GSE161731_key.csv.gz`) hijack PCA axes if left unfiltered (`97 → 95` QC-passed unique patients: `46` COVID-19, `49` CoV_other).
2. **Technical Batch Masking & Leakage:** Unmodeled sequencing batches inflate residual dispersion (`Model A: ~ condition` vs. `Model B: ~ batch + condition`), masking **`184` genuine DEGs** (`169` newly crossing `padj < 0.05`, e.g., `SEMA6D`) and leaking **`55` batch-inflated hits** (`35` losing `padj < 0.05`, led by `SLC1A7`: `padj = 0.0011 → 0.103`), delivering a **`+22.3%` net sensitivity rescue** (`578 → 707` DEGs).
3. **Sample Cross-Contamination & Sex Swaps:** Genetic sex-check (`XIST` vs. `RPS4Y1/KDM5D/DDX3Y`) exposed **`4` dual-positive samples suspected of physical plate cross-contamination** (`434740`, `434766`, `434794`, `434777` in `Batch_1` block `4347xx` — excluded prior to clean Model C, `n = 91`) plus `1` clinical label swap (`DU18-02S0011675`: `2,042` `XIST` reads, `0` Y-chr reads) and `13` missing sex labels.
4. **Clinical Age Confounding & Artifact Detection (`RNASE1`):** A **25-year age gap** separated `COVID-19` (mean `45.1y`, median `34y`) from `CoV_other` (mean `20.2y`, median `18y`, Duke undergraduate cohort `Pro00082317`; Mann-Whitney `p = 2.86e-15`). Fitting clean **Model C (`~ batch + sex_inferred + age_z + condition`, `n = 91`)** proved that top-35 Model B hit **`RNASE1`** (`log₂FC = +3.01, padj = 1.30e-09`) is an **age/severity-confounded artifact** whose effect reverses sign and collapses (`log₂FC = -0.45, padj = 0.622`).
5. **Non-Circular Cell-Composition vs. Cell-Intrinsic Separation:** Leave-One-Gene-Out (LOGO) plasmablast adjustment separated cell-proportion expansion (`IGHG1`, `IGLV3-19`, `IGLV3-25`, `MZB1`, `JCHAIN`, `MYBL2` → `CELL_COMP_DEPENDENT`) from true **`7/7` `ROBUST`** markers (`IGHV1-24`, `PARP14`, `GBP5`, `GBP4`, `NDUFA1`, `NDUFS5`).

![Hero Figure: Sex-Check, Contamination Exclusion & Clean Model C Validation](results/figures/fig5_sexcheck_and_clinical_hypothesis.png)
*Figure 5 (Hero Overview): Genetic sex-check exposes 4 dual-positive suspected cross-contaminations and 1 label swap (`n = 91` clean cohort), reveals the 25-year clinical age gap (`p = 2.86e-15`), proves `RNASE1` collapses in Clean Model C (`+3.01 → -0.45`), and quantifies whole-blood immune compartment shifts.*

---

## Pipeline Architecture

```mermaid
flowchart LR
    Z["00_fastq_to_counts.sh\nfastp + Salmon + MultiQC\n(Optional Upstream)"] -.-> A["GEO Count Matrix\n+ Official Post-QC Key"]
    A --> B["01_fetch_and_audit.py\nPseudorep, Library QC (n=95)\n& Batch Balance"]
    B --> C["02_qc_and_pca.py\nLibrary Audit & Clean PCA"]
    C --> D["03_deseq2_comparison.py\nModel A (578) vs. Model B (707)\nUnshrunk Wald NB-GLM"]
    D --> E1["04b_clinical_hypothesis_and_sexcheck.py\nExclude 4 Contaminations (n=91)\nClean Model C & RNASE1 Check"]
    E1 --> E2["04_pathway_enrichment.py\n10k-Perm GSEA (Model B & Clean C)\n+ Expressed-BG ORA"]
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
  - **Model B (Batch-Rescued `~ batch + condition`, `n = 95` — batch-audit baseline & Figure 3 anchor):** **`707`** DEGs (`380` Up, `327` Down) — `523` shared | **`55` naive-only pruned** (`35` losing `padj < 0.05`, e.g., `SLC1A7`) | **`184` masked DEGs recovered** (`169` newly crossing `padj < 0.05`, e.g., `SEMA6D`) | Jaccard = **`0.6864`**
  - **Model C (Clean Clinical `~ batch + sex_inferred + age_z + condition`, `n = 91` — primary reference for biological inference):** **`582`** DEGs (**`211`** shared with Model B; genome-wide Pearson `r = 0.7522`, Spearman `ρ = 0.6978`).
  - *Why unshrunk Wald `log₂FC`?* Used consistently across nested Models A, B, and C for direct, prior-free effect-size comparability; low-count variance is controlled by pre-filtering (`count ≥ 10` in `≥ 10` samples), Cook's distance refitting (`refit_cooks=True`), and ranking GSEA by the signed **Wald statistic (`stat`)**.
- **Sample-Swap & Contamination Audit (`Stage 04b`):** Audited `82` reported sex labels, imputed `13` missing labels, corrected `1` label swap (`DU18-02S0011675`), and **excluded `4` dual-positive suspected cross-contaminations** (`434740`, `434766`, `434794`, `434777`).
- **Counterfactual Self-Audit (`Top 35` Model B DEGs — 4-Tier Classification):**
  - **`RNASE1` flagged as `ARTIFACT_OR_CONFOUNDED`:** Model B `log₂FC = +3.01 (padj = 1.30e-09)` → Clean Model C `log₂FC = -0.45 (padj = 0.622)` (`1/7` direction stability).
  - **Strict `7/7` `ROBUST` core (`6/35`):** **`IGHV1-24`**, **`PARP14`**, **`GBP5`**, **`GBP4`**, **`NDUFA1`**, and **`NDUFS5`** pass 100% of perturbations including the `[20, 59]y` shared age window (`P3`) and Leave-One-Gene-Out plasmablast adjustment (`P5`).
  - **Narrow age-window `FRAGILE` (`10/35`) & Positivity Violation:** **`DOCK4`**, **`STX11`**, **`SUB1`**, and **`AFF1`** survive clean Model C (`padj ≤ 1.77e-06`) and `P5` (`padj ≤ 0.0055`) with `7/7` direction consistency, but lose support inside the `[20, 59]y` overlap (`n_ctrl = 6`, `12.2%` [`6/49`] of `CoV_other`). Because this is a genuine **lack of age overlap (positivity violation)** requiring linear `age_z` extrapolation beyond `60y`, non-overlap sensitivity testing (`P3`) is essential.
  - **Stratified disease kinetics (`time_since_onset`):** `67.4%` (`31/46`) of `COVID-19` samples are `middle/late`; stratified testing confirms **early (`≤10d`, `n = 15`) plasmablast elevation** (`p = 8.36e-06` vs. `CoV_other`) alongside **middle/late ISG decline** (`early p = 0.41` [NS] vs. `middle/late p = 4.64e-08`).
- **Pathway Enrichment (`MSigDB Hallmark 2020`, `10,000` permutations, ranked by signed Wald `stat`, `19,844` ranked genes):**
  - **Clean Model C (`n = 91`):** **`32`** significant pathways (`FDR < 0.05`; zero-permutation counts reported properly as `< 0.0001`), led by *Myc Targets V1* (`NES = +3.28`), *E2F Targets* (`NES = +3.27`), *Myc Targets V2* (`NES = +2.56`), *G2-M Checkpoint* (`NES = +2.54`), and *Oxidative Phosphorylation* (`NES = +2.32`), alongside muted *Interferon Alpha/Gamma Response* (`NES = -3.54 / -3.50`) and *IL-6/JAK/STAT3 Signaling* (`NES = -2.80`).
  - **Model B (`n = 95`) vs. Clean Model C (`n = 91`) Concordance:** **`35`** sig in Model B, **`32`** sig in Model C, **`26` conserved significant**, **`40/50` (`80.0%`)** direction match, NES **Pearson `r = 0.7959`**, **Spearman `ρ = 0.7853`**.
- **Interactive Audited Report:** [Open Live GitHub Pages Report](https://mojtaba20011.github.io/rnaseq-batch-rescue-q1/) (or local [`results/report.html`](./results/report.html)).

---

## Scope & Concordance with the Original Paper (McClain et al. 2021)

**Scope:** this repo is a *methodological re-analysis* of one contrast (`COVID-19` vs. `CoV_other`), **not** a replication of the paper. The paper compares COVID-19 against all groups (CoV, influenza, bacterial pneumonia, healthy), uses limma on log2-TMM data with repeated-measures handling, and adds CIBERSORTx deconvolution, severity analysis, 139-/23-gene diagnostic classifiers and external validation (`GSE150728`) — none of which are reproduced here. Paper DEG counts appear only in a Venn diagram (Fig 1B), so DEG totals are **not** numerically comparable.

**Directionally concordant (verified against `PMC7889643` text):**
- Cohort counts: `46` COVID-19 / `49` CoV_other.
- Interferon response is muted vs. seasonal CoV (Clean Model C Hallmark IFN-α/γ `NES ≈ -3.5`); `RSAD2`, `IFIT2`, `LAMP3` down in Model C (`padj < 1e-4`).
- Immunoglobulin up-regulation (`IGHG1`, `IGHV2-5`, `IGLV3-19`, `IGLV3-25`; Model C `padj < 0.001`) and early plasmablast elevation (`≤10d`, `p = 8.36e-06`).
- Muted IL-6/JAK/STAT3 signaling (Clean Model C `NES = -2.80`; Model B `NES = -2.35`).

**Not reproduced / weaker than the paper:**
- Thrombosis genes: `KLKB1` / `F12` are significant in Model B but **not** after age adjustment (Model C); `SERPINE1` / `PROS1` NS. In Hallmark GSEA, *Coagulation* is NS in Model B (`FDR = 0.90`) and flips negative in Clean Model C (`NES = -1.80, FDR = 0.0011`) — reflecting whole-group differences rather than the paper's early-subset thrombosis signal.
- `CD79A/B`: weak (`CD79B` only in Model B, `padj = 0.04`).
- `IFI27`, `LY6E`, `OASL`, `IFI6` ("relatively over-expressed" in the paper) are **not** over-expressed here; the paper's metric is a ratio relative to other ISGs, so this is not a direct contradiction.

**Beyond the paper (exploratory, not independently validated):** batch-effect masking/leakage quantification (Model A vs. B), age confounding (≈25-year gap; positivity violation; `RNASE1` artifact), sex-check / suspected cross-contamination, quantitative library-QC gates, LOGO cell-composition separation, Clean Model C GSEA validation (`10,000` perms), and early-vs-late ISG kinetics (`early n = 15`).

---

## Generated Key Figures (`results/figures/`)

All figures adhere to Q1 publication standards: **300 DPI PNG + vector SVG**, colorblind-safe palettes (**Okabe-Ito** / **Viridis**), clean sans-serif typography, non-overlapping gene labels (`adjustText`), and explicit sample-size (`n=`) annotations.

![Figure 1: QC and PCA Batch Diagnostics](results/figures/fig1_qc_pca_batch.png)
*Figure 1 — QC & PCA Batch Diagnostics (`n = 95`): After removing 41 longitudinal repeats and 2 failed libraries, PCA reveals clean biological separation along PC2 (`Condition R² = 0.385`) on a balanced batch design (`Fisher OR = 0.6375, p = 0.4600`).*

![Figure 2: Naive vs Rescued Volcano Plots](results/figures/fig2_naive_vs_rescued_volcano.png)
*Figure 2 — Model A vs. Model B Volcano Plots (`n = 95`): Adjusting for sequencing batch shrinks residual dispersion to recover `184` masked DEGs (`+22.3%` net sensitivity rescue: `578 → 707` DEGs) while pruning `55` batch-inflated hits.*

![Figure 3: Top 35 Batch-Rescued DEGs Heatmap](results/figures/fig3_top_degs_heatmap.png)
*Figure 3 — Top 35 Model B DEGs Heatmap (`n = 95`): Anchored on the batch-rescued pipeline output to audit candidate markers across conditions and batches — directly spotlighting `RNASE1` before Model C falsified it as age-confounded.*

![Figure 4: Clean Model C GSEA Dotplot and Model B vs C Concordance](results/figures/fig4_pathway_enrichment_dotplot.png)
*Figure 4 — Clean Model C Hallmark GSEA & Concordance (`10,000` perms, signed Wald `stat`): Panel A highlights `32` significant pathways in Clean Model C (`n = 91`); Panel B confirms strong concordance with Model B (`26` conserved pathways, Pearson `r = 0.796`, `80.0%` direction match).*

![Figure 5: Sex-Check, Contamination Exclusion & Clean Model C Validation](results/figures/fig5_sexcheck_and_clinical_hypothesis.png)
*Figure 5 — Clinical Forensics & Clean Model C (`n = 91`): Integrates genetic sex-check (`4` suspected cross-contaminations excluded, `1` swap fixed), the 25-year age confounder, `RNASE1` collapse in Model C, and whole-blood immune signatures.*

---

## Repository Structure

```text
rnaseq-batch-rescue-q1/
├── .github/workflows/
│   ├── ci.yml                   # Syntax (py_compile) & artifact integrity checks
│   └── pages.yml                # Auto-deploy results/report.html to GitHub Pages
├── data/
│   ├── raw/                     # .gitignored; auto-downloaded & verified from NCBI GEO
│   └── processed/               # Audited, QC-passed (n=95), integer count matrix & metadata
├── docs/
│   ├── STUDY_DESIGN.md          # Locked GSE161731 hypotheses, NB-GLM specs & limitations
│   └── PIPELINE_SPEC.md         # Modular script specs (00–05) & verification gates
├── results/
│   ├── audits/                  # Metadata forensics, LOGO perturbation matrix & Reviewer #2 critic
│   ├── figures/                 # Publication-ready PNG (300 DPI) + vector SVG figures (Fig 1–5)
│   ├── tables/                  # Model A/B/C DEGs, GSEA Model B/C + comparison, sex audit & JSONs
│   └── report.html              # Standalone audited HTML report (live via GitHub Pages)
├── src/
│   ├── 00_fastq_to_counts.sh    # Optional upstream fastp + FastQC + Salmon + MultiQC template
│   ├── 01_fetch_and_audit.py    # GEO ingestion, pseudorep & library QC (n=95), batch balance
│   ├── 02_qc_and_pca.py         # Library QC, clean PCA & variance explained (R²)
│   ├── 03_deseq2_comparison.py  # Model A (578) vs. Model B (707) unshrunk Wald NB-GLM
│   ├── 04b_clinical_hypothesis_and_sexcheck.py  # Sex-check, 4 contaminations cut, clean Model C (n=91)
│   ├── 04_pathway_enrichment.py # 10k-perm GSEA (Model B & Clean C) + expressed-BG ORA
│   └── 05_build_report.py       # Standalone HTML report generator
├── Makefile                     # Standard make targets (all, quick, pathway, report, check)
├── run_pipeline.py              # Cross-platform single-command pipeline runner (01→02→03→04b→04→05)
├── environment.yml              # Conda/Mamba environment
├── requirements.txt             # Pinned Python dependencies (==)
├── .gitignore
├── LICENSE
└── README.md
```

---

## Quickstart

> **Raw data & compute notes:** Raw compressed count files (`data/raw/*.gz`) are `.gitignore`d and **automatically downloaded and verified against NCBI GEO** by `01_fetch_and_audit.py` on first run (cached locally afterward). End-to-end single-threaded CPU execution measured on a standard laptop took **`18.1 min`** (`1,084s`: Stage `01` `6s`, Stage `02` `8s`, Stage `03` `6.9 min`, Stage `04b` `5.2 min`, Stage `04` `5.8 min`, Stage `05` `2s`) with no GPU or HPC required. For starting from raw paired-end `FASTQ` files on Linux/HPC, see the optional upstream template [`src/00_fastq_to_counts.sh`](src/00_fastq_to_counts.sh).

### Option 1: Using `pip` (Windows / macOS / Linux)
```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1
# Linux / macOS:
source .venv/bin/activate

pip install -r requirements.txt

# Run the entire pipeline (01 → 02 → 03 → 04b → 04 → 05) in one command:
python run_pipeline.py

# Or with GNU Make (Linux / macOS):
make all
```

### Option 2: Using `mamba` / `conda`
```bash
mamba env create -f environment.yml
mamba activate rnaseq-batch-rescue-q1
python run_pipeline.py
```

---

## Statistical & Reproducibility Standards

- **Integer Count & Provenance Integrity:** Raw `STAR v2.7.1a` integer counts verified byte-for-byte against NCBI GEO prior to Negative Binomial GLM fitting (never TPM/FPKM), cross-validated against author post-QC `GSE161731_key.csv.gz`.
- **Pre-Filtering & Library QC:** Failed libraries (`<5M` reads or `<12,000` raw detected genes) excluded prior to PCA/GLM; low-count genes removed (`count >= 10` in `>= 10` samples → `23,247` tested genes).
- **Multiple Testing, Effect Sizes & GSEA Rigor:** Benjamini-Hochberg FDR control (`padj < 0.05`, `|log2FC| >= 1.0`) with **unshrunk Wald `log2FoldChange`** for nested model comparability; pre-ranked GSEA run on both Model B and Clean Model C using **signed Wald `stat`** and **`10,000` permutations** (zero-permutation floor `< 0.0001`).
- **Non-Circular Contamination & Confounder Auditing:** Automatic `batch × condition` balance test, genetic sex-check exclusion of dual-positive cross-contaminants (`n = 91`), Leave-One-Gene-Out (LOGO) cell-composition testing, explicit **positivity violation** disclosure, and strict `7/7` `ROBUST` classification (`RNASE1` artifact caught).
- **Pinned Reproducibility & CI:** Exact `==` version pins in `requirements.txt`, unified single-command runner (`run_pipeline.py` + `Makefile`), and GitHub Actions CI + Pages workflows.

---

## Documentation & Audit Reports

- [Live Interactive HTML Report (GitHub Pages)](https://mojtaba20011.github.io/rnaseq-batch-rescue-q1/)
- [Study Design & Statistical Methodology](docs/STUDY_DESIGN.md)
- [Pipeline Specification & Verification Gates](docs/PIPELINE_SPEC.md)
- [Reviewer #2 Self-Audit & Oral Defense Report](results/audits/03_reviewer2_critic/reviewer2_critic_report.md)

---

## About & Consulting

Built by **Mojtaba Rahmati** as part of a production-grade Bioinformatics Portfolio covering bulk RNA-seq, clinical variant auditing, phylogenetics/structural biology, and wet-lab sequence analysis.

Available for freelance **GEO/TCGA analysis**, **batch-effect & clinical confounder troubleshooting**, and **Q1 publication-ready figure generation**.

[![Email](https://img.shields.io/badge/Email-mojtaba.rahmati.2001%40gmail.com-D14836?logo=gmail&logoColor=white)](mailto:mojtaba.rahmati.2001@gmail.com)
[![GitHub](https://img.shields.io/badge/GitHub-Mojtaba20011-181717?logo=github&logoColor=white)](https://github.com/Mojtaba20011)
