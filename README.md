# RNA-seq batch-effect rescue and clinical hypothesis pipeline

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![PyDESeq2](https://img.shields.io/badge/Stats-PyDESeq2%20%7C%20Wald%20NB--GLM-0072B2)
![Self-Audited](https://img.shields.io/badge/QA-Reviewer%20%232%20Self--Audited-009E73)
![Live Report](https://img.shields.io/badge/Report-GitHub%20Pages%20Live-228B22?logo=githubpages&logoColor=white)
![Hardware](https://img.shields.io/badge/Compute-Laptop--Friendly%20(~18m%20CPU)-E69F00)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

A reproducible bulk RNA-seq differential expression pipeline built for standard laptop hardware (no HPC required). It checks for sequencing batch effects, removes longitudinal repeat draws and failed libraries, flags suspected plate cross-contamination using genetic sex markers, and adjusts for clinical age confounding. Cell-composition effects are separated from cell-intrinsic signals with Leave-One-Gene-Out (LOGO) models, and pathway enrichment is run on the cleaned Model C cohort (`10,000` permutations) alongside multi-panel SVG and 300-DPI PNG figures.

> **Interactive Report:** [View Live HTML Report (GitHub Pages)](https://mojtaba20011.github.io/rnaseq-batch-rescue-q1/) · Local file: [`results/report.html`](./results/report.html)

---

## Biological and statistical pitfalls caught

Running a naive `~ condition` model on real clinical RNA-seq cohorts exposes conclusions to several layered errors. Five issues appeared in this dataset:

1. **Pseudoreplication and failed-library PCA hijacking.** Repeat blood draws from the same patient deflate residual variance. Removing `41` duplicate longitudinal draws reduced `138` runs to `97` unique subjects. Two failed `Batch_2` runs (`434741` with `1.63M` reads [`3.2%` of median] and `434482` with `11,320` detected genes [`54.2%` of median]) also pulled PCA axes until excluded (`97 → 95` QC-passed unique patients: `46` COVID-19, `49` CoV_other). These two exclusions match McClain et al.'s post-QC exclusions in `GSE161731_key.csv.gz`.
2. **Batch masking and leakage.** Leaving sequencing batch out of the design inflated residual dispersion. Compared with `Model A (~ condition)`, `Model B (~ batch + condition)` recovered `184` previously missed DEGs (`169` newly crossing `padj < 0.05`, e.g., `SEMA6D`) and removed `55` batch-inflated hits (`35` losing `padj < 0.05`, led by `SLC1A7`: `padj = 0.0011 → 0.103`). Total DEGs rose by `+22.3%` (`578 → 707`).
3. **Suspected cross-contamination and sex-label swap.** Genetic sex-checking (`XIST` vs. `RPS4Y1/KDM5D/DDX3Y`) flagged `4` dual-positive samples consistent with physical plate cross-contamination (`434740`, `434766`, `434794`, `434777` in `Batch_1` block `4347xx`). Those `4` samples were excluded before fitting Model C (`n = 91`). The check also identified `1` clinical label swap (`DU18-02S0011675`: `2,042` `XIST` reads, `0` Y-chr reads) and imputed `13` missing sex labels.
4. **Age confounding (`RNASE1`).** A 25-year mean age gap separated `COVID-19` (mean `45.1y`, median `34y`) from `CoV_other` (mean `20.2y`, median `18y`, Duke undergraduate cohort `Pro00082317`; Mann-Whitney `p = 2.86e-15`). In clean Model C (`~ batch + sex_inferred + age_z + condition`, `n = 91`), the top-35 Model B hit `RNASE1` (`log₂FC = +3.01, padj = 1.30e-09`) reversed sign and dropped to noise (`log₂FC = -0.45, padj = 0.622`), indicating age/severity confounding rather than a SARS-CoV-2-specific effect.
5. **Cell-composition versus cell-intrinsic expression.** LOGO plasmablast adjustment separated cell-proportion markers (`IGHG1`, `IGLV3-19`, `IGLV3-25`, `MZB1`, `JCHAIN`, `MYBL2`, labeled `CELL_COMP_DEPENDENT`) from `7/7` `ROBUST` genes (`IGHV1-24`, `PARP14`, `GBP5`, `GBP4`, `NDUFA1`, `NDUFS5`).

![Hero Figure: Sex-Check, Contamination Exclusion & Clean Model C Validation](results/figures/fig5_sexcheck_and_clinical_hypothesis.png)
*Figure 5 (overview). Genetic sex-check identifies 4 dual-positive suspected cross-contaminations and 1 label swap (`n = 91` clean cohort), shows the 25-year age gap (`p = 2.86e-15`), tracks `RNASE1` reversing in Clean Model C (`+3.01 → -0.45`), and summarizes whole-blood immune signatures.*

---

## Pipeline architecture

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

## Executed results summary (`GSE161731`)

This pipeline ran end-to-end on public human whole-blood bulk RNA-seq from **NCBI GEO: `GSE161731`** (McClain et al., *Nature Communications* 2021, *"Dysregulated transcriptional responses to SARS-CoV-2 in the periphery"*, DOI: `10.1038/s41467-021-21289-y`, PMID: `33597532`, PMCID: `PMC7889643`), comparing `COVID-19` against seasonal coronavirus (`CoV_other`).

- **Raw matrix and provenance:** `60,675` Ensembl genes across `201` raw integer count columns (`PAXgene` whole blood, `NuGEN AnyDeplete Globin`, `STAR v2.7.1a` on `GRCh38`). Of these, `198` matched `counts_key.csv.gz` after excluding `3` cross-batch healthy bridging replicates.
- **Pseudoreplication and library QC:** Removing `41` longitudinal duplicate draws (`138 → 97` unique subjects) and `2` failed runs (`434741` at `1.63M` reads; `434482` at `11,320` detected genes, matching author post-QC `GSE161731_key.csv.gz`) left `95` QC-passed unique patients (`46` COVID-19, `49` CoV_other), matching the published cohort counts.
- **Batch balance (`n = 95`):** `Batch_1` has `34` COVID-19 / `40` CoV_other samples and `Batch_2` has `12` COVID-19 / `9` CoV_other samples (Fisher's exact test `OR = 0.6375, p = 0.4600`).
- **Differential expression (`23,247` filtered genes, unshrunk Wald NB-GLM, `padj < 0.05`, `|log₂FC| ≥ 1.0`):**
  - **Model A (naive `~ condition`, `n = 95`):** `578` DEGs (`332` up, `246` down).
  - **Model B (batch-adjusted `~ batch + condition`, `n = 95`; batch-audit baseline and Figure 3 anchor):** `707` DEGs (`380` up, `327` down), with `523` shared, `55` naive-only pruned (`35` losing `padj < 0.05`, e.g., `SLC1A7`), `184` recovered (`169` newly crossing `padj < 0.05`, e.g., `SEMA6D`), and Jaccard = `0.6864`.
  - **Model C (clean clinical `~ batch + sex_inferred + age_z + condition`, `n = 91`; primary reference for biological inference):** `582` DEGs (`211` shared with Model B; genome-wide Pearson `r = 0.7522`, Spearman `ρ = 0.6978`).
  - *Why unshrunk Wald `log₂FC`?* Using unshrunk estimates across Models A, B, and C keeps effect sizes directly comparable without prior shrinkage. Low-count noise is controlled through pre-filtering (`count ≥ 10` in `≥ 10` samples), Cook's distance refitting (`refit_cooks=True`), and ranking GSEA by the signed Wald statistic (`stat`).
- **Sex-check and contamination audit (`Stage 04b`):** Checked `82` reported sex labels, imputed `13` missing labels, corrected `1` label swap (`DU18-02S0011675`), and excluded `4` dual-positive suspected cross-contaminations (`434740`, `434766`, `434794`, `434777`).
- **Perturbation audit (top 35 Model B DEGs, 4-tier classification):**
  - **`RNASE1` (`ARTIFACT_OR_CONFOUNDED`):** Model B `log₂FC = +3.01 (padj = 1.30e-09)` versus Clean Model C `log₂FC = -0.45 (padj = 0.622)` (`1/7` direction stability).
  - **`7/7` `ROBUST` core (`6/35`):** `IGHV1-24`, `PARP14`, `GBP5`, `GBP4`, `NDUFA1`, and `NDUFS5` pass all perturbations, including the `[20, 59]y` shared age window (`P3`) and LOGO plasmablast adjustment (`P5`).
  - **Age-window `FRAGILE` (`10/35`) and positivity violation:** `DOCK4`, `STX11`, `SUB1`, and `AFF1` survive Clean Model C (`padj ≤ 1.77e-06`) and `P5` (`padj ≤ 0.0055`) with `7/7` direction consistency, but lose significance inside the `[20, 59]y` overlap (`n_ctrl = 6`, `12.2%` [`6/49`] of `CoV_other`). Because linear `age_z` must extrapolate beyond `60y`, testing inside the overlap window (`P3`) exposes that positivity limit.
  - **Disease kinetics (`time_since_onset`):** `67.4%` (`31/46`) of `COVID-19` samples are `middle/late`. Stratified testing shows early (`≤10d`, `n = 15`) plasmablast elevation (`p = 8.36e-06` vs. `CoV_other`) and middle/late ISG decline (early `p = 0.41` [NS] vs. middle/late `p = 4.64e-08`).
- **Pathway enrichment (`MSigDB Hallmark 2020`, `10,000` permutations, ranked by signed Wald `stat`, `19,844` ranked genes):**
  - **Clean Model C (`n = 91`):** `32` significant pathways (`FDR < 0.05`; zero-permutation counts reported as `< 0.0001`), led by *Myc Targets V1* (`NES = +3.28`), *E2F Targets* (`NES = +3.27`), *Myc Targets V2* (`NES = +2.56`), *G2-M Checkpoint* (`NES = +2.54`), and *Oxidative Phosphorylation* (`NES = +2.32`), alongside lower *Interferon Alpha/Gamma Response* (`NES = -3.54 / -3.50`) and *IL-6/JAK/STAT3 Signaling* (`NES = -2.80`).
  - **Model B (`n = 95`) vs. Clean Model C (`n = 91`):** `35` significant pathways in Model B and `32` in Model C (`26` conserved significant, `40/50` [`80.0%`] direction match, NES Pearson `r = 0.7959`, Spearman `ρ = 0.7853`).
- **Interactive report:** [Open Live GitHub Pages Report](https://mojtaba20011.github.io/rnaseq-batch-rescue-q1/) (or local [`results/report.html`](./results/report.html)).

---

## Scope and concordance with McClain et al. (2021)

**Scope:** This repository is a methodological re-analysis of a single contrast (`COVID-19` vs. `CoV_other`), not a full replication of the paper. McClain et al. compare COVID-19 against multiple cohorts (CoV, influenza, bacterial pneumonia, healthy controls), use limma on log2-TMM values with repeated-measures modeling, and add CIBERSORTx deconvolution, severity models, 139-/23-gene classifiers, and external validation (`GSE150728`). Because the paper reports DEG counts only in a Venn diagram (Fig 1B), total DEG counts are not directly comparable.

**Directionally concordant (checked against `PMC7889643` text):**
- Cohort counts: `46` COVID-19 / `49` CoV_other.
- Lower interferon response relative to seasonal CoV (Clean Model C Hallmark IFN-α/γ `NES ≈ -3.5`); `RSAD2`, `IFIT2`, and `LAMP3` are down in Model C (`padj < 1e-4`).
- Immunoglobulin up-regulation (`IGHG1`, `IGHV2-5`, `IGLV3-19`, `IGLV3-25`; Model C `padj < 0.001`) and early plasmablast elevation (`≤10d`, `p = 8.36e-06`).
- Lower IL-6/JAK/STAT3 signaling (Clean Model C `NES = -2.80`; Model B `NES = -2.35`).

**Not reproduced or weaker than the paper:**
- Thrombosis genes: `KLKB1` and `F12` are significant in Model B but not after age adjustment (Model C); `SERPINE1` and `PROS1` are NS. In Hallmark GSEA, *Coagulation* is NS in Model B (`FDR = 0.90`) and negative in Clean Model C (`NES = -1.80, FDR = 0.0011`), reflecting whole-group contrasts rather than the paper's early-subset signal.
- `CD79A/B` are weak (`CD79B` is significant only in Model B, `padj = 0.04`).
- `IFI27`, `LY6E`, `OASL`, and `IFI6` (reported as relatively over-expressed in the paper) are not over-expressed here; the paper uses a ratio relative to other ISGs, so the metrics differ.

**Additional analyses (exploratory, not independently validated):** batch-effect masking/leakage quantification (Model A vs. B), age confounding (~25-year gap, positivity violation, `RNASE1` artifact), genetic sex-check and suspected cross-contamination, quantitative library-QC gates, LOGO cell-composition adjustment, Clean Model C GSEA (`10,000` perms), and early-vs-late ISG kinetics (`early n = 15`).

---

## Key figures (`results/figures/`)

Figures are saved as 300-DPI PNG and vector SVG using colorblind-safe palettes (Okabe-Ito / Viridis), sans-serif typography, `adjustText` label placement, and explicit sample sizes (`n`).

![Figure 1: QC and PCA Batch Diagnostics](results/figures/fig1_qc_pca_batch.png)
*Figure 1. QC and PCA batch diagnostics (`n = 95`). After removing 41 longitudinal repeats and 2 failed libraries, PCA separates biological conditions along PC2 (`Condition R² = 0.385`) on a balanced batch design (`Fisher OR = 0.6375, p = 0.4600`).*

![Figure 2: Naive vs Rescued Volcano Plots](results/figures/fig2_naive_vs_rescued_volcano.png)
*Figure 2. Model A vs. Model B volcano plots (`n = 95`). Adjusting for sequencing batch reduces residual dispersion, recovering `184` masked DEGs (`+22.3%` net gain: `578 → 707` DEGs) while removing `55` batch-inflated hits.*

![Figure 3: Top 35 Batch-Rescued DEGs Heatmap](results/figures/fig3_top_degs_heatmap.png)
*Figure 3. Top 35 Model B DEGs heatmap (`n = 95`). Anchored on the batch-adjusted output to inspect promoted candidates across conditions and batches, including `RNASE1` before Model C identified it as age-confounded.*

![Figure 4: Clean Model C GSEA Dotplot and Model B vs C Concordance](results/figures/fig4_pathway_enrichment_dotplot.png)
*Figure 4. Clean Model C Hallmark GSEA and concordance (`10,000` perms, signed Wald `stat`). Panel A shows `32` significant pathways in Clean Model C (`n = 91`). Panel B compares NES values against Model B (`26` conserved pathways, Pearson `r = 0.796`, `80.0%` direction match).*

![Figure 5: Sex-Check, Contamination Exclusion & Clean Model C Validation](results/figures/fig5_sexcheck_and_clinical_hypothesis.png)
*Figure 5. Clinical forensics and Clean Model C (`n = 91`). Shows the genetic sex-check (`4` suspected cross-contaminations excluded, `1` swap fixed), the 25-year age gap, `RNASE1` collapsing in Model C, and whole-blood immune marker signatures.*

---

## Repository structure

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

Raw compressed count files (`data/raw/*.gz`) are `.gitignore`d and downloaded automatically from NCBI GEO by `01_fetch_and_audit.py` on the first run (then cached locally). Single-threaded CPU runtime on a standard laptop was `18.1 min` (`1,084s`: Stage `01` `6s`, Stage `02` `8s`, Stage `03` `6.9 min`, Stage `04b` `5.2 min`, Stage `04` `5.8 min`, Stage `05` `2s`), with no GPU or HPC required. To start from raw paired-end `FASTQ` files on Linux/HPC, see [`src/00_fastq_to_counts.sh`](src/00_fastq_to_counts.sh).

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

## Statistical and reproducibility standards

- **Integer counts and provenance:** Raw `STAR v2.7.1a` integer counts are verified against NCBI GEO before Negative Binomial GLM fitting (never TPM/FPKM) and cross-checked with author post-QC `GSE161731_key.csv.gz`.
- **Pre-filtering and library QC:** Failed runs (`<5M` reads or `<12,000` raw detected genes) are excluded before PCA and GLM fitting. Low-count genes are filtered out (`count >= 10` in `>= 10` samples → `23,247` tested genes).
- **Multiple testing and GSEA:** Benjamini-Hochberg FDR control (`padj < 0.05`, `|log2FC| >= 1.0`) with unshrunk Wald `log2FoldChange` across nested models. Pre-ranked GSEA runs on Model B and Clean Model C using signed Wald `stat` and `10,000` permutations (zero-permutation floor `< 0.0001`).
- **Contamination and confounder checks:** Automated `batch × condition` balance test, genetic sex-check exclusion of dual-positive cross-contaminants (`n = 91`), LOGO cell-composition adjustment, explicit positivity violation reporting, and strict `7/7` `ROBUST` grading (`RNASE1` flagged).
- **Reproducibility and CI:** Exact `==` pins in `requirements.txt`, single-command execution (`run_pipeline.py` and `Makefile`), and GitHub Actions workflows for CI and GitHub Pages.

---

## Documentation and audit reports

- [Live Interactive HTML Report (GitHub Pages)](https://mojtaba20011.github.io/rnaseq-batch-rescue-q1/)
- [Study Design & Statistical Methodology](docs/STUDY_DESIGN.md)
- [Pipeline Specification & Verification Gates](docs/PIPELINE_SPEC.md)
- [Reviewer #2 Self-Audit & Oral Defense Report](results/audits/03_reviewer2_critic/reviewer2_critic_report.md)

---

## Author

Built by **Mojtaba Rahmati** as part of a bioinformatics portfolio covering bulk RNA-seq, clinical variant auditing, phylogenetics/structural biology, and wet-lab sequence analysis. Available for freelance GEO/TCGA analysis, batch-effect and confounder troubleshooting, and publication figures.

[![Email](https://img.shields.io/badge/Email-mojtaba.rahmati.2001%40gmail.com-D14836?logo=gmail&logoColor=white)](mailto:mojtaba.rahmati.2001@gmail.com)
[![GitHub](https://img.shields.io/badge/GitHub-Mojtaba20011-181717?logo=github&logoColor=white)](https://github.com/Mojtaba20011)
