# Study Design & Statistical Methodology (`GSE161731`)

## 1. Objective & Falsifiable Hypotheses

**Objective:** Demonstrate quantitatively and visually how unmodeled technical batch effects, longitudinal pseudoreplication, failed sequencing libraries, cross-contaminated samples, and clinical demographic confounders distort bulk RNA-seq differential expression — and how rigorous NB-GLM design modeling plus non-circular counterfactual stress-testing separates **robust biological signal** from **statistical artifacts**.

**Primary Hypotheses & Falsification Criteria:**
1. **Batch-Effect Rescue (`Model A` vs. `Model B`):** Modeling sequencing batch (`~ batch + condition`) shrinks unmodeled technical residual dispersion to recover masked biological DEGs (`+184` recovered, including `169` newly crossing `padj < 0.05` such as `SEMA6D`) while pruning batch-inflated false positives (`55` removed, `35` losing `padj < 0.05` led by `SLC1A7`), verified on a non-confounded batch design (`Fisher exact p = 0.4600`).
2. **Clinical Confounder & Contamination Stress-Test (`Model B` vs. clean `Model C`):** Excluding dual-positive cross-contaminated samples (`n = 91`) and adjusting for genetic sex and patient age (`~ batch + sex_inferred + age_z + condition`) eliminates age/severity-confounded false biomarkers (falsification check: genes that flip sign or lose significance under Model C and counterfactual perturbations, such as `RNASE1` [`+3.01 → -0.45`], are downgraded to `ARTIFACT_OR_CONFOUNDED`).
3. **Non-Circular Cell-Composition vs. Cell-Intrinsic Separation:** Adjusting bulk whole-blood expression for dominant immune-compartment markers using **Leave-One-Gene-Out (LOGO)** external plasmablast scores distinguishes circulating plasmablast expansion (`IGHG1`, `IGLV3-19`, `IGLV3-25`, `MZB1`, `JCHAIN`, `MYBL2` → `CELL_COMP_DEPENDENT`) from strict **`7/7` `ROBUST`** markers (`IGHV1-24`, `PARP14`, `GBP5`, `GBP4`, `NDUFA1`, `NDUFS5`) and age-window power-limited `FRAGILE` markers (`DOCK4`, `STX11`, `SUB1`, `AFF1`).

---

## 2. Locked Public Dataset (`GSE161731`)

- **Source:** NCBI GEO **`GSE161731`** (McClain et al., *Nature Communications* 17 Feb 2021, *"Dysregulated transcriptional responses to SARS-CoV-2 in the periphery"*; DOI: `10.1038/s41467-021-21289-y`, PMID: `33597532`, PMCID: `PMC7889643`).
- **Wet-Lab & Alignment Provenance:** Human peripheral whole blood collected in `PAXgene Blood RNA` tubes, prepared with `NuGEN Universal mRNA-seq + AnyDeplete Globin`, sequenced on `Illumina NovaSeq 6000 (S4)` (~50M paired-end 100 bp reads/sample), and aligned to `GRCh38` using **`STAR v2.7.1a`** (`60,675` Ensembl genes × `201` raw integer columns; `198` matched to `GSE161731_counts_key.csv.gz`; `3` cross-batch healthy bridging replicates excluded).
- **Target Comparison:** **`COVID-19`** vs. **`CoV_other`** (seasonal coronavirus, enrolled predominantly from the Duke University undergraduate cohort `Pro00082317`).
- **Pseudoreplication & Library QC Control:** `41` longitudinal duplicate blood draws removed deterministically (retaining earliest draw per `subject_id`: `138 → 97`), followed by a quantitative Library Depth & Complexity QC gate (`raw_reads >= 5,000,000` and `raw_detected_genes >= 12,000`) that excluded `2` failed `Batch_2` runs (`434741` at `1.63M` reads; `434482` at `11,320` detected genes — **100% concordant with McClain et al.'s official post-QC `GSE161731_key.csv.gz`**), yielding **`95` QC-passed independent subjects** (`46` COVID-19, `49` CoV_other — matching the exact published paper cohort sizes).
- **Batch Balance Verified (`n = 95`):** `Batch_1` (`34` COVID-19 / `40` CoV_other) and `Batch_2` (`12` COVID-19 / `9` CoV_other); Fisher exact `OR = 0.6375, p = 0.4600` (non-confounded).
- **Sample Contamination Control:** Genetic sex-check (`XIST` vs. `RPS4Y1/KDM5D/DDX3Y`) audited `82` reported labels, imputed `13` missing labels, corrected `1` clinical label swap (`DU18-02S0011675`: `2,042` `XIST` reads, `0` Y-chr reads), and **excluded `4` dual-positive suspected cross-contamination samples** (`434740`, `434766`, `434794`, `434777`) prior to fitting clean **Model C (`n = 91`)**.

---

## 3. Statistical Methodology

### 3.1 Count Integrity & Pre-Filtering
- Raw non-negative integer counts verified byte-for-byte against NCBI GEO FTP (no TPM/FPKM/RPKM).
- Low-count genes filtered (`count >= 10` in `>= 10` samples), retaining **`23,247`** tested genes (`19,908` mapped to HGNC symbols via `MyGene.info`).

### 3.2 Negative Binomial GLM Progression (`PyDESeq2`)

| Model | Cohort `n` | Formula | DEGs (`padj < 0.05`, `\|log₂FC\| ≥ 1.0`) | Role |
|---|---:|---|---:|---|
| **Model A (Naive)** | `95` | `~ condition` | `578` (`332` Up, `246` Down) | Unadjusted baseline |
| **Model B (Batch-Rescued)** | `95` | `~ batch + condition` | `707` (`380` Up, `327` Down) | Technical batch adjustment (`+184` recovered, `55` pruned) |
| **Model C (Clean Clinical)** | `91` | `~ batch + sex_inferred + age_z + condition` | `582` (`211` shared with B) | Excludes `4` cross-contaminations + adjusts for sex & age |

- **Inference:** Negative Binomial GLM with Cook's distance refitting (`refit_cooks=True`), Wald test, Benjamini-Hochberg FDR control, and **unshrunk Wald `log2FoldChange`** reported consistently across all three models for direct, prior-free effect-size comparability across nested designs (low-count noise is controlled by `count >= 10` in `>= 10` samples pre-filtering, Cook's refitting, and signed **Wald `stat`** ranking in GSEA). **Model B** serves as the batch-rescue audit baseline (and anchors the Top-35 stress-test heatmap that exposes `RNASE1`), while **Clean Model C (`n = 91`)** is the primary reference for biological inference.
- **HIPAA Censoring:** Single `>89` age entry encoded as `90.0` (verified insensitive via counterfactual exclusion `P4`, `Pearson r = 0.9960`, `0.0%` sign flips).

### 3.3 Pathway Enrichment & Non-Circular Counterfactual Self-Audit
- **Pre-Ranked GSEA & Expressed-Background ORA (`gseapy`):** Executed **after** Stage `04b` on both Model B (`n = 95`) and **Clean Model C (`n = 91`)** across `19,844` unique symbol-mapped genes ranked by **signed Wald `stat`** against `MSigDB_Hallmark_2020` (**`10,000` permutations**, `seed=42`; exact zero permutation values reported strictly as `< 0.0001`). Model B yields **`35`** significant pathways and Clean Model C yields **`32`** (`26` conserved significant, `40/50` [`80.0%`] direction match, NES Pearson `r = 0.7959`, Spearman `ρ = 0.7853`), paired with expressed-background ORA against `MSigDB_Hallmark_2020` (`19,844`-gene whole-blood background).
- **Counterfactual Perturbation Matrix (`Top 35` DEGs):** Automated stress-tests across `P2` (drop 5 flagged sex-check samples, `r = 0.9994`), `P3` (shared `[20, 59]y` age-overlap window), `P4` (drop HIPAA `>89` subject, `r = 0.9960`), and `P5` (Leave-One-Gene-Out decircularized plasmablast cell-composition adjustment) classifying genes strictly into `ROBUST` (`7/7`), `CELL_COMP_DEPENDENT`, `FRAGILE`, or `ARTIFACT_OR_CONFOUNDED`.

---

## 4. Explicit Limitations & Untested Space

1. **Age Distribution Asymmetry (Lack of Overlap / Positivity Violation):** `87.8%` (`43/49`) of `CoV_other` controls are `<20y` (`12.2%` [`6/49`] in `[20, 59]y` vs. `71.7%` [`33/46`] of `COVID-19`). This constitutes a **positivity violation (lack of common support)** rather than merely reduced statistical power: linear `age_z` in Model C must extrapolate across the non-overlapping elderly tail (`>60y`). Therefore, `ROBUST (7/7)` is reserved strictly for markers surviving inside the `[20, 59]y` overlap window (`P3`).
2. **Sampling Kinetics (`time_since_onset`) & Severity (`hospitalized`):** Recorded only for `COVID-19` (`15` early `≤10d`, `25` middle `11–21d`, `6` late `>21d`; `11/46` [`23.9%`] hospitalized) and `100%` missing for `CoV_other`. Stratified checks show **plasmablast elevation is already strong in early `≤10d` COVID-19** (`p = 8.36e-06`), whereas **muted innate ISGs (`IFIT1/GBP5/GBP4/RSAD2`) are driven by middle/late decline** (`early p = 0.41` vs. `middle/late p = 4.64e-08`).
3. **Unverifiable Same-Sex Swaps:** Expression-based sex-check detects opposite-sex swaps and male+female cross-contamination, but same-sex swaps require raw BAM/FASTQ SNP fingerprinting.
4. **Multi-Gene Bulk Compartment Proxies:** Whole-blood immune signatures use 4-gene marker panels rather than flow cytometry or CBC differentials (though concordant with McClain et al.'s `CIBERSORTx` + `n = 12` flow cytometry validation).

---

## 5. Q1 Visualization Standards

- **Formats:** 300 DPI `.png` + vector `.svg` for all 5 multi-panel figures (`results/figures/fig1`–`fig5`).
- **Accessibility:** Colorblind-safe **Okabe-Ito** and **Viridis** palettes, non-overlapping labels (`adjustText`), explicit sample sizes and test statistics.
