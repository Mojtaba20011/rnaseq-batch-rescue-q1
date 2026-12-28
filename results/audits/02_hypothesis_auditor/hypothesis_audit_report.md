# Counterfactual Hypothesis & Perturbation Audit Report

## 1. Pre-Fitted Model Concordance
- **ModelA_vs_ModelB**: Jaccard=`0.6864`, Shared=`523`, Pearson `r=0.9712`, Spearman `rho=0.9769`, Sign-Flips=`0.0%`, Top-20 Retained=`20/20` (same dir: `20/20`)
- **ModelA_vs_ModelC**: Jaccard=`0.2301`, Shared=`217`, Pearson `r=0.7439`, Spearman `rho=0.697`, Sign-Flips=`2.25%`, Top-20 Retained=`15/20` (same dir: `20/20`)
- **ModelB_vs_ModelC**: Jaccard=`0.1957`, Shared=`211`, Pearson `r=0.7522`, Spearman `rho=0.6978`, Sign-Flips=`1.84%`, Top-20 Retained=`15/20` (same dir: `20/20`)

## 2. Counterfactual Perturbation Matrix ("What If We Flip This Assumption?")
- **P0_BatchOnly_Full** (`n_case=46`, `n_ctrl=49`): DEGs (`|LFC|>=1`) = `106` | (`|LFC|>=0.5`) = `1263` — *Reference OLS batch-only model (mirrors Model B)*
- **P1_FullClinical_AllSamples** (`n_case=46`, `n_ctrl=49`): DEGs (`|LFC|>=1`) = `198` | (`|LFC|>=0.5`) = `1881` — *Full clinical covariates (batch + sex + age) on all samples*
- **P2_DropFlaggedSamples** (`n_case=45`, `n_ctrl=45`): DEGs (`|LFC|>=1`) = `189` | (`|LFC|>=0.5`) = `1801` — *Exclude 5 flagged sex-mismatch/cross-contamination samples*
- **P3_SharedAgeOverlap** (`n_case=33`, `n_ctrl=6`): DEGs (`|LFC|>=1`) = `479` | (`|LFC|>=0.5`) = `2249` — *Restrict strictly to shared age window [20, 59]y to eliminate linear extrapolation*
- **P4_DropCensoredAge** (`n_case=45`, `n_ctrl=49`): DEGs (`|LFC|>=1`) = `186` | (`|LFC|>=0.5`) = `2120` — *Exclude 1 HIPAA-censored (>89y) samples to test censoring sensitivity*
- **P5_AdjustCellComp_Plasmablasts** (`n_case=46`, `n_ctrl=49`): DEGs (`|LFC|>=1`) = `181` | (`|LFC|>=0.5`) = `1394` — *Add dominant cell-composition proxy (Plasmablasts, Leave-One-Gene-Out for constituent markers) to test cell-proportion vs. cell-intrinsic expression*

## 3. Perturbation Concordance vs. Reference Clinical Model
- **P1_FullClinical_AllSamples_vs_P0_BatchOnly_Full**: Jaccard=`0.2936`, Pearson `r=0.7731`, Spearman `rho=0.7256`, Sign-Flips=`1.01%`, Top-20 Retained=`9/20`
- **P1_FullClinical_AllSamples_vs_P2_DropFlaggedSamples**: Jaccard=`0.9158`, Pearson `r=0.9994`, Spearman `rho=0.9991`, Sign-Flips=`0.0%`, Top-20 Retained=`19/20`
- **P1_FullClinical_AllSamples_vs_P3_SharedAgeOverlap**: Jaccard=`0.1632`, Pearson `r=0.7003`, Spearman `rho=0.658`, Sign-Flips=`2.53%`, Top-20 Retained=`18/20`
- **P1_FullClinical_AllSamples_vs_P4_DropCensoredAge**: Jaccard=`0.8199`, Pearson `r=0.996`, Spearman `rho=0.9944`, Sign-Flips=`0.0%`, Top-20 Retained=`19/20`
- **P1_FullClinical_AllSamples_vs_P5_AdjustCellComp_Plasmablasts**: Jaccard=`0.5344`, Pearson `r=0.924`, Spearman `rho=0.9179`, Sign-Flips=`1.52%`, Top-20 Retained=`15/20`

## 4. Cell-Composition Confounding Check
- `{"status": "COMPLETED", "dominant_compartment_shift": "Plasmablasts", "dominant_p": 4.0276776244128726e-07, "leave_one_gene_out_decircularized_markers": ["MZB1(ENSG00000170476)", "JCHAIN(ENSG00000132465)", "IGHG1(ENSG00000211896)", "SEC11C(ENSG00000166562)"], "compartment_tests": {"Antiviral / ISG": {"mean_diff_case_minus_ctrl": -0.834, "mannwhitney_p": 2.7608911828046047e-06}, "Monocytes": {"mean_diff_case_minus_ctrl": -0.261, "mannwhitney_p": 0.0032267701843996213}, "Neutrophils": {"mean_diff_case_minus_ctrl": -0.548, "mannwhitney_p": 0.0011516549580687493}, "Plasmablasts": {"mean_diff_case_minus_ctrl": 1.001, "mannwhitney_p": 4.0276776244128726e-07}, "T-Cells": {"mean_diff_case_minus_ctrl": 0.714, "mannwhitney_p": 2.509267162071493e-07}}}`

## 5. Top-35 Primary DEGs Robustness Summary
- Verdict counts: `{'CELL_COMP_DEPENDENT': 17, 'FRAGILE': 10, 'ROBUST': 6, 'ARTIFACT_OR_CONFOUNDED': 2}`
- **Non-ROBUST Top-35 Genes (Cell-Comp Dependent / Fragile / Confounded):**
  - `AFF1` (ENSG00000172493): verdict=**FRAGILE**, sig_checks=`6/7`, dir_checks=`7/7`
  - `IGLV3-19` (ENSG00000211663): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`5/7`, dir_checks=`7/7`
  - `DOCK4` (ENSG00000128512): verdict=**FRAGILE**, sig_checks=`6/7`, dir_checks=`7/7`
  - `IGLV3-25` (ENSG00000211659): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`5/7`, dir_checks=`7/7`
  - `STX11` (ENSG00000135604): verdict=**FRAGILE**, sig_checks=`6/7`, dir_checks=`7/7`
  - `DMXL2` (ENSG00000104093): verdict=**FRAGILE**, sig_checks=`6/7`, dir_checks=`6/7`
  - `IGHG1` (ENSG00000211896): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`6/7`, dir_checks=`7/7`
  - `TET2` (ENSG00000168769): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`5/7`, dir_checks=`6/7`
  - `MZB1` (ENSG00000170476): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`5/7`, dir_checks=`6/7`
  - `BIRC5` (ENSG00000089685): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`5/7`, dir_checks=`7/7`
  - `ENSG00000278047` (ENSG00000278047): verdict=**ARTIFACT_OR_CONFOUNDED**, sig_checks=`0/7`, dir_checks=`7/7`
  - `IGLV3-1` (ENSG00000211673): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`6/7`, dir_checks=`7/7`
  - `PIK3AP1` (ENSG00000155629): verdict=**FRAGILE**, sig_checks=`6/7`, dir_checks=`7/7`
  - `RRM2` (ENSG00000171848): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`5/7`, dir_checks=`7/7`
  - `MYBL2` (ENSG00000101057): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`2/7`, dir_checks=`6/7`
  - `IFT56` (ENSG00000105948): verdict=**FRAGILE**, sig_checks=`6/7`, dir_checks=`7/7`
  - `SEC11C` (ENSG00000166562): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`5/7`, dir_checks=`7/7`
  - `WDFY3` (ENSG00000163625): verdict=**FRAGILE**, sig_checks=`6/7`, dir_checks=`6/7`
  - `MRPL51` (ENSG00000111639): verdict=**FRAGILE**, sig_checks=`6/7`, dir_checks=`7/7`
  - `PLAGL1` (ENSG00000118495): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`2/7`, dir_checks=`6/7`
  - `FAM157D` (ENSG00000282572): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`5/7`, dir_checks=`6/7`
  - `RNASE1` (ENSG00000129538): verdict=**ARTIFACT_OR_CONFOUNDED**, sig_checks=`2/7`, dir_checks=`1/7`
  - `JCHAIN` (ENSG00000132465): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`2/7`, dir_checks=`6/7`
  - `IGLV1-51` (ENSG00000211644): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`5/7`, dir_checks=`7/7`
  - `DDX60L` (ENSG00000181381): verdict=**FRAGILE**, sig_checks=`6/7`, dir_checks=`7/7`
  - `IGLC2` (ENSG00000211677): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`2/7`, dir_checks=`6/7`
  - `IGKC` (ENSG00000211592): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`5/7`, dir_checks=`6/7`
  - `SUB1` (ENSG00000113387): verdict=**FRAGILE**, sig_checks=`6/7`, dir_checks=`7/7`
  - `IGLV1-40` (ENSG00000211653): verdict=**CELL_COMP_DEPENDENT**, sig_checks=`2/7`, dir_checks=`6/7`
