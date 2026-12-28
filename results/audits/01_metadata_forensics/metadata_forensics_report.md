# Zero-Trust Metadata Forensics Report

- **Metadata file:** `data/raw/GSE161731_counts_key.csv.gz` (198 raw rows)
- **Evaluated unique samples:** `97`

## 1. String Hygiene & Censoring Issues
- **`age`**: `{"censored_numeric_strings": {">89": 1}}`
- **`gender`**: `{"explicit_nan_count": 21}`
- **`time_since_onset`**: `{"explicit_nan_count": 121}`
- **`hospitalized`**: `{"explicit_nan_count": 121}`

## 2. Pseudoreplication & ID Alignment
- Count matrix columns: `201` | Matched raw samples: `198` | Orphan count columns: `3` (`['DU09-02S0000150_batch2', 'DU09-02S0000154_batch2', 'DU09-02S0000158_batch2']`)
- Pseudoreplication status: **`WARNING_PSEUDOREPLICATION_DETECTED`** (`{"subject_col": "subject_id", "total_rows": 138, "unique_subjects": 97, "subjects_with_multiple_samples": 22, "excess_replicate_rows": 41, "max_samples_per_subject": 7, "status": "WARNING_PSEUDOREPLICATION_DETECTED"}`)

## 3. Covariate Confounding Matrix
- Categorical **`batch`** vs `cohort`: **PASS_BALANCED** (`Fisher_exact`, `p = 0.6391`, table=`{'1': {'COVID-19': 34, 'CoV other': 40}, '2': {'COVID-19': 12, 'CoV other': 11}}`)
- Categorical **`gender`** vs `cohort`: **PASS_BALANCED** (`Fisher_exact`, `p = 0.5089`, table=`{'Female': {'COVID-19': 22, 'CoV other': 21}, 'Male': {'COVID-19': 24, 'CoV other': 16}}`)
- Categorical **`race`** vs `cohort`: **PASS_BALANCED** (`Chi2_contingency`, `p = 0.6068`, table=`{'Asian': {'COVID-19': 6, 'CoV other': 10}, 'Black/African American': {'COVID-19': 9, 'CoV other': 6}, 'Native Hawaiian/Pacific Islander': {'COVID-19': 1, 'CoV other': 1}, 'Other/More than one race': {'COVID-19': 0, 'CoV other': 1}, 'Unknown/Not reported': {'COVID-19': 1, 'CoV other': 0}, 'White': {'COVID-19': 29, 'CoV other': 33}}`)
- Categorical **`hospitalized`** vs `cohort`: **DEGENERATE_SINGLE_LEVEL** (`NA`, `p = NA`, table=`{'No': {'COVID-19': 35}, 'Yes': {'COVID-19': 11}}`)
- Categorical **`time_since_onset`** vs `cohort`: **DEGENERATE_SINGLE_LEVEL** (`NA`, `p = NA`, table=`{'early': {'COVID-19': 15}, 'late': {'COVID-19': 6}, 'middle': {'COVID-19': 25}}`)
- Continuous **`age`** vs `cohort`: **MAJOR_CONFOUNDER** (`MannWhitneyU`, `p = 1.415e-16`, censored=`1`, overlap=`[20.0, 59.0]`, in-overlap=`{'COVID-19': {'count': 33, 'pct': 71.7}, 'CoV other': {'count': 6, 'pct': 11.8}}`)

## 4. Genetic Sex-Check & Cross-Contamination
- Status: **COMPLETED** | Flag counts: `{'CONCORDANT': 78, 'IMPUTED_MISSING': 14, 'FLAG_DUAL_POSITIVE_CONTAMINATION': 4, 'FLAG_SEX_MISMATCH': 1}`
  - `DU18-02S0011675`: reported=`Male`, XIST=`5.162`, Y_med=`0.0` -> **`FLAG_SEX_MISMATCH`**
  - `434740`: reported=`Male`, XIST=`5.81`, Y_med=`3.565` -> **`FLAG_DUAL_POSITIVE_CONTAMINATION`**
  - `434766`: reported=`Female`, XIST=`5.985`, Y_med=`2.318` -> **`FLAG_DUAL_POSITIVE_CONTAMINATION`**
  - `434794`: reported=`Male`, XIST=`7.492`, Y_med=`4.607` -> **`FLAG_DUAL_POSITIVE_CONTAMINATION`**
  - `434777`: reported=`Female`, XIST=`6.708`, Y_med=`4.173` -> **`FLAG_DUAL_POSITIVE_CONTAMINATION`**

## 4b. Library Depth, Complexity & PCA Outlier Forensics
- Status: **WARNING_QC_OUTLIERS_DETECTED** | Median reads: `50900656` | Median detected genes: `20900` | Flagged: `6`
  - `DU18-02S0011619`: reads=`37,313,705` (`73.3%` med), genes=`13,336` (`63.8%` med), PC_z=`(0.47, 2.6)` -> **`FLAG_LOW_LIBRARY_COMPLEXITY`**
  - `DU18-02S0011639`: reads=`65,192,743` (`128.1%` med), genes=`13,764` (`65.9%` med), PC_z=`(0.4, 1.33)` -> **`FLAG_LOW_LIBRARY_COMPLEXITY`**
  - `434741`: reads=`1,632,403` (`3.2%` med), genes=`12,621` (`60.4%` med), PC_z=`(-9.42, 0.07)` -> **`FLAG_LOW_LIBRARY_DEPTH;FLAG_LOW_LIBRARY_COMPLEXITY;FLAG_EXTREME_PCA_OUTLIER`**
  - `DU09-02S0000144`: reads=`56,834,872` (`111.7%` med), genes=`13,567` (`64.9%` med), PC_z=`(0.03, 0.53)` -> **`FLAG_LOW_LIBRARY_COMPLEXITY`**
  - `434735`: reads=`43,299,067` (`85.1%` med), genes=`13,552` (`64.8%` med), PC_z=`(-0.02, -0.43)` -> **`FLAG_LOW_LIBRARY_COMPLEXITY`**
  - `434482`: reads=`40,986,006` (`80.5%` med), genes=`11,320` (`54.2%` med), PC_z=`(-0.19, 4.43)` -> **`FLAG_LOW_LIBRARY_COMPLEXITY`**
- Author post-QC exclusions (`GSE161731_key.csv.gz`): `['434482', '434741']`

## 5. Untested Space (Explicit Blind Spots)
- Same-sex sample swaps (Female<->Female or Male<->Male) CANNOT be detected by XIST/Y-chr expression; requires SNP fingerprinting (e.g., Somalier/VerifyBamID) from BAM/FASTQ.
- Unmeasured clinical confounders (medication/steroids, disease severity, days since symptom onset, comorbidities) are NOT audited unless explicitly present in metadata.
- RNA quality metrics (RIN, DV200, globin/rRNA depletion efficiency, library prep kit lot) are NOT verified unless provided as metadata columns.
