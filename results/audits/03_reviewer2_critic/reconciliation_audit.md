# Automated Anti-Hallucination & Reconciliation Audit (v2.0)

- **Project:** `C:\Users\xerkx\OneDrive\Desktop\bioinformatic\github_portfolio\rnaseq-batch-rescue-q1`
- **Severity Summary:** `BLOCKER=0` | `MAJOR=0` | `MINOR=8`
- **Tracked files locked (SHA-256):** `36`
- **Discovered upstream audits:** `{"stage1_forensics": ["results/audits/01_metadata_forensics/metadata_forensics_report.json"], "stage2_hypothesis": ["results/audits/02_hypothesis_auditor/hypothesis_audit_report.json"], "critic_reports": ["results/audits/03_reviewer2_critic/reviewer2_critic_report.md"]}`

## Flagged Findings
- **[MINOR]** `results/tables/gsea_modelB_vs_modelC_comparison.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FDR_B` has 12 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_modelB_vs_modelC_comparison.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FDR_C` has 11 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_modelC_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `NOM p-val` has 20 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_modelC_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FDR q-val` has 11 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_modelC_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FWER p-val` has 11 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_rescued_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `NOM p-val` has 20 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_rescued_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FDR q-val` has 12 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_rescued_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FWER p-val` has 12 exact-zero permutation values (format as `< 1/n_perm` in publication tables).

## Figure Format Audit (PNG + Vector)
- `fig1_qc_pca_batch`: PNG=542.5 KB | SVG=True | PDF=False
- `fig2_naive_vs_rescued_volcano`: PNG=616.3 KB | SVG=True | PDF=False
- `fig3_top_degs_heatmap`: PNG=223.3 KB | SVG=True | PDF=False
- `fig4_pathway_enrichment_dotplot`: PNG=636.6 KB | SVG=True | PDF=False
- `fig5_sexcheck_and_clinical_hypothesis`: PNG=704.1 KB | SVG=True | PDF=False
