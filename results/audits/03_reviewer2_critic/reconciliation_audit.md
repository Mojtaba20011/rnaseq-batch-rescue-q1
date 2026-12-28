# Automated Anti-Hallucination & Reconciliation Audit

- **Project:** `.`
- **Severity Summary:** `BLOCKER=0` | `MAJOR=0` | `MINOR=3`

## Flagged Findings
- **[MINOR]** `results\tables\gsea_rescued_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `NOM p-val` has 23 exact-zero permutation values (normal from gseapy, but must be formatted as `< 1/n_perm` in publication tables).
- **[MINOR]** `results\tables\gsea_rescued_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FDR q-val` has 17 exact-zero permutation values (normal from gseapy, but must be formatted as `< 1/n_perm` in publication tables).
- **[MINOR]** `results\tables\gsea_rescued_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FWER p-val` has 17 exact-zero permutation values (normal from gseapy, but must be formatted as `< 1/n_perm` in publication tables).

## Figure Format Audit (PNG + Vector)
- `fig1_qc_pca_batch`: PNG=542.2 KB | SVG=True | PDF=False
- `fig2_naive_vs_rescued_volcano`: PNG=616.3 KB | SVG=True | PDF=False
- `fig3_top_degs_heatmap`: PNG=223.3 KB | SVG=True | PDF=False
- `fig4_pathway_enrichment_dotplot`: PNG=346.7 KB | SVG=True | PDF=False
- `fig5_sexcheck_and_clinical_hypothesis`: PNG=705.0 KB | SVG=True | PDF=False
