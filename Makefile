PYTHON ?= python

.PHONY: all quick pathway report check

all:
	$(PYTHON) run_pipeline.py

quick:
	$(PYTHON) run_pipeline.py --skip-fetch

pathway:
	$(PYTHON) src/04_pathway_enrichment.py

report:
	$(PYTHON) src/05_build_report.py

check:
	$(PYTHON) -m py_compile run_pipeline.py src/01_fetch_and_audit.py src/02_qc_and_pca.py src/03_deseq2_comparison.py src/04b_clinical_hypothesis_and_sexcheck.py src/04_pathway_enrichment.py src/05_build_report.py
