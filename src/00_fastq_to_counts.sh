#!/usr/bin/env bash
# ==============================================================================
# 00_fastq_to_counts.sh
# Optional Laptop-Friendly Upstream Pipeline: Raw Paired-End FASTQ -> Salmon Counts
#
# NOTE: Planned upstream stage (DO NOT install inside Windows OneDrive).
# Run inside WSL2 / Linux / Conda environment when starting from raw FASTQ.gz:
#
#   mamba create -n rna-salmon -c conda-forge -c bioconda \
#       fastp fastqc salmon multiqc
#   mamba activate rna-salmon
#
# Why Salmon instead of STAR?
#   - STAR requires ~32 GB RAM for the human GRCh38 genome index.
#   - Salmon selective alignment requires only ~4-6 GB RAM on a standard laptop.
#
# Decoy-aware GRCh38 GENCODE index preparation (one-time):
#   # Download gentrome.fa.gz and decoys.txt from refgenie or GENCODE, then:
#   # salmon index -t gentrome.fa.gz -d decoys.txt -i data/refs/salmon_grch38_index --gencode -p 4
#
# Downstream aggregation:
#   After running this script, aggregate results/salmon/*/quant.sf into a
#   gene-level raw integer count matrix (using tximport in R or pytximport in Python)
#   and pass it to src/01_fetch_and_audit.py.
# ==============================================================================

set -euo pipefail

RAW_FASTQ_DIR="${1:-data/raw/fastq}"
SALMON_INDEX="${2:-data/refs/salmon_grch38_index}"
OUT_DIR="${3:-results}"
THREADS="${THREADS:-4}"

TRIM_DIR="${OUT_DIR}/trimmed_fastq"
QC_DIR="${OUT_DIR}/qc"
SALMON_DIR="${OUT_DIR}/salmon"

mkdir -p "${TRIM_DIR}" "${QC_DIR}" "${SALMON_DIR}"

echo "[INFO] FASTQ dir:    ${RAW_FASTQ_DIR}"
echo "[INFO] Salmon index: ${SALMON_INDEX}"
echo "[INFO] Output dir:   ${OUT_DIR}"
echo "[INFO] Threads:      ${THREADS}"

if [[ ! -d "${SALMON_INDEX}" ]]; then
    echo "[ERROR] Salmon index not found at '${SALMON_INDEX}'." >&2
    exit 1
fi

shopt -s nullglob
R1_FILES=("${RAW_FASTQ_DIR}"/*_R1.fastq.gz)
if [[ ${#R1_FILES[@]} -eq 0 ]]; then
    echo "[ERROR] No *_R1.fastq.gz files found in '${RAW_FASTQ_DIR}'." >&2
    exit 1
fi

for R1 in "${R1_FILES[@]}"; do
    SAMPLE="$(basename "${R1}" _R1.fastq.gz)"
    R2="${RAW_FASTQ_DIR}/${SAMPLE}_R2.fastq.gz"

    if [[ ! -f "${R2}" ]]; then
        echo "[WARN] Missing mate pair for ${SAMPLE} (${R2}); skipping." >&2
        continue
    fi

    echo "[STEP 1/3] fastp trimming: ${SAMPLE}"
    fastp \
        -i "${R1}" \
        -I "${R2}" \
        -o "${TRIM_DIR}/${SAMPLE}_R1.trim.fastq.gz" \
        -O "${TRIM_DIR}/${SAMPLE}_R2.trim.fastq.gz" \
        --detect_adapter_for_pe \
        --qualified_quality_phred 20 \
        --length_required 30 \
        --thread "${THREADS}" \
        --html "${QC_DIR}/${SAMPLE}_fastp.html" \
        --json "${QC_DIR}/${SAMPLE}_fastp.json"

    echo "[STEP 2/3] FastQC post-trim QC: ${SAMPLE}"
    fastqc \
        --threads "${THREADS}" \
        --outdir "${QC_DIR}" \
        "${TRIM_DIR}/${SAMPLE}_R1.trim.fastq.gz" \
        "${TRIM_DIR}/${SAMPLE}_R2.trim.fastq.gz"

    echo "[STEP 3/3] Salmon quantification: ${SAMPLE}"
    salmon quant \
        -i "${SALMON_INDEX}" \
        -l A \
        -1 "${TRIM_DIR}/${SAMPLE}_R1.trim.fastq.gz" \
        -2 "${TRIM_DIR}/${SAMPLE}_R2.trim.fastq.gz" \
        --validateMappings \
        --gcBias \
        --seqBias \
        -p "${THREADS}" \
        -o "${SALMON_DIR}/${SAMPLE}"
done

echo "[SUMMARY] Running MultiQC across QC and Salmon outputs ..."
multiqc "${QC_DIR}" "${SALMON_DIR}" -o "${QC_DIR}" -f

echo "[DONE] Upstream FASTQ -> Salmon pipeline completed."
echo "[NEXT] Aggregate ${SALMON_DIR}/*/quant.sf with tximport/pytximport before Stage 01."
