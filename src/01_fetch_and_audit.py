"""
01_fetch_and_audit.py
Download, audit, deduplicate, and filter NCBI GEO dataset GSE161731
for the COVID-19 vs. Seasonal CoV (CoV_other) batch-effect rescue case study.

Outputs:
  - data/processed/counts_filtered.csv     (genes x samples, raw integer counts)
  - data/processed/metadata_clean.csv      (indexed by rna_id)
  - data/processed/ensembl_to_symbol.csv   (ensembl_id, symbol, name)
  - results/tables/audit_summary.json
"""

import json
import os
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw"
PROC_DIR = ROOT / "data" / "processed"
TABLES_DIR = ROOT / "results" / "tables"

COUNTS_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161731/suppl/"
    "GSE161731_counts.csv.gz"
)
META_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161731/suppl/"
    "GSE161731_counts_key.csv.gz"
)
QC_KEY_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161731/suppl/"
    "GSE161731_key.csv.gz"
)

COUNTS_FILE = RAW_DIR / "GSE161731_counts.csv.gz"
META_FILE = RAW_DIR / "GSE161731_counts_key.csv.gz"
QC_KEY_FILE = RAW_DIR / "GSE161731_key.csv.gz"

TARGET_COHORTS = ["COVID-19", "CoV other"]
MIN_RAW_LIBRARY_READS = 5_000_000   # NovaSeq S4 target depth = 50M; <5M (<10%) indicates failed run
MIN_RAW_DETECTED_GENES = 12_000     # Normal whole-blood complexity = 15k-25k raw genes; <12k indicates severely degraded library
MIN_COUNT = 10
MIN_SAMPLES = 10  # matches minimum batch x condition group size


def download_if_missing(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[CACHE] Using existing {dest.name} ({dest.stat().st_size:,} bytes)")
        return
    print(f"[DOWNLOAD] Fetching {url} ...")
    urllib.request.urlretrieve(url, dest)
    print(f"[DOWNLOAD] Saved {dest.name} ({dest.stat().st_size:,} bytes)")


def map_ensembl_to_symbol(ensembl_ids: list[str], cache_path: Path | None = None) -> pd.DataFrame:
    """Query MyGene.info API in batches of 1000 (reusing cached mappings when available)."""
    cached_map: dict[str, tuple[str, str]] = {}
    if cache_path and cache_path.exists():
        prev = pd.read_csv(cache_path)
        for _, row in prev.iterrows():
            eid = str(row.get("ensembl_id", ""))
            sym = str(row.get("symbol", eid))
            nm = "" if pd.isna(row.get("name")) else str(row.get("name", ""))
            if eid:
                cached_map[eid] = (sym, nm)

    missing_ids = [eid for eid in ensembl_ids if eid not in cached_map]
    records = [
        {"ensembl_id": eid, "symbol": cached_map[eid][0], "name": cached_map[eid][1]}
        for eid in ensembl_ids
        if eid in cached_map
    ]
    if not missing_ids:
        df = pd.DataFrame(records).drop_duplicates(subset=["ensembl_id"], keep="first")
        mapped = int((df["symbol"] != df["ensembl_id"]).sum())
        print(f"[ANNOTATE] Reused cached HGNC mappings for {mapped:,}/{len(df):,} genes.")
        return df

    url = "https://mygene.info/v3/gene"
    batch_size = 1000
    print(f"[ANNOTATE] Mapping {len(missing_ids):,} uncached Ensembl IDs via MyGene.info ...")
    for i in range(0, len(missing_ids), batch_size):
        chunk = missing_ids[i : i + batch_size]
        try:
            resp = requests.post(
                url,
                data={
                    "ids": ",".join(chunk),
                    "fields": "symbol,name",
                    "species": "human",
                },
                timeout=30,
            )
            resp.raise_for_status()
            data = resp.json()
            for item in data:
                qid = item.get("query", "")
                if item.get("notfound"):
                    records.append({"ensembl_id": qid, "symbol": qid, "name": ""})
                else:
                    sym = item.get("symbol") or qid
                    nm = item.get("name") or ""
                    records.append({"ensembl_id": qid, "symbol": sym, "name": nm})
        except Exception as exc:
            print(f"[WARN] MyGene batch {i}-{i+len(chunk)} failed: {exc}")
            for qid in chunk:
                records.append({"ensembl_id": qid, "symbol": qid, "name": ""})

    df = pd.DataFrame(records).drop_duplicates(subset=["ensembl_id"], keep="first")
    mapped = int((df["symbol"] != df["ensembl_id"]).sum())
    print(f"[ANNOTATE] Mapped {mapped:,}/{len(df):,} genes to HGNC symbols.")
    return df


def main() -> None:
    for d in (RAW_DIR, PROC_DIR, TABLES_DIR):
        d.mkdir(parents=True, exist_ok=True)

    # 1. Download raw GEO files (including official post-QC key.csv.gz for cross-verification)
    download_if_missing(COUNTS_URL, COUNTS_FILE)
    download_if_missing(META_URL, META_FILE)
    download_if_missing(QC_KEY_URL, QC_KEY_FILE)

    # 2. Load raw counts and metadata
    counts = pd.read_csv(COUNTS_FILE, index_col=0)
    counts.columns = counts.columns.astype(str).str.strip()
    counts.index = counts.index.astype(str).str.strip()

    meta = pd.read_csv(META_FILE)
    meta["rna_id"] = meta["rna_id"].astype(str).str.strip()
    meta["subject_id"] = meta["subject_id"].astype(str).str.strip()
    meta["cohort"] = meta["cohort"].astype(str).str.strip()

    n_counts_cols_raw = counts.shape[1]
    n_meta_rows_raw = meta.shape[0]
    n_genes_raw = counts.shape[0]

    # 3. Validate raw integer counts (no NaNs, no negatives, no fractional values)
    assert not counts.isna().any().any(), "NaN values detected in raw count matrix!"
    arr = counts.to_numpy()
    assert (arr >= 0).all(), "Negative values detected in raw count matrix!"
    assert np.allclose(arr, np.round(arr)), "Non-integer values detected in count matrix!"
    counts = counts.round().astype(np.int64)
    print(
        f"[AUDIT] Raw counts verified as non-negative integers: "
        f"{n_genes_raw:,} genes x {n_counts_cols_raw} samples"
    )

    # 4. Align sample IDs between counts and metadata
    common_ids = [sid for sid in meta["rna_id"] if sid in counts.columns]
    unmatched_counts = sorted(set(counts.columns) - set(meta["rna_id"]))
    unmatched_meta = sorted(set(meta["rna_id"]) - set(counts.columns))
    print(
        f"[AUDIT] Matched samples: {len(common_ids)} | "
        f"Unmatched in counts: {len(unmatched_counts)} | "
        f"Unmatched in meta: {len(unmatched_meta)}"
    )

    meta_aligned = meta[meta["rna_id"].isin(common_ids)].copy()

    # 5. Subset to target cohorts (COVID-19 vs CoV other)
    meta_sub = meta_aligned[meta_aligned["cohort"].isin(TARGET_COHORTS)].copy()
    n_sub_before_dedup = len(meta_sub)

    # 6. Fix pseudoreplication: keep 1 earliest/first sample per subject_id
    meta_dedup = meta_sub.drop_duplicates(subset=["subject_id"], keep="first").copy()
    n_pseudorep_removed = n_sub_before_dedup - len(meta_dedup)
    n_unique_pre_qc = len(meta_dedup)
    print(
        f"[AUDIT] Cohort subset ({TARGET_COHORTS}): {n_sub_before_dedup} rows -> "
        f"{n_unique_pre_qc} unique subjects (removed {n_pseudorep_removed} longitudinal pseudoreplicates)"
    )

    # 6b. Library depth & transcriptomic complexity QC gate (cross-verified against GSE161731_key.csv.gz)
    qc_key = pd.read_csv(QC_KEY_FILE)
    official_qc_ids = set(qc_key["rna_id"].astype(str).str.strip())
    raw_sub_counts = counts.loc[:, meta_dedup["rna_id"].tolist()]
    raw_lib_reads = raw_sub_counts.sum(axis=0)
    raw_det_genes = (raw_sub_counts > 0).sum(axis=0)

    low_depth_mask = raw_lib_reads < MIN_RAW_LIBRARY_READS
    low_complex_mask = raw_det_genes < MIN_RAW_DETECTED_GENES
    qc_fail_mask = low_depth_mask | low_complex_mask
    qc_failed_ids = sorted(raw_sub_counts.columns[qc_fail_mask].tolist())
    author_dropped_in_subset = sorted(set(meta_dedup["rna_id"]) - official_qc_ids)
    assert qc_failed_ids == author_dropped_in_subset, (
        f"QC gate ({qc_failed_ids}) diverged from official GSE161731_key.csv.gz exclusions ({author_dropped_in_subset})!"
    )

    qc_failed_details = [
        {
            "rna_id": sid,
            "subject_id": str(meta_dedup.loc[meta_dedup["rna_id"] == sid, "subject_id"].iloc[0]),
            "cohort": str(meta_dedup.loc[meta_dedup["rna_id"] == sid, "cohort"].iloc[0]),
            "batch": f"Batch_{str(meta_dedup.loc[meta_dedup['rna_id'] == sid, 'batch'].iloc[0]).strip()}",
            "raw_total_reads": int(raw_lib_reads.loc[sid]),
            "raw_detected_genes": int(raw_det_genes.loc[sid]),
            "reason": "low_library_depth (<5M reads)" if low_depth_mask.loc[sid] else "low_transcriptomic_complexity (<12k detected genes)",
        }
        for sid in qc_failed_ids
    ]
    meta_dedup = meta_dedup[~meta_dedup["rna_id"].isin(qc_failed_ids)].copy()
    print(
        f"[QC GATE] Excluded {len(qc_failed_ids)} failed-sequencing samples {qc_failed_ids} "
        f"(100% concordant with McClain et al. GSE161731_key.csv.gz) -> {len(meta_dedup)} QC-passed unique subjects"
    )

    # 7. Sanitize factor labels for PyDESeq2 formula compatibility
    meta_dedup["condition"] = meta_dedup["cohort"].map(
        {"COVID-19": "COVID19", "CoV other": "CoV_other"}
    )
    meta_dedup["batch"] = "Batch_" + meta_dedup["batch"].astype(str).str.strip()
    meta_dedup = meta_dedup.set_index("rna_id")

    # 8. Confounding audit (batch x condition contingency table)
    ct = pd.crosstab(meta_dedup["batch"], meta_dedup["condition"])
    print("\n[AUDIT] Batch x Condition contingency table (unique subjects):")
    print(ct)
    odds_ratio, fisher_p = fisher_exact(ct.to_numpy())
    print(f"[AUDIT] Fisher's exact test: OR={odds_ratio:.3f}, p={fisher_p:.4f}")
    assert (ct.to_numpy() > 0).all(), "Zero cell detected: design is completely confounded!"

    # 9. Subset count matrix to deduplicated samples & filter low-count genes
    counts_sub = counts.loc[:, meta_dedup.index]
    keep_mask = (counts_sub >= MIN_COUNT).sum(axis=1) >= MIN_SAMPLES
    counts_filt = counts_sub.loc[keep_mask].copy()
    n_genes_filt = counts_filt.shape[0]
    print(
        f"\n[FILTER] Kept {n_genes_filt:,}/{n_genes_raw:,} genes "
        f"(count >= {MIN_COUNT} in >= {MIN_SAMPLES} samples)"
    )

    # 10. Map Ensembl IDs to HGNC symbols
    sym_df = map_ensembl_to_symbol(counts_filt.index.tolist(), cache_path=PROC_DIR / "ensembl_to_symbol.csv")

    # 11. Save processed artifacts
    counts_filt.to_csv(PROC_DIR / "counts_filtered.csv")
    meta_dedup.to_csv(PROC_DIR / "metadata_clean.csv")
    sym_df.to_csv(PROC_DIR / "ensembl_to_symbol.csv", index=False)

    summary = {
        "geo_accession": "GSE161731",
        "raw_genes": int(n_genes_raw),
        "raw_counts_samples": int(n_counts_cols_raw),
        "raw_meta_rows": int(n_meta_rows_raw),
        "unmatched_counts_cols": unmatched_counts,
        "unmatched_meta_rows": unmatched_meta,
        "target_cohorts": TARGET_COHORTS,
        "samples_before_dedup": int(n_sub_before_dedup),
        "pseudoreplicates_removed": int(n_pseudorep_removed),
        "unique_subjects_pre_qc": int(n_unique_pre_qc),
        "qc_failed_samples_removed": int(len(qc_failed_ids)),
        "qc_failed_sample_ids": qc_failed_ids,
        "qc_failed_details": qc_failed_details,
        "min_raw_library_reads": int(MIN_RAW_LIBRARY_READS),
        "min_raw_detected_genes": int(MIN_RAW_DETECTED_GENES),
        "unique_subjects_final": int(len(meta_dedup)),
        "filtered_genes": int(n_genes_filt),
        "min_count_threshold": int(MIN_COUNT),
        "min_samples_threshold": int(MIN_SAMPLES),
        "contingency_table": ct.to_dict(),
        "fisher_exact_or": round(float(odds_ratio), 4),
        "fisher_exact_p": round(float(fisher_p), 6),
        "hgnc_mapped_genes": int((sym_df["symbol"] != sym_df["ensembl_id"]).sum()),
    }
    with open(TABLES_DIR / "audit_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print("\n[DONE] Saved processed data and results/tables/audit_summary.json")


if __name__ == "__main__":
    main()
