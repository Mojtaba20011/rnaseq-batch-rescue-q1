"""
run_pipeline.py
Cross-platform unified pipeline runner for rnaseq-batch-rescue-q1 (GSE161731).

Logical execution order:
  01_fetch_and_audit.py                -> Ingestion, pseudorep & library QC (n=95)
  02_qc_and_pca.py                     -> Library metrics, clean PCA & Fig 1
  03_deseq2_comparison.py              -> Model A (~cond) vs Model B (~batch+cond), Figs 2-3
  04b_clinical_hypothesis_and_sexcheck.py -> Sex-check, cut 4 contaminations (n=91), clean Model C & Fig 5
  04_pathway_enrichment.py             -> 10k-perm Wald-ranked GSEA (Model B & Model C) + Fig 4
  05_build_report.py                   -> Standalone audited HTML report

Usage:
  python run_pipeline.py               # Run all stages end-to-end
  python run_pipeline.py --skip-fetch  # Skip Stage 01 if processed data already exist
"""

import argparse
import ctypes
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC_DIR = ROOT / "src"
PROC_DIR = ROOT / "data" / "processed"

STAGES = [
    ("01_fetch_and_audit.py", "Stage 01: GEO Ingestion, Pseudorep & Library QC"),
    ("02_qc_and_pca.py", "Stage 02: Library Audit, Clean PCA & Fig 1"),
    ("03_deseq2_comparison.py", "Stage 03: PyDESeq2 Model A vs Model B & Figs 2-3"),
    ("04b_clinical_hypothesis_and_sexcheck.py", "Stage 04b: Sex-Check, Clean Model C (n=91) & Fig 5"),
    ("04_pathway_enrichment.py", "Stage 04: 10k-Perm GSEA (Model B & Clean C) & Fig 4"),
    ("05_build_report.py", "Stage 05: Standalone Audited HTML Report"),
]


def get_peak_ram_mb() -> float | None:
    """Return peak RSS/working-set of self (and children on POSIX) in MB."""
    if sys.platform == "win32":
        class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
            _fields_ = [
                ("cb", ctypes.c_ulong),
                ("PageFaultCount", ctypes.c_ulong),
                ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t),
            ]

        counters = PROCESS_MEMORY_COUNTERS()
        counters.cb = ctypes.sizeof(counters)
        handle = ctypes.windll.kernel32.GetCurrentProcess()
        if ctypes.windll.psapi.GetProcessMemoryInfo(handle, ctypes.byref(counters), counters.cb):
            return counters.PeakWorkingSetSize / (1024.0 * 1024.0)
        return None

    try:
        import resource

        usage = resource.getrusage(resource.RUSAGE_CHILDREN)
        rss = usage.ru_maxrss
        # macOS reports bytes; Linux reports kilobytes
        if sys.platform == "darwin":
            return rss / (1024.0 * 1024.0)
        return rss / 1024.0
    except Exception:
        return None


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the rnaseq-batch-rescue-q1 pipeline end-to-end.")
    parser.add_argument(
        "--skip-fetch",
        action="store_true",
        help="Skip Stage 01 if data/processed/counts_filtered.csv and metadata_clean.csv already exist.",
    )
    args = parser.parse_args()

    t_total = time.perf_counter()
    print("=" * 72)
    print("rnaseq-batch-rescue-q1 (v1.1.0) — Unified Pipeline Runner")
    print(f"Python: {sys.executable}")
    print("=" * 72)

    stage_times: list[tuple[str, float]] = []
    for script_name, desc in STAGES:
        if args.skip_fetch and script_name == "01_fetch_and_audit.py":
            req = [PROC_DIR / "counts_filtered.csv", PROC_DIR / "metadata_clean.csv", PROC_DIR / "ensembl_to_symbol.csv"]
            if all(p.exists() for p in req):
                print(f"\n[SKIP] {desc} (--skip-fetch enabled and processed files exist)")
                continue

        script_path = SRC_DIR / script_name
        print(f"\n>>> {desc} ({script_name})")
        t0 = time.perf_counter()
        subprocess.run([sys.executable, str(script_path)], cwd=str(ROOT), check=True)
        elapsed = time.perf_counter() - t0
        stage_times.append((script_name, elapsed))
        print(f"<<< Finished {script_name} in {elapsed:.2f}s")

    total_elapsed = time.perf_counter() - t_total
    print("\n" + "=" * 72)
    print("Pipeline completed successfully.")
    for sname, dt in stage_times:
        print(f"  - {sname:<42s} {dt:7.2f}s")
    print(f"  TOTAL WALL-CLOCK TIME:                     {total_elapsed:7.2f}s ({total_elapsed / 60.0:.2f} min)")
    peak_mb = get_peak_ram_mb()
    if peak_mb is not None:
        print(f"  PEAK MEMORY ({'runner' if sys.platform == 'win32' else 'max child RSS'}):{'':22s} {peak_mb:7.1f} MB")
    print("=" * 72)


if __name__ == "__main__":
    main()
