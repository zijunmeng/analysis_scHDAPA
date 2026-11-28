#!/usr/bin/env python3
"""Repair GSM-level core CSV exports for selected GSEs.

The QC definition intentionally excludes rna_dotplot. A GSM is "core complete"
only when all 13 required CSV modules are present and non-empty under
summary/database/<GSE>/gsm/<GSM>/.
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path


PROJECT_ROOT = Path("/s1/SHARE/03_scHDAPA")
ANALYSIS_ROOT = PROJECT_ROOT / "analysis"
SUMMARY_ROOT = PROJECT_ROOT / "summary" / "database"
WAREHOUSE_ROOT = Path("/s1/SHARE/mengzijun/01_project/20_scapadb-project/data_warehouse/raw_csv/summary")

GSM_REQUIRED_MODULES = [
    "celltype_composition",
    "qc_summary",
    "pdui_stats",
    "pac_stats",
    "pas_distribution",
    "gpi_distribution",
    "pas_heatmap",
    "celltype_correlation",
    "apa_glm",
    "rbp_expression",
    "sequence_profile",
    "sequence_logo",
    "go_enrichment",
]


@dataclass
class RepairResult:
    gse: str
    expected_gsm_count: int
    incomplete_before: int
    completed_by_presync: int
    attempted_gsm_count: int
    r_exit: int | str
    incomplete_after: int
    status: str
    missing_after: str
    log_file: str


def read_gse_list(path: Path) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        gse = line.split()[0]
        if gse.startswith("GSE") and gse not in seen:
            seen.add(gse)
            out.append(gse)
    return out


def extract_gsm(value: str) -> str:
    match = re.search(r"GSM\d+", value or "")
    return match.group(0) if match else ""


def expected_gsms_from_apainfo(gse: str) -> list[str]:
    candidates = [
        SUMMARY_ROOT / gse / f"{gse}_APAinfo.csv",
        ANALYSIS_ROOT / gse / "outputs" / "database" / f"{gse}_APAinfo.csv",
    ]
    fields = ["orig.ident", "GSM", "gsm", "gsm_id", "Sample_ID", "sample_id", "sample", "Sample"]
    seen: set[str] = set()
    out: list[str] = []
    for path in candidates:
        if not path.is_file() or path.stat().st_size == 0:
            continue
        with path.open(newline="", errors="replace") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                gsm = ""
                for field in fields:
                    if field in row:
                        gsm = extract_gsm(row.get(field, ""))
                        if gsm:
                            break
                if gsm and gsm not in seen:
                    seen.add(gsm)
                    out.append(gsm)
        if out:
            return out
    return out


def expected_gsms_from_dirs(gse: str) -> list[str]:
    roots = [
        SUMMARY_ROOT / gse / "gsm",
        ANALYSIS_ROOT / gse / "outputs" / "database" / "gsm",
    ]
    seen: set[str] = set()
    out: list[str] = []
    for root in roots:
        if not root.is_dir():
            continue
        for child in sorted(root.iterdir()):
            if child.is_dir() and child.name.startswith("GSM") and child.name not in seen:
                seen.add(child.name)
                out.append(child.name)
    return out


def expected_gsms(gse: str) -> list[str]:
    return expected_gsms_from_apainfo(gse) or expected_gsms_from_dirs(gse)


def gsm_dir(root_kind: str, gse: str, gsm: str) -> Path:
    if root_kind == "summary":
        return SUMMARY_ROOT / gse / "gsm" / gsm
    if root_kind == "analysis":
        return ANALYSIS_ROOT / gse / "outputs" / "database" / "gsm" / gsm
    if root_kind == "warehouse":
        return WAREHOUSE_ROOT / gse / "gsm" / gsm
    raise ValueError(root_kind)


def module_ok(root_kind: str, gse: str, gsm: str, module: str) -> bool:
    path = gsm_dir(root_kind, gse, gsm) / f"{gsm}_{module}.csv"
    return path.is_file() and path.stat().st_size > 0


def missing_modules(root_kind: str, gse: str, gsm: str) -> list[str]:
    return [module for module in GSM_REQUIRED_MODULES if not module_ok(root_kind, gse, gsm, module)]


def incomplete_gsms(root_kind: str, gse: str, gsms: list[str]) -> dict[str, list[str]]:
    return {gsm: miss for gsm in gsms if (miss := missing_modules(root_kind, gse, gsm))}


def copy_gsm_dir(gse: str, gsm: str, dst_kind: str, create_warehouse: bool = False) -> bool:
    src = gsm_dir("analysis", gse, gsm)
    dst = gsm_dir(dst_kind, gse, gsm)
    if not src.is_dir():
        return False
    if dst_kind == "warehouse" and not create_warehouse and not (WAREHOUSE_ROOT / gse).is_dir():
        return False
    dst.mkdir(parents=True, exist_ok=True)
    copied = False
    for path in src.glob("*.csv"):
        if path.name.endswith("_rna_dotplot.csv"):
            continue
        target = dst / path.name
        shutil.copy2(path, target)
        copied = True
    return copied


def env_for_rscript(rscript: Path) -> dict[str, str]:
    env = os.environ.copy()
    conda_lib = rscript.resolve().parent.parent / "lib"
    if conda_lib.is_dir():
        env["LD_LIBRARY_PATH"] = f"{conda_lib}:{env.get('LD_LIBRARY_PATH', '')}"
    return env


def run_r_worker(
    gse: str,
    gsms: list[str],
    rscript: Path,
    lib_path: Path,
    log_file: Path,
) -> int:
    cmd = [
        str(rscript),
        "scripts/gsm_analysis/gsm_full_export_worker.R",
        "--lib_path",
        str(lib_path),
        "--gse",
        gse,
        "--workdir",
        str(ANALYSIS_ROOT),
        "--gsm",
        ",".join(gsms),
        "--skip_rna_dotplot",
    ]
    log_file.parent.mkdir(parents=True, exist_ok=True)
    with log_file.open("w") as handle:
        handle.write(f"[{datetime.now().isoformat(timespec='seconds')}] CMD: {' '.join(cmd)}\n")
        handle.flush()
        proc = subprocess.run(cmd, cwd=PROJECT_ROOT, env=env_for_rscript(rscript), stdout=handle, stderr=subprocess.STDOUT)
    return proc.returncode


def repair_one(args: argparse.Namespace, gse: str) -> RepairResult:
    gsms = expected_gsms(gse)
    log_file = args.log_dir / f"{gse}.gsm_core_repair.log"
    if not gsms:
        return RepairResult(gse, 0, 0, 0, 0, "NA", 0, "no_expected_gsm", "", str(log_file))

    before = incomplete_gsms("summary", gse, gsms)
    presync_done = 0
    for gsm in list(before):
        if not missing_modules("analysis", gse, gsm):
            if args.apply:
                copy_gsm_dir(gse, gsm, "summary")
                if args.sync_warehouse:
                    copy_gsm_dir(gse, gsm, "warehouse", create_warehouse=args.create_warehouse)
            presync_done += 1

    after_presync = incomplete_gsms("summary", gse, gsms)
    targets = sorted(after_presync)
    r_exit: int | str = "skipped"
    if targets and args.apply:
        r_exit = run_r_worker(gse, targets, args.rscript, args.lib_path, log_file)
        for gsm in targets:
            copy_gsm_dir(gse, gsm, "summary")
            if args.sync_warehouse:
                copy_gsm_dir(gse, gsm, "warehouse", create_warehouse=args.create_warehouse)
    elif not args.apply:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        with log_file.open("w") as handle:
            handle.write("DRY RUN\n")
            handle.write(f"targets={','.join(targets)}\n")

    final = incomplete_gsms("summary", gse, gsms)
    if not final:
        status = "ok"
    elif r_exit not in {0, "skipped"}:
        status = "worker_failed"
    else:
        status = "partial"
    missing_after = ";".join(f"{gsm}:{'|'.join(miss)}" for gsm, miss in sorted(final.items()))
    return RepairResult(
        gse=gse,
        expected_gsm_count=len(gsms),
        incomplete_before=len(before),
        completed_by_presync=presync_done,
        attempted_gsm_count=len(targets),
        r_exit=r_exit,
        incomplete_after=len(final),
        status=status,
        missing_after=missing_after,
        log_file=str(log_file),
    )


def write_results(path: Path, results: list[RepairResult]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(RepairResult.__dataclass_fields__.keys()))
        writer.writeheader()
        for result in results:
            writer.writerow(result.__dict__)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gse-list", type=Path, required=True)
    parser.add_argument("--log-dir", type=Path, required=True)
    parser.add_argument("--rscript", type=Path, default=Path("/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"))
    parser.add_argument("--lib-path", type=Path, default=Path("/s1/SHARE/01_software/R_442_SeuratV5/library"))
    parser.add_argument("--parallel", type=int, default=1)
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--sync-warehouse", action="store_true")
    parser.add_argument("--create-warehouse", action="store_true")
    args = parser.parse_args()

    args.log_dir.mkdir(parents=True, exist_ok=True)
    gses = read_gse_list(args.gse_list)
    print(f"GSE_LIST={args.gse_list}")
    print(f"N_GSE={len(gses)}")
    print(f"APPLY={args.apply}")
    print(f"PARALLEL={args.parallel}")

    results: list[RepairResult] = []
    with ThreadPoolExecutor(max_workers=max(1, args.parallel)) as pool:
        futures = {pool.submit(repair_one, args, gse): gse for gse in gses}
        for future in as_completed(futures):
            result = future.result()
            results.append(result)
            print(
                f"[{result.gse}] status={result.status} "
                f"before={result.incomplete_before} attempted={result.attempted_gsm_count} "
                f"after={result.incomplete_after} r_exit={result.r_exit}",
                flush=True,
            )

    results.sort(key=lambda x: x.gse)
    write_results(args.log_dir / "gsm_core_repair_audit.csv", results)
    ok = sum(r.status == "ok" for r in results)
    partial = sum(r.status != "ok" for r in results)
    print(f"FINISHED ok={ok} not_ok={partial} audit={args.log_dir / 'gsm_core_repair_audit.csv'}")
    return 0 if partial == 0 else 2


if __name__ == "__main__":
    raise SystemExit(main())
