#!/usr/bin/env python3
"""Repair selected GSE-level CSV files in summary/database.

This script is intentionally narrow: it only rebuilds missing top-level CSVs
from existing analysis outputs and never touches GSM directories or S1/S2/S4
objects. Existing files are backed up before replacement when --apply is used.
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import subprocess
from datetime import datetime
from pathlib import Path


ROOT = Path("/s1/SHARE/03_scHDAPA")
ANALYSIS = ROOT / "analysis"
SUMMARY = ROOT / "summary/database"
LOG_BASE = ROOT / "scripts/logs"
RSCRIPT_DEFAULT = "/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"

RUD_GPI_GSES = ["GSE261140", "GSE147989"]
GPI_TO_PAS_HEATMAP_GSES = ["GSE261140", "GSE147989", "GSE213047", "GSE298838"]
MERGE_HEATMAP_GSES = [
    "GSE261140",
    "GSE147989",
    "GSE213047",
    "GSE298838",
    "GSE244031",
    "GSE290798",
    "GSE156405",
]
STEP4_LIGHT_GSES = ["GSE213047"]
FALLBACK_PAS_DISTRIBUTION_GSES = ["GSE213047"]
EMPTY_GLOBAL_SCATTER_GSES = ["GSE213047"]

CELLTYPE_HEATMAP_COLUMNS = [
    "study_id",
    "modality",
    "comparison",
    "granularity",
    "pas_type",
    "cell_type",
    "gene",
    "z_score",
    "pct_expressed",
]
GPI_COLUMNS = ["study_id", "comparison", "granularity", "gene", "cell_type", "gpi_value"]
PAS_DISTRIBUTION_COLUMNS = ["study_id", "comparison", "granularity", "pas_type", "count"]
GLOBAL_SCATTER_COLUMNS = [
    "study_id",
    "gene_symbol",
    "log2_dpas",
    "log2_ppas",
    "comparison",
    "group",
    "significance",
    "p_value",
    "p_adj",
]


def data_rows(path: Path) -> int:
    if not path.exists():
        return -1
    with path.open(encoding="utf-8", errors="ignore") as handle:
        return max(sum(1 for _ in handle) - 1, 0)


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def backup_existing(path: Path, backup_root: Path, dry_run: bool) -> str:
    if not path.exists():
        return ""
    backup = backup_root / path.relative_to(ROOT)
    if not dry_run:
        ensure_dir(backup.parent)
        shutil.copy2(path, backup)
    return str(backup.relative_to(ROOT))


def copy_to_summary(gse: str, filename: str, backup_root: Path, dry_run: bool) -> dict[str, str]:
    src = ANALYSIS / gse / "outputs/database" / filename
    dst = SUMMARY / gse / filename
    row = {
        "study_id": gse,
        "action": "copy_to_summary",
        "file": filename,
        "status": "planned" if dry_run else "applied",
        "rows": str(data_rows(src)),
        "backup": "",
        "message": "",
    }
    if not src.exists():
        row["status"] = "missing_source"
        row["message"] = str(src.relative_to(ROOT))
        return row
    row["backup"] = backup_existing(dst, backup_root, dry_run)
    if not dry_run:
        ensure_dir(dst.parent)
        shutil.copy2(src, dst)
    return row


def write_csv_atomic(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    ensure_dir(path.parent)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def build_gpi_from_rud(gse: str, backup_root: Path, dry_run: bool) -> list[dict[str, str]]:
    rud = ANALYSIS / gse / "outputs/apa" / f"scAPAtrap_RUD_{gse}.csv"
    out_analysis = ANALYSIS / gse / "outputs/database" / f"{gse}_gpi_distribution.csv"
    out_summary = SUMMARY / gse / f"{gse}_gpi_distribution.csv"
    action_rows: list[dict[str, str]] = []
    if not rud.exists():
        return [{
            "study_id": gse,
            "action": "build_gpi_from_rud",
            "file": f"{gse}_gpi_distribution.csv",
            "status": "missing_source",
            "rows": "0",
            "backup": "",
            "message": str(rud.relative_to(ROOT)),
        }]

    out_rows: list[dict[str, str]] = []
    with rud.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        cell_types = header[1:]
        for raw in reader:
            if not raw:
                continue
            gene = raw[0]
            if not gene:
                continue
            for cell_type, value in zip(cell_types, raw[1:]):
                if value == "" or value.upper() == "NA":
                    continue
                out_rows.append({
                    "study_id": gse,
                    "comparison": "All",
                    "granularity": "child",
                    "gene": gene,
                    "cell_type": cell_type,
                    "gpi_value": value,
                })

    for path, label in [(out_analysis, "write_analysis_gpi"), (out_summary, "write_summary_gpi")]:
        backup = backup_existing(path, backup_root, dry_run)
        if not dry_run:
            write_csv_atomic(path, out_rows, GPI_COLUMNS)
        action_rows.append({
            "study_id": gse,
            "action": label,
            "file": path.name,
            "status": "planned" if dry_run else "applied",
            "rows": str(len(out_rows)),
            "backup": backup,
            "message": str(rud.relative_to(ROOT)),
        })
    return action_rows


def run_rscript(args: list[str], log_path: Path, dry_run: bool) -> tuple[int, str]:
    if dry_run:
        return 0, "dry_run"
    ensure_dir(log_path.parent)
    with log_path.open("w", encoding="utf-8") as log:
        proc = subprocess.run(args, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, text=True)
    return proc.returncode, str(log_path.relative_to(ROOT))


def build_pas_heatmap_from_gpi(gse: str, rscript: str, log_dir: Path, backup_root: Path, dry_run: bool) -> list[dict[str, str]]:
    out = ANALYSIS / gse / "outputs/database" / f"{gse}_pas_heatmap.csv"
    backup = backup_existing(out, backup_root, dry_run)
    cmd = [
        rscript,
        str(ROOT / "scripts/generate_pas_heatmap_from_gpi_20260605.R"),
        "--gse",
        gse,
        "--analysis-root",
        str(ANALYSIS),
    ]
    rc, message = run_rscript(cmd, log_dir / f"{gse}_pas_heatmap_from_gpi.log", dry_run)
    status = "planned" if dry_run else ("applied" if rc == 0 and out.exists() else "failed")
    rows = "0" if dry_run else str(data_rows(out))
    result = [{
        "study_id": gse,
        "action": "build_pas_heatmap_from_gpi",
        "file": out.name,
        "status": status,
        "rows": rows,
        "backup": backup,
        "message": message,
    }]
    result.append(copy_to_summary(gse, out.name, backup_root, dry_run))
    return result


def normalize_rna_row(row: dict[str, str], gse: str) -> dict[str, str]:
    if "modality" in row and "z_score" in row:
        return {col: row.get(col, "") for col in CELLTYPE_HEATMAP_COLUMNS}
    return {
        "study_id": row.get("study_id", gse),
        "modality": "RNA",
        "comparison": row.get("comparison", "All"),
        "granularity": row.get("granularity", "child"),
        "pas_type": row.get("pas_type", ""),
        "cell_type": row.get("cell_type", row.get("CellType", "")),
        "gene": row.get("gene", row.get("Gene", "")),
        "z_score": row.get("z_score", row.get("AverageExpressionScaled", "")),
        "pct_expressed": row.get("pct_expressed", row.get("PercentExpressed", "")),
    }


def normalize_pas_row(row: dict[str, str], gse: str) -> dict[str, str]:
    if "modality" in row and "pct_expressed" in row:
        return {col: row.get(col, "") for col in CELLTYPE_HEATMAP_COLUMNS}
    return {
        "study_id": row.get("study_id", gse),
        "modality": "APA",
        "comparison": row.get("comparison", "All"),
        "granularity": row.get("granularity", "child"),
        "pas_type": row.get("pas_type", ""),
        "cell_type": row.get("cell_type", ""),
        "gene": row.get("gene", ""),
        "z_score": row.get("z_score", ""),
        "pct_expressed": row.get("pct_expressed", ""),
    }


def read_normalized(path: Path, gse: str, kind: str) -> list[dict[str, str]]:
    if not path.exists():
        return []
    rows: list[dict[str, str]] = []
    with path.open(newline="", encoding="utf-8-sig", errors="ignore") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            if kind == "rna":
                rows.append(normalize_rna_row(row, gse))
            else:
                rows.append(normalize_pas_row(row, gse))
    return rows


def merge_celltype_heatmap(gse: str, backup_root: Path, dry_run: bool) -> list[dict[str, str]]:
    db = ANALYSIS / gse / "outputs/database"
    rna = db / f"{gse}_rna_dotplot.csv"
    pas = db / f"{gse}_pas_heatmap.csv"
    out_analysis = db / f"{gse}_celltype_heatmap.csv"
    out_summary = SUMMARY / gse / f"{gse}_celltype_heatmap.csv"

    rows = read_normalized(rna, gse, "rna") + read_normalized(pas, gse, "pas")
    if not rows:
        return [{
            "study_id": gse,
            "action": "merge_celltype_heatmap",
            "file": out_analysis.name,
            "status": "missing_source",
            "rows": "0",
            "backup": "",
            "message": f"rna={rna.exists()} pas={pas.exists()}",
        }]

    result: list[dict[str, str]] = []
    for path, label in [(out_analysis, "write_analysis_celltype_heatmap"), (out_summary, "write_summary_celltype_heatmap")]:
        backup = backup_existing(path, backup_root, dry_run)
        if not dry_run:
            write_csv_atomic(path, rows, CELLTYPE_HEATMAP_COLUMNS)
        result.append({
            "study_id": gse,
            "action": label,
            "file": path.name,
            "status": "planned" if dry_run else "applied",
            "rows": str(len(rows)),
            "backup": backup,
            "message": "",
        })
    return result


def read_unique_values(path: Path, column: str) -> list[str]:
    if not path.exists():
        return []
    values: list[str] = []
    seen: set[str] = set()
    with path.open(newline="", encoding="utf-8-sig", errors="ignore") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            value = row.get(column, "")
            if value and value not in seen:
                values.append(value)
                seen.add(value)
    return values


def pac_gene(pac_id: str) -> str:
    return re.split(r"_[+-]_", pac_id, maxsplit=1)[0] or pac_id


def build_pas_distribution_from_counts(gse: str, backup_root: Path, dry_run: bool) -> list[dict[str, str]]:
    counts = ANALYSIS / gse / "outputs/apa" / f"scAPAtrap_counts_{gse}.csv"
    pac_stats = ANALYSIS / gse / "outputs/database" / f"{gse}_pac_stats.csv"
    out_analysis = ANALYSIS / gse / "outputs/database" / f"{gse}_pas_distribution.csv"
    out_summary = SUMMARY / gse / f"{gse}_pas_distribution.csv"
    if not counts.exists():
        return [{
            "study_id": gse,
            "action": "build_pas_distribution_from_counts",
            "file": out_analysis.name,
            "status": "missing_source",
            "rows": "0",
            "backup": "",
            "message": str(counts.relative_to(ROOT)),
        }]

    gene_pac_counts: dict[str, int] = {}
    with counts.open(newline="", encoding="utf-8-sig", errors="ignore") as handle:
        reader = csv.reader(handle)
        next(reader, None)
        for row in reader:
            if not row:
                continue
            try:
                expressed = any(float(value or 0) > 0 for value in row[1:])
            except ValueError:
                expressed = False
            if expressed:
                gene = pac_gene(row[0])
                gene_pac_counts[gene] = gene_pac_counts.get(gene, 0) + 1

    type_counts = {"1 PAS": 0, "2 PAS": 0, "3 PAS": 0, "4+ PAS": 0}
    for n_pacs in gene_pac_counts.values():
        if n_pacs == 1:
            type_counts["1 PAS"] += 1
        elif n_pacs == 2:
            type_counts["2 PAS"] += 1
        elif n_pacs == 3:
            type_counts["3 PAS"] += 1
        else:
            type_counts["4+ PAS"] += 1

    comparisons = read_unique_values(pac_stats, "comparison") or ["All"]
    granularities = read_unique_values(pac_stats, "granularity") or ["child", "parent"]
    rows: list[dict[str, str]] = []
    for comparison in comparisons:
        for granularity in granularities:
            for pas_type in ["1 PAS", "2 PAS", "3 PAS", "4+ PAS"]:
                rows.append({
                    "study_id": gse,
                    "comparison": comparison,
                    "granularity": granularity,
                    "pas_type": pas_type,
                    "count": str(type_counts[pas_type]),
                })

    result: list[dict[str, str]] = []
    for path, label in [(out_analysis, "write_analysis_pas_distribution"), (out_summary, "write_summary_pas_distribution")]:
        backup = backup_existing(path, backup_root, dry_run)
        if not dry_run:
            write_csv_atomic(path, rows, PAS_DISTRIBUTION_COLUMNS)
        result.append({
            "study_id": gse,
            "action": label,
            "file": path.name,
            "status": "planned" if dry_run else "applied",
            "rows": str(len(rows)),
            "backup": backup,
            "message": str(counts.relative_to(ROOT)),
        })
    return result


def write_empty_global_scatter(gse: str, backup_root: Path, dry_run: bool) -> list[dict[str, str]]:
    out_analysis = ANALYSIS / gse / "outputs/database" / f"{gse}_global_scatter.csv"
    out_summary = SUMMARY / gse / f"{gse}_global_scatter.csv"
    result: list[dict[str, str]] = []
    for path, label in [(out_analysis, "write_analysis_empty_global_scatter"), (out_summary, "write_summary_empty_global_scatter")]:
        backup = backup_existing(path, backup_root, dry_run)
        if not dry_run:
            write_csv_atomic(path, [], GLOBAL_SCATTER_COLUMNS)
        result.append({
            "study_id": gse,
            "action": label,
            "file": path.name,
            "status": "planned" if dry_run else "applied",
            "rows": "0",
            "backup": backup,
            "message": "no usable dPAS/pPAS scatter rows; header-only empty-state",
        })
    return result


def run_step4_light(gse: str, rscript: str, log_dir: Path, backup_root: Path, dry_run: bool) -> list[dict[str, str]]:
    temp_out = log_dir / "step4_light_outputs" / gse
    cmd = [
        rscript,
        str(ROOT / "scripts/templates/apa/04_export_cell_type_specificity.R"),
        "--dataset",
        gse,
        "--workdir",
        str(ANALYSIS),
        "--output_dir",
        str(temp_out),
        "--celltype_column",
        "AI_Parent",
        "--disease_column",
        "std_Disease_State",
        "--go_top_n",
        "5",
    ]
    rc, message = run_rscript(cmd, log_dir / f"{gse}_step4_light.log", dry_run)
    status = "planned" if dry_run else ("applied" if rc == 0 else "failed")
    rows = [{
        "study_id": gse,
        "action": "run_step4_light_temp",
        "file": str(temp_out.relative_to(ROOT)),
        "status": status,
        "rows": "",
        "backup": "",
        "message": message,
    }]
    for name in ["pas_distribution", "global_scatter"]:
        src = temp_out / f"{gse}_{name}.csv"
        dst_analysis = ANALYSIS / gse / "outputs/database" / src.name
        dst_summary = SUMMARY / gse / src.name
        for dst, label in [(dst_analysis, f"copy_analysis_{name}"), (dst_summary, f"copy_summary_{name}")]:
            backup = backup_existing(dst, backup_root, dry_run)
            if not dry_run and src.exists():
                ensure_dir(dst.parent)
                shutil.copy2(src, dst)
            rows.append({
                "study_id": gse,
                "action": label,
                "file": src.name,
                "status": "planned" if dry_run else ("applied" if src.exists() else "missing_temp_output"),
                "rows": "0" if dry_run else str(data_rows(src)),
                "backup": backup,
                "message": "" if src.exists() or dry_run else str(src.relative_to(ROOT)),
            })
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="Write repaired files. Default is dry-run.")
    parser.add_argument("--rscript", default=RSCRIPT_DEFAULT)
    parser.add_argument("--log-dir", type=Path, default=None)
    args = parser.parse_args()

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_dir = args.log_dir or LOG_BASE / f"top_level_csv_repair_20260615_{stamp}"
    log_dir = log_dir.resolve()
    backup_root = log_dir / "backup"
    ensure_dir(log_dir)

    dry_run = not args.apply
    actions: list[dict[str, str]] = []

    for gse in RUD_GPI_GSES:
        actions.extend(build_gpi_from_rud(gse, backup_root, dry_run))

    for gse in GPI_TO_PAS_HEATMAP_GSES:
        actions.extend(build_pas_heatmap_from_gpi(gse, args.rscript, log_dir, backup_root, dry_run))

    for gse in MERGE_HEATMAP_GSES:
        actions.extend(merge_celltype_heatmap(gse, backup_root, dry_run))

    for gse in STEP4_LIGHT_GSES:
        if dry_run:
            actions.extend(run_step4_light(gse, args.rscript, log_dir, backup_root, dry_run))

    for gse in FALLBACK_PAS_DISTRIBUTION_GSES:
        actions.extend(build_pas_distribution_from_counts(gse, backup_root, dry_run))

    for gse in EMPTY_GLOBAL_SCATTER_GSES:
        actions.extend(write_empty_global_scatter(gse, backup_root, dry_run))

    action_file = log_dir / ("actions.apply.csv" if args.apply else "actions.dryrun.csv")
    write_csv_atomic(
        action_file,
        actions,
        ["study_id", "action", "file", "status", "rows", "backup", "message"],
    )
    print(f"Mode: {'apply' if args.apply else 'dry-run'}")
    print(f"Log dir: {log_dir}")
    print(f"Actions: {action_file}")
    for row in actions:
        print("\t".join([row["study_id"], row["action"], row["file"], row["status"], row["rows"], row["message"]]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
