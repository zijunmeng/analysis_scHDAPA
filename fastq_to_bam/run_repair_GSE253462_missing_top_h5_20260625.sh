#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/s1/SHARE/03_scHDAPA}"
GSE="${GSE:-GSE253462}"
RSCRIPT="${RSCRIPT:-/s1/mengzijun/anaconda3/envs/r442/bin/Rscript}"
PYTHON="${PYTHON:-python3}"
LIB_PATH="${LIB_PATH:-/s1/SHARE/01_software/R_442_SeuratV5/library}"
LOG_ROOT="${LOG_ROOT:-${PROJECT_ROOT}/scripts/logs/GSE253462_missing_top_h5_20260625_$(date +%Y%m%d_%H%M%S)}"
TMPDIR="${TMPDIR:-/tmp/GSE253462_missing_top_h5_20260625}"
WRITE_H5="${WRITE_H5:-1}"

export TMPDIR
mkdir -p "$LOG_ROOT" "$TMPDIR"

cd "$PROJECT_ROOT"

echo "============================================================"
echo "GSE253462 missing top-level + multimodal H5 repair"
echo "started_at: $(date '+%F %T')"
echo "host: $(hostname)"
echo "PROJECT_ROOT=$PROJECT_ROOT"
echo "RSCRIPT=$RSCRIPT"
echo "PYTHON=$PYTHON"
echo "TMPDIR=$TMPDIR"
echo "LOG_ROOT=$LOG_ROOT"
echo "WRITE_H5=$WRITE_H5"
echo "============================================================"

ANALYSIS_DB="${PROJECT_ROOT}/analysis/${GSE}/outputs/database"
SUMMARY_DIR="${PROJECT_ROOT}/summary/database/${GSE}"
mkdir -p "$ANALYSIS_DB" "$SUMMARY_DIR"

echo ">>> [1/7] Rebuild GPI from external PolyA counts and rebuild multimodal H5"
"$RSCRIPT" scripts/repair_GSE253462_large_object_outputs_20260625.R \
  --lib_path "$LIB_PATH" \
  --project-root "$PROJECT_ROOT" \
  --gse "$GSE" \
  --write-h5 "$WRITE_H5" \
  > "$LOG_ROOT/01_gpi_h5.log" 2>&1

echo ">>> [2/7] Build PAS heatmap from GPI"
"$RSCRIPT" scripts/generate_pas_heatmap_from_gpi_20260605.R \
  --gse "$GSE" \
  --analysis-root "${PROJECT_ROOT}/analysis" \
  --top-n 100 \
  > "$LOG_ROOT/02_pas_heatmap_from_gpi.log" 2>&1

echo ">>> [3/7] Rebuild RBP/CPA expression from RNA Seurat object"
"$RSCRIPT" scripts/generate_rbp_expression_from_rna_20260605.R \
  --lib_path "$LIB_PATH" \
  --gse "$GSE" \
  --analysis-root "${PROJECT_ROOT}/analysis" \
  --seu-file "${PROJECT_ROOT}/analysis/${GSE}/outputs/rna/seu_annotated_AI_${GSE}.qs" \
  --out "${ANALYSIS_DB}/${GSE}_rbp_expression.csv" \
  > "$LOG_ROOT/03_rbp_expression.log" 2>&1

echo ">>> [4/7] Rebuild sequence profile/logo from PACds"
"$RSCRIPT" scripts/generate_sequence_profile_from_pacds_20260607.R \
  --lib_path "$LIB_PATH" \
  --gse "$GSE" \
  --analysis-root "${PROJECT_ROOT}/analysis" \
  --out-dir "$ANALYSIS_DB" \
  --fig-dir "${PROJECT_ROOT}/analysis/${GSE}/figures/apa" \
  > "$LOG_ROOT/04_sequence_profile_logo.log" 2>&1

echo ">>> [5/7] Merge RNA dotplot + PAS heatmap into celltype_heatmap"
"$PYTHON" - "$PROJECT_ROOT" "$GSE" > "$LOG_ROOT/05_celltype_heatmap_merge.log" 2>&1 <<'PY'
import csv
import sys
from pathlib import Path

root = Path(sys.argv[1])
gse = sys.argv[2]
db = root / "analysis" / gse / "outputs" / "database"
rna = db / f"{gse}_rna_dotplot.csv"
pas = db / f"{gse}_pas_heatmap.csv"
out = db / f"{gse}_celltype_heatmap.csv"

cols = ["study_id", "modality", "comparison", "granularity", "pas_type", "cell_type", "gene", "z_score", "pct_expressed"]

def normalize_rna(row):
    if "CellType" in row:
        return {
            "study_id": gse,
            "modality": "RNA",
            "comparison": "All",
            "granularity": "child",
            "pas_type": "",
            "cell_type": row.get("CellType", ""),
            "gene": row.get("Gene", ""),
            "z_score": row.get("AverageExpressionScaled", ""),
            "pct_expressed": row.get("PercentExpressed", ""),
        }
    return {c: row.get(c, "") for c in cols}

def normalize_pas(row):
    if "modality" not in row:
        return {
            "study_id": row.get("study_id", gse),
            "modality": "APA",
            "comparison": row.get("comparison", ""),
            "granularity": row.get("granularity", ""),
            "pas_type": row.get("pas_type", ""),
            "cell_type": row.get("cell_type", ""),
            "gene": row.get("gene", ""),
            "z_score": row.get("z_score", ""),
            "pct_expressed": row.get("pct_expressed", ""),
        }
    return {c: row.get(c, "") for c in cols}

rows = []
for path, func in [(rna, normalize_rna), (pas, normalize_pas)]:
    if not path.exists():
        print(f"missing source: {path}")
        continue
    with path.open(newline="", encoding="utf-8-sig", errors="ignore") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            rows.append(func(row))

if not rows:
    raise SystemExit("no rows for celltype_heatmap")

with out.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=cols)
    writer.writeheader()
    writer.writerows(rows)
print(f"wrote {out} rows={len(rows)}")
PY

echo ">>> [6/7] Sync analysis -> summary -> warehouse"
cp -f "${ANALYSIS_DB}/${GSE}_"*.csv "$SUMMARY_DIR"/
if [ -f "${ANALYSIS_DB}/${GSE}_sequence_logo.pdf" ]; then
  cp -f "${ANALYSIS_DB}/${GSE}_sequence_logo.pdf" "$SUMMARY_DIR"/
fi

"$PYTHON" scripts/metadata/sync_one_gse_public_outputs_20260621.py \
  --gse "$GSE" \
  --database --coverage --gsm --mechanism --warehouse \
  > "$LOG_ROOT/06_sync_summary_warehouse.log" 2>&1

echo ">>> [7/7] Validate expected outputs"
"$PYTHON" - "$PROJECT_ROOT" "$GSE" > "$LOG_ROOT/07_validate.log" 2>&1 <<'PY'
import csv
import sys
from pathlib import Path

root = Path(sys.argv[1])
gse = sys.argv[2]
summary = root / "summary" / "database" / gse
warehouse = Path("/s1/SHARE/mengzijun/01_project/20_scapadb-project/data_warehouse/raw_csv/summary") / gse
expected = [
    "celltype_heatmap", "gpi_distribution", "pas_heatmap", "rbp_expression",
    "sequence_logo", "sequence_profile",
]

ok = True
for suffix in expected:
    path = summary / f"{gse}_{suffix}.csv"
    exists = path.exists() and path.stat().st_size > 0
    print(f"summary {suffix}: {exists} size={path.stat().st_size if path.exists() else 0}")
    ok = ok and exists

pdf = summary / f"{gse}_sequence_logo.pdf"
print(f"summary sequence_logo.pdf: {pdf.exists()} size={pdf.stat().st_size if pdf.exists() else 0}")
ok = ok and pdf.exists() and pdf.stat().st_size > 0

h5 = summary / "multimodal_h5" / f"{gse}_scHDAPA_multimodal.h5"
print(f"summary h5: {h5.exists()} size={h5.stat().st_size if h5.exists() else 0}")
ok = ok and h5.exists() and h5.stat().st_size > 0

for suffix in expected:
    path = warehouse / f"{gse}_{suffix}.csv"
    exists = path.exists() and path.stat().st_size > 0
    print(f"warehouse {suffix}: {exists} size={path.stat().st_size if path.exists() else 0}")
    ok = ok and exists

wh5 = warehouse / "multimodal_h5" / f"{gse}_scHDAPA_multimodal.h5"
print(f"warehouse h5: {wh5.exists()} size={wh5.stat().st_size if wh5.exists() else 0}")
ok = ok and wh5.exists() and wh5.stat().st_size > 0

gsm = summary / "gsm" / "GSM8021026"
missing_gsm = []
for suffix in ["pac_stats", "pas_distribution", "gpi_distribution", "pas_heatmap", "celltype_correlation", "sequence_profile", "sequence_logo"]:
    p = gsm / f"GSM8021026_{suffix}.csv"
    if not (p.exists() and p.stat().st_size > 0):
        missing_gsm.append(suffix)
print("GSM8021026 unresolved_missing:", ",".join(missing_gsm) if missing_gsm else "none")
if missing_gsm:
    note = summary / "GSE253462_GSM8021026_APA_unavailable_note.txt"
    note.write_text(
        "GSM8021026 lacks source APA.notails.onestep/scAPAtrapData.rda; APA-dependent GSM tables "
        + ",".join(missing_gsm)
        + " cannot be truthfully regenerated from RNA-only input.\n",
        encoding="utf-8",
    )
    print(f"wrote note: {note}")

if not ok:
    raise SystemExit("validation failed")
PY

echo "============================================================"
echo "finished_at: $(date '+%F %T')"
echo "logs: $LOG_ROOT"
echo "============================================================"
