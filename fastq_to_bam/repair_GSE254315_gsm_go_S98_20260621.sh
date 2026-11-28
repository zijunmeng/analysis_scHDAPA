#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
GSE="GSE254315"
GSM="GSM"
RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
LIB_PATH="/s1/SHARE/01_software/R_442_SeuratV5/library"
LOG_ROOT="${LOG_ROOT:-${PROJECT_ROOT}/scripts/logs/GSE254315_gsm_go_S98_20260621_$(date +%Y%m%d_%H%M%S)}"
WAREHOUSE="/s1/SHARE/mengzijun/01_project/20_scapadb-project/data_warehouse/raw_csv/summary"

mkdir -p "$LOG_ROOT/backup"
cd "$PROJECT_ROOT"

echo "[$(date '+%F %T')] ${GSE}/${GSM} GSM GO/KEGG parent repair start"
"$RSCRIPT" scripts/gsm_analysis/repair_gsm_go_enrichment.R \
  --lib_path "$LIB_PATH" \
  --gse "$GSE" \
  --gsm "$GSM" \
  --kegg_cache scripts/gsm_analysis/kegg_hsa_cache.rds \
  --backup_dir "$LOG_ROOT/backup"

mkdir -p "${WAREHOUSE}/${GSE}/gsm/${GSM}"
cp -p \
  "summary/database/${GSE}/gsm/${GSM}/${GSM}_go_enrichment.csv" \
  "${WAREHOUSE}/${GSE}/gsm/${GSM}/${GSM}_go_enrichment.csv"

echo "[$(date '+%F %T')] ${GSE}/${GSM} GSM GO/KEGG parent repair done"
