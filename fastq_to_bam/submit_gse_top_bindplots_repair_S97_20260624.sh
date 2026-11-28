#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
STAMP="gse_top_bindplots_repair_S97_20260624_$(date +%Y%m%d_%H%M%S)"
LOG_ROOT="${PROJECT_ROOT}/scripts/logs/${STAMP}"
mkdir -p "$LOG_ROOT"
cd "$PROJECT_ROOT"

setsid bash -lc "
  cd '$PROJECT_ROOT'
  env \
    GSE_LIST='$PROJECT_ROOT/scripts/gse_id_dir/gse_top_bindplots_repair_20260624.txt' \
    RSCRIPT=/s1/mengzijun/anaconda3/envs/r442/bin/Rscript \
    LIB_PATH=/s1/SHARE/01_software/R_442_SeuratV5/library \
    LOG_ROOT='$LOG_ROOT' \
    SYNC_PUBLIC=1 \
    bash scripts/run_gse_top_bindplots_repair_20260624.sh
" > "${LOG_ROOT}.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_ROOT}.pid"
echo "Submitted top-level bindplots repair on S97: ${LOG_ROOT}"
