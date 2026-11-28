#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
STAMP="gsm_core_repair_S91_20260624_$(date +%Y%m%d_%H%M%S)"
LOG_ROOT="${PROJECT_ROOT}/scripts/logs/${STAMP}"
mkdir -p "$LOG_ROOT"
cd "$PROJECT_ROOT"

PYTHON="${PYTHON:-$HOME/anaconda3/envs/samtools/bin/python}"
[[ -x "$PYTHON" ]] || PYTHON="python3"

setsid bash -lc "
  cd '$PROJECT_ROOT'
  env \
    RSCRIPT='$HOME/anaconda3/envs/r442/bin/Rscript' \
    LIB_PATH=/s1/SHARE/01_software/R_442_SeuratV5/library \
    '$PYTHON' scripts/repair_gsm_core_from_qc_20260624.py \
      --gse-list scripts/gse_id_dir/gsm_core_repair_20260624_S91.txt \
      --log-dir '$LOG_ROOT' \
      --rscript '$HOME/anaconda3/envs/r442/bin/Rscript' \
      --lib-path /s1/SHARE/01_software/R_442_SeuratV5/library \
      --parallel \${PARALLEL:-2} \
      --apply \
      --sync-warehouse
" > "${LOG_ROOT}.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_ROOT}.pid"
cat > "${LOG_ROOT}.runinfo" <<EOF
submitted_at=$(date '+%F %T')
server=S91
pid=$!
log_root=${LOG_ROOT}
nohup_log=${LOG_ROOT}.nohup.log
gse_list=${PROJECT_ROOT}/scripts/gse_id_dir/gsm_core_repair_20260624_S91.txt
parallel=${PARALLEL:-2}
EOF
echo "Submitted GSM core repair on S91: ${LOG_ROOT}"
