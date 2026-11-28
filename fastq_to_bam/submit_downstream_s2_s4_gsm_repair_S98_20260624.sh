#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
STAMP="downstream_s2_s4_gsm_repair_S98_20260624_$(date +%Y%m%d_%H%M%S)"
LOG_ROOT="${PROJECT_ROOT}/scripts/logs/${STAMP}"
mkdir -p "$LOG_ROOT" /s982/mengzijun/tmp/downstream_s2_s4_gsm_20260624
cd "$PROJECT_ROOT"

setsid bash -lc "
  cd '$PROJECT_ROOT'
  env \
    GSE_LIST='$PROJECT_ROOT/scripts/gse_id_dir/downstream_s2_s4_gsm_repair_20260624_S98.txt' \
    SRC_ROOT=/nas23/lab/Mingki/new_1 \
    RSCRIPT=/s1/mengzijun/anaconda3/envs/r442/bin/Rscript \
    SAMTOOLS_ENV_BIN=/s1/mengzijun/anaconda3/envs/samtools/bin \
    CACHE_DIR=/s982/mengzijun/tmp/downstream_s2_s4_gsm_20260624/S98 \
    LOG_ROOT='$LOG_ROOT' \
    S2_CONCURRENT=2 S2_PARALLEL=32 S2_PARALLEL_BW=10 S2_THREADS=6 \
    S4_CONCURRENT=2 S4_JOBS=20 \
    RUN_S2=1 RUN_S3=1 RUN_S4=1 SYNC_PUBLIC=1 \
    bash scripts/run_downstream_s2_s4_gsm_repair_20260624.sh
" > "${LOG_ROOT}.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_ROOT}.pid"
echo "Submitted downstream S2/S3/S4 repair on S98: ${LOG_ROOT}"
