#!/usr/bin/env bash
set -euo pipefail

cd /s1/SHARE/03_scHDAPA
mkdir -p scripts/logs /s982/mengzijun/tmp/nas23_remaining_0618_repair

STAMP="nas23_remaining_0618_repair_S98_$(date +%Y%m%d_%H%M%S)"
LOG_ROOT="/s1/SHARE/03_scHDAPA/scripts/logs/${STAMP}"
NOHUP_LOG="/s1/SHARE/03_scHDAPA/scripts/logs/${STAMP}.nohup.log"
PID_FILE="/s1/SHARE/03_scHDAPA/scripts/logs/${STAMP}.pid"

setsid env \
  RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript" \
  SAMTOOLS_ENV_BIN="/s1/mengzijun/anaconda3/envs/samtools/bin" \
  SRC_ROOT="/nas23/lab/Mingki/new_1" \
  CACHE_DIR="/s982/mengzijun/tmp/nas23_remaining_0618_repair" \
  LOG_ROOT="${LOG_ROOT}" \
  LLM_CONFIG_FILE="/s1/SHARE/03_scHDAPA/refs/api_keys/glm5_api.txt" \
  LLM_FALLBACK_MODE="heuristic" \
  S2_CONCURRENT=1 \
  S2_PARALLEL=12 \
  S2_PARALLEL_BW=6 \
  S2_THREADS=4 \
  S4_CONCURRENT=1 \
  S4_JOBS=16 \
  bash scripts/run_nas23_remaining_0618_repair.sh \
  > "${NOHUP_LOG}" 2>&1 < /dev/null &

echo $! > "${PID_FILE}"
echo "PID=$(cat "${PID_FILE}")"
echo "LOG_ROOT=${LOG_ROOT}"
echo "NOHUP_LOG=${NOHUP_LOG}"
echo "PID_FILE=${PID_FILE}"
