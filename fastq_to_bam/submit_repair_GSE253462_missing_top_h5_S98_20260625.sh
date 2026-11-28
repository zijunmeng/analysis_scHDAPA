#!/usr/bin/env bash
set -euo pipefail

cd /s1/SHARE/03_scHDAPA

STAMP="$(date +%Y%m%d_%H%M%S)"
LOG_ROOT="/s1/SHARE/03_scHDAPA/scripts/logs/GSE253462_missing_top_h5_S98_20260625_${STAMP}"
mkdir -p "$LOG_ROOT" /s982/mengzijun/tmp/GSE253462_missing_top_h5_20260625

setsid env \
  RSCRIPT=/s1/mengzijun/anaconda3/envs/r442/bin/Rscript \
  PYTHON=/s1/mengzijun/anaconda3/envs/samtools/bin/python \
  TMPDIR=/s982/mengzijun/tmp/GSE253462_missing_top_h5_20260625 \
  LOG_ROOT="$LOG_ROOT" \
  WRITE_H5="${WRITE_H5:-1}" \
  bash scripts/run_repair_GSE253462_missing_top_h5_20260625.sh \
  > "$LOG_ROOT/run.nohup.log" 2>&1 < /dev/null &

echo $! > "$LOG_ROOT/run.pid"
ln -sfn "$LOG_ROOT" scripts/logs/GSE253462_missing_top_h5_S98_latest
echo "submitted pid=$(cat "$LOG_ROOT/run.pid")"
echo "log=$LOG_ROOT/run.nohup.log"
