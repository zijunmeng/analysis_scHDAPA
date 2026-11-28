#!/usr/bin/env bash
set -euo pipefail

cd /s1/SHARE/03_scHDAPA

STAMP="${STAMP:-$(date +%Y%m%d_%H%M%S)}"
LOG_ROOT="${LOG_ROOT:-/s1/SHARE/03_scHDAPA/scripts/logs/tenx_missing_bam_s2_repair_S97_${STAMP}}"
mkdir -p "$LOG_ROOT"

setsid env \
  GSE_LIST=/s1/SHARE/03_scHDAPA/scripts/gse_id_dir/tenx_missing_bam_repair_S97_20260623.txt \
  SOURCE_ROOT=/nas31/lab/Mingki/apa_data \
  CACHE_DIR=/s972/mengzijun/tmp/tenx_missing_bam_s2_repair_20260623 \
  BAM_MIRROR_ROOT=/s972/mengzijun/tmp/tenx_missing_bam_s2_repair_20260623/bam_src_mirror \
  LOG_ROOT="$LOG_ROOT" \
  SAMTOOLS_ENV_BIN=/s1/mengzijun/anaconda3/envs/samtools/bin \
  PYTHON=/s1/mengzijun/anaconda3/envs/samtools/bin/python \
  RSCRIPT=/s1/mengzijun/anaconda3/envs/r442/bin/Rscript \
  PARALLEL="${PARALLEL:-12}" \
  PARALLEL_BW="${PARALLEL_BW:-6}" \
  THREADS="${THREADS:-4}" \
  SYNC_WAREHOUSE="${SYNC_WAREHOUSE:-1}" \
  BAM_PLACE_MODE="${BAM_PLACE_MODE:-symlink}" \
  FORCE_COPY="${FORCE_COPY:-1}" \
  bash scripts/run_tenx_missing_bam_s2_repair_20260623.sh \
  > "${LOG_ROOT}.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_ROOT}.pid"
ln -sfn "$LOG_ROOT" scripts/logs/tenx_missing_bam_s2_repair_S97_latest
echo "Submitted S97 tenx missing-BAM S2 repair"
echo "PID: $(cat "${LOG_ROOT}.pid")"
echo "LOG_ROOT: $LOG_ROOT"
echo "NOHUP: ${LOG_ROOT}.nohup.log"
