#!/usr/bin/env bash
# Submit wrapper for round-2 BD Rhapsody STARsolo with --soloCBmatchWLtype 1MM (NAS23).
# Recommended host: S98 (GSE157424 = 2 samples; small, can share with dropseq or run standalone).
set -euo pipefail

HOSTNAME_SHORT=$(hostname -s)
case "$HOSTNAME_SHORT" in
    90|S90|s90)   SERVER_TAG="S90"; TMPDIR="/s2/mengzijun/tmp" ;;
    91|S91|s91)   SERVER_TAG="S91"; TMPDIR="/s3/mengzijun/tmp" ;;
    97|S97|s97)   SERVER_TAG="S97"; TMPDIR="/s972/mengzijun/tmp" ;;
    98|S98|s98)   SERVER_TAG="S98"; TMPDIR="/s982/mengzijun/tmp" ;;
    *) echo "错误：未知服务器 $HOSTNAME_SHORT" >&2; exit 1 ;;
esac

ROOT="/s1/SHARE/03_scHDAPA"
NAS23_ROOT="/nas23/lab/mengzijun/02_rawdata/01_schdapa/apa_benchmark_202607"
WORKDIR="${NAS23_ROOT}/work_rebuild_round2"
STAMP=$(date +%Y%m%d_%H%M%S)
LOG_DIR="${ROOT}/scripts/logs/apa_benchmark_bd_starsolo_1mm_nas23round2_${SERVER_TAG}_${STAMP}"
LATEST="${ROOT}/scripts/logs/apa_benchmark_bd_starsolo_1mm_nas23round2_${SERVER_TAG}_latest"
TASK_TSV="${ROOT}/scripts/gse_id_dir/apa_benchmark_bd_starsolo_1mm_nas23round2_20260723.tsv"
OUT_ROOT="${WORKDIR}/bd_starsolo_1mm_${SERVER_TAG}"

mkdir -p "$LOG_DIR" "$OUT_ROOT" "$TMPDIR"
ln -sfn "$LOG_DIR" "$LATEST"

setsid env \
  TASK_TSV="$TASK_TSV" \
  NAS23_ROOT="$NAS23_ROOT" \
  WORKDIR="$WORKDIR" \
  OUT_ROOT="$OUT_ROOT" \
  STAR_INDEX="${STAR_INDEX:-/s1/SHARE/00_ref_genecode/04_genecode_GRCh38_STAR_db}" \
  STAR_BIN="${STAR_BIN:-/s1/mengzijun/anaconda3/envs/samtools/bin/STAR}" \
  STAR_CONCURRENT="${STAR_CONCURRENT:-2}" \
  STAR_THREADS="${STAR_THREADS:-16}" \
  LIMIT_BAM_SORT_RAM="${LIMIT_BAM_SORT_RAM:-60000000000}" \
  FORCE_STARSOLO="${FORCE_STARSOLO:-1}" \
  BD_SOLO_CB_MATCH_WL_TYPE="${BD_SOLO_CB_MATCH_WL_TYPE:-1MM}" \
  BD_SOLO_CB_POSITION="${BD_SOLO_CB_POSITION:-0_0_0_8 0_21_0_29 0_43_0_51}" \
  BD_SOLO_UMI_POSITION="${BD_SOLO_UMI_POSITION:-0_52_0_59}" \
  BD_SOLO_CB_WHITELIST="${BD_SOLO_CB_WHITELIST:-None None None}" \
  bash "${ROOT}/scripts/apa_benchmark_rebuild_bd_starsolo_1mm_20260723_nas23round2.sh" \
  > "${LOG_DIR}/run.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_DIR}/run.pid"
echo "Submitted BD STARsolo (1MM fix) round-2 on ${SERVER_TAG}: PID=$(cat "${LOG_DIR}/run.pid")"
echo "Log:    ${LOG_DIR}/run.nohup.log"
echo "Output: ${OUT_ROOT}"
