#!/usr/bin/env bash
# Submit wrapper for round-2 10x technical-read Cell Ranger rebuild (NAS23).
# Recommended host: S97 (GSE203499=37 samples) — large, needs cores+mem.
# Run on S97. Edit TASK_TSV / OUT_ROOT below to retarget another host.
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
LOG_DIR="${ROOT}/scripts/logs/apa_benchmark_10x_techread_cellranger_nas23round2_${SERVER_TAG}_${STAMP}"
LATEST="${ROOT}/scripts/logs/apa_benchmark_10x_techread_cellranger_nas23round2_${SERVER_TAG}_latest"
TASK_TSV="${TASK_TSV:-${ROOT}/scripts/gse_id_dir/apa_benchmark_10x_techread_cellranger_nas23round2_20260723.tsv}"
OUT_ROOT="${WORKDIR}/10x_techread_${SERVER_TAG}"

mkdir -p "$LOG_DIR" "$OUT_ROOT" "$TMPDIR"
ln -sfn "$LOG_DIR" "$LATEST"

setsid env \
  TASK_TSV="$TASK_TSV" \
  NAS23_ROOT="$NAS23_ROOT" \
  WORKDIR="$WORKDIR" \
  OUT_ROOT="$OUT_ROOT" \
  CELLRANGER="${CELLRANGER:-/s1/SHARE/01_software/cellranger-9.0.0/cellranger}" \
  TRANSCRIPTOME="${TRANSCRIPTOME:-/s1/SHARE/00_ref_genecode/refdata-gex-GRCh38-2024-A}" \
  MERGE_THREADS="${MERGE_THREADS:-12}" \
  CELLRANGER_CONCURRENT="${CELLRANGER_CONCURRENT:-3}" \
  CELLRANGER_CORES="${CELLRANGER_CORES:-24}" \
  CELLRANGER_MEMGB="${CELLRANGER_MEMGB:-120}" \
  FORCE_CELLRANGER="${FORCE_CELLRANGER:-0}" \
  bash "${ROOT}/scripts/apa_benchmark_rebuild_10x_techread_cellranger_20260723_nas23round2.sh" \
  > "${LOG_DIR}/run.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_DIR}/run.pid"
echo "Submitted 10x tech-read Cell Ranger round-2 on ${SERVER_TAG}: PID=$(cat "${LOG_DIR}/run.pid")"
echo "Log:    ${LOG_DIR}/run.nohup.log"
echo "Output: ${OUT_ROOT}"
