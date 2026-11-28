#!/usr/bin/env bash
# Submit wrapper for round-2 Drop-seq STARsolo with compatible STAR index (NAS23).
# Recommended host: S91 (GSE172495=16 + GSE195986=11 = 27 samples).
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
LOG_DIR="${ROOT}/scripts/logs/apa_benchmark_dropseq_starsolo_nas23round2_${SERVER_TAG}_${STAMP}"
LATEST="${ROOT}/scripts/logs/apa_benchmark_dropseq_starsolo_nas23round2_${SERVER_TAG}_latest"
TASK_TSV="${ROOT}/scripts/gse_id_dir/apa_benchmark_dropseq_starsolo_nas23round2_20260723.tsv"
OUT_ROOT="${WORKDIR}/dropseq_starsolo_${SERVER_TAG}"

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
  DROPSEQ_CB_LEN="${DROPSEQ_CB_LEN:-12}" \
  DROPSEQ_UMI_START="${DROPSEQ_UMI_START:-13}" \
  DROPSEQ_UMI_LEN="${DROPSEQ_UMI_LEN:-8}" \
  bash "${ROOT}/scripts/apa_benchmark_rebuild_dropseq_starsolo_20260723_nas23round2.sh" \
  > "${LOG_DIR}/run.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_DIR}/run.pid"
echo "Submitted Drop-seq STARsolo round-2 on ${SERVER_TAG}: PID=$(cat "${LOG_DIR}/run.pid")"
echo "Log:    ${LOG_DIR}/run.nohup.log"
echo "Output: ${OUT_ROOT}"
