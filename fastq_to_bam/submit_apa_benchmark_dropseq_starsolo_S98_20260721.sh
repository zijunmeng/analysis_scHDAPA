#!/usr/bin/env bash
set -euo pipefail

HOSTNAME_SHORT=$(hostname -s)
case "$HOSTNAME_SHORT" in
    98|S98|s98)
        export R_LIBS="/s1/SHARE/01_software/R_442_SeuratV5/library"
        export RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
        export SAMTOOLS="/s1/mengzijun/anaconda3/envs/samtools/bin/samtools"
        export TMPDIR="/s982/mengzijun/tmp"
        ;;
    *)
        echo "错误：这个提交脚本只能在 S98/98 运行；当前服务器是 $HOSTNAME_SHORT" >&2
        exit 1
        ;;
esac

ROOT="/s1/SHARE/03_scHDAPA"
STAMP=$(date +%Y%m%d_%H%M%S)
LOG_DIR="${ROOT}/scripts/logs/apa_benchmark_dropseq_starsolo_S98_${STAMP}"
LATEST="${ROOT}/scripts/logs/apa_benchmark_dropseq_starsolo_S98_latest"
TASK_TSV="${ROOT}/scripts/gse_id_dir/apa_benchmark_dropseq_starsolo_S98_20260721.tsv"
OUT_ROOT="${OUT_ROOT:-${TMPDIR}/scHDAPA_apa_benchmark_rebuild_fixed_20260721/dropseq_starsolo_S98}"

mkdir -p "$LOG_DIR" "$OUT_ROOT"
ln -sfn "$LOG_DIR" "$LATEST"

setsid env \
  TASK_TSV="$TASK_TSV" \
  OUT_ROOT="$OUT_ROOT" \
  STAR_INDEX="${STAR_INDEX:-/s1/SHARE/00_ref_genecode/04_genecode_GRCh38_STAR_db}" \
  STAR_BIN="${STAR_BIN:-$(dirname "$SAMTOOLS")/STAR}" \
  STAR_CONCURRENT="${STAR_CONCURRENT:-2}" \
  STAR_THREADS="${STAR_THREADS:-16}" \
  LIMIT_BAM_SORT_RAM="${LIMIT_BAM_SORT_RAM:-60000000000}" \
  DROPSEQ_CB_LEN="${DROPSEQ_CB_LEN:-12}" \
  DROPSEQ_UMI_START="${DROPSEQ_UMI_START:-13}" \
  DROPSEQ_UMI_LEN="${DROPSEQ_UMI_LEN:-8}" \
  bash "${ROOT}/scripts/apa_benchmark_rebuild_starsolo_non10x_20260721.sh" \
  > "${LOG_DIR}/run.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_DIR}/run.pid"
echo "Submitted Drop-seq STARsolo rebuild on S98: PID=$(cat "${LOG_DIR}/run.pid")"
echo "Log: ${LOG_DIR}/run.nohup.log"
echo "Output: ${OUT_ROOT}"
