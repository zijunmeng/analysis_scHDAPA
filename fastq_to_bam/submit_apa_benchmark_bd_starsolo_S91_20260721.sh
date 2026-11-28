#!/usr/bin/env bash
set -euo pipefail

HOSTNAME_SHORT=$(hostname -s)
case "$HOSTNAME_SHORT" in
    91|S91|s91)
        export R_LIBS="/s1/SHARE/01_software/R_442_SeuratV5/library"
        export RSCRIPT="$HOME/anaconda3/envs/r442/bin/Rscript"
        export SAMTOOLS="$HOME/anaconda3/envs/samtools/bin/samtools"
        export TMPDIR="/s3/mengzijun/tmp"
        export SCANPY="$HOME/anaconda3/envs/samtools/bin/scanpy"
        ;;
    *)
        echo "错误：这个提交脚本只能在 S91/91 运行；当前服务器是 $HOSTNAME_SHORT" >&2
        exit 1
        ;;
esac

ROOT="/s1/SHARE/03_scHDAPA"
STAMP=$(date +%Y%m%d_%H%M%S)
LOG_DIR="${ROOT}/scripts/logs/apa_benchmark_bd_starsolo_S91_${STAMP}"
LATEST="${ROOT}/scripts/logs/apa_benchmark_bd_starsolo_S91_latest"
TASK_TSV="${ROOT}/scripts/gse_id_dir/apa_benchmark_bd_starsolo_S91_20260721.tsv"
OUT_ROOT="${OUT_ROOT:-${TMPDIR}/scHDAPA_apa_benchmark_rebuild_fixed_20260721/bd_starsolo_S91}"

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
  BD_SOLO_CB_POSITION="${BD_SOLO_CB_POSITION:-0_0_0_8 0_21_0_29 0_43_0_51}" \
  BD_SOLO_UMI_POSITION="${BD_SOLO_UMI_POSITION:-0_52_0_59}" \
  BD_SOLO_CB_WHITELIST="${BD_SOLO_CB_WHITELIST:-None None None}" \
  bash "${ROOT}/scripts/apa_benchmark_rebuild_starsolo_non10x_20260721.sh" \
  > "${LOG_DIR}/run.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_DIR}/run.pid"
echo "Submitted BD Rhapsody STARsolo rebuild on S91: PID=$(cat "${LOG_DIR}/run.pid")"
echo "Log: ${LOG_DIR}/run.nohup.log"
echo "Output: ${OUT_ROOT}"
