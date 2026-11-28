#!/usr/bin/env bash
set -euo pipefail

HOSTNAME_SHORT=$(hostname -s)
case "$HOSTNAME_SHORT" in
    97|S97|s97)
        export R_LIBS="/s1/SHARE/01_software/R_442_SeuratV5/library"
        export RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
        export SAMTOOLS="/s1/mengzijun/anaconda3/envs/samtools/bin/samtools"
        export TMPDIR="/s972/mengzijun/tmp"
        ;;
    *)
        echo "错误：这个提交脚本只能在 S97/97 运行；当前服务器是 $HOSTNAME_SHORT" >&2
        exit 1
        ;;
esac

ROOT="/s1/SHARE/03_scHDAPA"
STAMP=$(date +%Y%m%d_%H%M%S)
LOG_DIR="${ROOT}/scripts/logs/apa_benchmark_10x_techread_cellranger_S97_${STAMP}"
LATEST="${ROOT}/scripts/logs/apa_benchmark_10x_techread_cellranger_S97_latest"
TASK_TSV="${ROOT}/scripts/gse_id_dir/apa_benchmark_10x_techread_cellranger_S97_20260721.tsv"
OUT_ROOT="${OUT_ROOT:-${TMPDIR}/scHDAPA_apa_benchmark_rebuild_fixed_20260721/10x_techread_S97}"

mkdir -p "$LOG_DIR" "$OUT_ROOT"
ln -sfn "$LOG_DIR" "$LATEST"

setsid env \
  TASK_TSV="$TASK_TSV" \
  OUT_ROOT="$OUT_ROOT" \
  CELLRANGER="${CELLRANGER:-/s1/SHARE/01_software/cellranger-9.0.0/cellranger}" \
  TRANSCRIPTOME="${TRANSCRIPTOME:-/s1/SHARE/00_ref_genecode/refdata-gex-GRCh38-2024-A}" \
  MERGE_THREADS="${MERGE_THREADS:-12}" \
  CELLRANGER_CONCURRENT="${CELLRANGER_CONCURRENT:-3}" \
  CELLRANGER_CORES="${CELLRANGER_CORES:-24}" \
  CELLRANGER_MEMGB="${CELLRANGER_MEMGB:-120}" \
  bash "${ROOT}/scripts/apa_benchmark_rebuild_10x_techread_cellranger_20260721.sh" \
  > "${LOG_DIR}/run.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_DIR}/run.pid"
echo "Submitted 10x tech-read Cell Ranger rebuild on S97: PID=$(cat "${LOG_DIR}/run.pid")"
echo "Log: ${LOG_DIR}/run.nohup.log"
echo "Output: ${OUT_ROOT}"
