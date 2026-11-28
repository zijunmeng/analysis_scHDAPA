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
LOG_DIR="${ROOT}/scripts/logs/apa_benchmark_bam_rebuild_S91_${STAMP}"
LATEST="${ROOT}/scripts/logs/apa_benchmark_bam_rebuild_S91_latest"
TASK_TSV="${ROOT}/scripts/gse_id_dir/apa_benchmark_bam_rebuild_S91_20260718.tsv"
OUT_ROOT="${OUT_ROOT:-${TMPDIR}/scHDAPA_apa_benchmark_bam_rebuild_20260718/S91}"

mkdir -p "$LOG_DIR" "$OUT_ROOT"
ln -sfn "$LOG_DIR" "$LATEST"

setsid env \
  TASK_TSV="$TASK_TSV" \
  OUT_ROOT="$OUT_ROOT" \
  CELLRANGER="${CELLRANGER:-/s1/SHARE/01_software/cellranger-9.0.0/cellranger}" \
  TRANSCRIPTOME="${TRANSCRIPTOME:-/s1/SHARE/00_ref_genecode/refdata-gex-GRCh38-2024-A}" \
  CONVERT_PARALLEL="${CONVERT_PARALLEL:-3}" \
  FASTERQ_THREADS="${FASTERQ_THREADS:-10}" \
  PIGZ_THREADS="${PIGZ_THREADS:-8}" \
  MERGE_THREADS="${MERGE_THREADS:-8}" \
  CELLRANGER_CONCURRENT="${CELLRANGER_CONCURRENT:-2}" \
  CELLRANGER_CORES="${CELLRANGER_CORES:-24}" \
  CELLRANGER_MEMGB="${CELLRANGER_MEMGB:-120}" \
  bash "${ROOT}/scripts/apa_benchmark_rebuild_bam_20260718.sh" \
  > "${LOG_DIR}/run.nohup.log" 2>&1 < /dev/null &

echo $! > "${LOG_DIR}/run.pid"
echo "Submitted S91 BAM rebuild job: PID=$(cat "${LOG_DIR}/run.pid")"
echo "Log: ${LOG_DIR}/run.nohup.log"
echo "Output: ${OUT_ROOT}"
