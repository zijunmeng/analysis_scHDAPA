#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
GSE="GSE253462"
RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
SAMTOOLS_BIN="/s1/mengzijun/anaconda3/envs/samtools/bin"
CACHE_DIR="/s982/mengzijun/tmp/${GSE}_s2_s4_20260621"
SRC_ROOT="/nas23/lab/Mingki/new_1"

export RSCRIPT
export PATH="${SAMTOOLS_BIN}:$PATH"
mkdir -p "$CACHE_DIR"
cd "$PROJECT_ROOT"

echo "[$(date '+%F %T')] ${GSE} S2 BigWig repair start"
python3 scripts/bam_to_bigwig/bam_to_bigwig_v6.py \
  --gse "$GSE" \
  --bam-src "$SRC_ROOT" \
  --project-root "$PROJECT_ROOT" \
  --cache-dir "$CACHE_DIR" \
  --parallel 28 \
  --parallel-bw 6 \
  --threads 6 \
  --granularity both \
  --skip-existing

echo "[$(date '+%F %T')] ${GSE} S4 mechanism repair start"
bash scripts/mechanism_tracks/00_run_mechanism_pipeline_v3.sh \
  --gse "$GSE" \
  --jobs 24 \
  --skip-existing

python3 scripts/metadata/sync_one_gse_public_outputs_20260621.py \
  --gse "$GSE" \
  --coverage \
  --database \
  --mechanism

echo "[$(date '+%F %T')] ${GSE} S2/S4 repair done"
