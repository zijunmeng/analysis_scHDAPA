#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
GSE="GSE173950"
SAMTOOLS_BIN="/s1/mengzijun/anaconda3/envs/samtools/bin"
CACHE_DIR="/s982/mengzijun/tmp/${GSE}_s2_20260621"
SRC_ROOT="/nas11/lab/Mingki/APA_data"

export PATH="${SAMTOOLS_BIN}:$PATH"
mkdir -p "$CACHE_DIR"
cd "$PROJECT_ROOT"

echo "[$(date '+%F %T')] ${GSE} S2 BigWig repair start"
python3 scripts/bam_to_bigwig/bam_to_bigwig_v6.py \
  --gse "$GSE" \
  --bam-src "$SRC_ROOT" \
  --project-root "$PROJECT_ROOT" \
  --cache-dir "$CACHE_DIR" \
  --parallel 32 \
  --parallel-bw 8 \
  --threads 6 \
  --granularity both \
  --skip-existing

python3 scripts/metadata/sync_one_gse_public_outputs_20260621.py \
  --gse "$GSE" \
  --coverage \
  --database \
  --gsm \
  --mechanism

echo "[$(date '+%F %T')] ${GSE} S2 BigWig repair done"
