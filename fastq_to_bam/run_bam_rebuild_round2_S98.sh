#!/usr/bin/env bash
# =============================================================================
# APA benchmark round2 - BAM rebuild runner for SERVER S98
# Run ON host S98 (hostname -s == S98 / 98).
# Runs:
#   - 10x techread cellranger: GSE130157 + GSE289173 (92 samples, S98 tree)
#   - BD starsolo 1mm:        GSE157424 (2 samples)
# The 10x_techread TASK_TSV is overridden to the S98-only split; the BD
# wrapper uses its own single-machine TSV unchanged.
# Resources: cellranger 3 concurrent x 24 cores + starsolo (per wrapper defaults).
# =============================================================================
set -euo pipefail

cd /s1/SHARE/03_scHDAPA

# 10x techread (cellranger) - S98 split TSV
TASK_TSV="${PWD}/scripts/gse_id_dir/apa_benchmark_10x_techread_cellranger_nas23round2_20260723_S98.tsv" \
  bash scripts/submit_apa_benchmark_10x_techread_cellranger_nas23round2_20260723.sh

# BD rhapsody (starsolo 1mm mismatch)
bash scripts/submit_apa_benchmark_bd_starsolo_1mm_nas23round2_20260723.sh
