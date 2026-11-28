#!/usr/bin/env bash
# =============================================================================
# APA benchmark round2 - BAM rebuild runner for SERVER S97
# Run ON host S97 (hostname -s == S97 / 97).
# Runs:
#   - 10x techread cellranger: GSE203499 (37 samples, S97 fastq tree)
# Wrapper auto-detects SERVER_TAG from hostname; only TASK_TSV is overridden
# here to point at the S97-only split of the 10x_techread TSV.
# Resources: cellranger 3 concurrent x 24 cores (per wrapper defaults).
# =============================================================================
set -euo pipefail

cd /s1/SHARE/03_scHDAPA

TASK_TSV="${PWD}/scripts/gse_id_dir/apa_benchmark_10x_techread_cellranger_nas23round2_20260723_S97.tsv" \
  bash scripts/submit_apa_benchmark_10x_techread_cellranger_nas23round2_20260723.sh
