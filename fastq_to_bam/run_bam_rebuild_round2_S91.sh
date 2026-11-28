#!/usr/bin/env bash
# =============================================================================
# APA benchmark round2 - BAM rebuild runner for SERVER S91
# Run ON host S91 (hostname -s == S91 / 91).
# Runs:
#   - partial 10x cellranger: GSE123904 + GSE162616 (18 samples)
#   - dropseq starsolo:       GSE172495 + GSE195986 (27 samples)
# Both wrappers use their own single-machine TSVs (already S91-scoped), no
# TASK_TSV override needed.
# NOTE: this runs BOTH pipelines simultaneously:
#   partial cellranger  3 concurrent x 24 cores
#   dropseq starsolo    2 concurrent x 16 threads
# If S91 resources are tight, split into two runs - run partial first, then
# dropseq - by commenting out one of the two invocations below.
# =============================================================================
set -euo pipefail

cd /s1/SHARE/03_scHDAPA

# partial 10x (cellranger)
bash scripts/submit_apa_benchmark_partial_10x_cellranger_nas23round2_20260723.sh

# dropseq (starsolo)
bash scripts/submit_apa_benchmark_dropseq_starsolo_nas23round2_20260723.sh
