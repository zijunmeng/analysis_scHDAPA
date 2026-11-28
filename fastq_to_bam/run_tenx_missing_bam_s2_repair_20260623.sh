#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/s1/SHARE/03_scHDAPA}"
cd "$PROJECT_ROOT"

GSE_LIST="${GSE_LIST:?set GSE_LIST}"
SOURCE_ROOT="${SOURCE_ROOT:-/nas31/lab/Mingki/apa_data}"
CACHE_DIR="${CACHE_DIR:?set CACHE_DIR}"
BAM_MIRROR_ROOT="${BAM_MIRROR_ROOT:-${CACHE_DIR}/bam_src_mirror}"
TARGET_ROOT="${TARGET_ROOT:-$BAM_MIRROR_ROOT}"
LOG_ROOT="${LOG_ROOT:-${PROJECT_ROOT}/scripts/logs/tenx_missing_bam_s2_repair_$(date +%Y%m%d_%H%M%S)}"
SAMTOOLS_ENV_BIN="${SAMTOOLS_ENV_BIN:?set SAMTOOLS_ENV_BIN}"
PYTHON="${PYTHON:-python3}"
PARALLEL="${PARALLEL:-10}"
PARALLEL_BW="${PARALLEL_BW:-5}"
THREADS="${THREADS:-4}"
SYNC_WAREHOUSE="${SYNC_WAREHOUSE:-1}"
BAM_PLACE_MODE="${BAM_PLACE_MODE:-symlink}"
FORCE_COPY="${FORCE_COPY:-1}"

mkdir -p "$LOG_ROOT" "$CACHE_DIR"
export PATH="${SAMTOOLS_ENV_BIN}:$PATH"

MASTER_LOG="${LOG_ROOT}/master.log"
FAILED="${LOG_ROOT}/failed.tsv"
: > "$FAILED"

log() {
  printf '[%s] %s\n' "$(date '+%F %T')" "$*" | tee -a "$MASTER_LOG"
}

count_bw() {
  local gse="$1"
  local layer="$2"
  find "${PROJECT_ROOT}/analysis/${gse}/outputs/apa/coverage_bw/${layer}" -maxdepth 1 -type f -name '*.bw' 2>/dev/null | wc -l
}

count_target_bam() {
  local gse="$1"
  find "${TARGET_ROOT}/${gse}/Final_res" -maxdepth 2 \( -type f -o -type l \) -name '*_possorted_genome_bam.bam' 2>/dev/null | wc -l
}

backup_analysis_coverage() {
  local gse="$1"
  local src="${PROJECT_ROOT}/analysis/${gse}/outputs/apa/coverage_bw"
  local dst_base="${LOG_ROOT}/backup_analysis_coverage/${gse}_coverage_bw"
  local dst="$dst_base"
  local suffix=1
  if [[ ! -e "$src" ]]; then
    return 0
  fi
  mkdir -p "$(dirname "$dst")"
  while [[ -e "$dst" ]]; do
    suffix=$((suffix + 1))
    dst="${dst_base}_${suffix}"
  done
  mv "$src" "$dst"
  log "[$gse] old analysis coverage_bw moved to $dst"
}

copy_bam_for_gse() {
  local gse="$1"
  local force_args=()
  if [[ "$FORCE_COPY" == "1" ]]; then
    force_args=(--force)
  fi
  "$PYTHON" scripts/repair_missing_bam_copy_20260623.py \
    --gse "$gse" \
    --source-root "$SOURCE_ROOT" \
    --target-root "$TARGET_ROOT" \
    --audit "${LOG_ROOT}/${gse}_bam_copy_audit.csv" \
    --mode "$BAM_PLACE_MODE" \
    --apply \
    "${force_args[@]}" \
    > "${LOG_ROOT}/${gse}_bam_copy.log" 2>&1
}

sync_coverage_for_gse() {
  local gse="$1"
  local warehouse_args=()
  if [[ "$SYNC_WAREHOUSE" == "1" ]]; then
    warehouse_args=(--warehouse)
  fi
  "$PYTHON" scripts/sync_coverage_one_gse_20260623.py \
    --gse "$gse" \
    --summary \
    "${warehouse_args[@]}" \
    --apply \
    --log-dir "${LOG_ROOT}/${gse}_coverage_sync" \
    > "${LOG_ROOT}/${gse}_coverage_sync.log" 2>&1
}

mapfile -t GSES < <(grep -E '^GSE[0-9]+' "$GSE_LIST" | awk '{print $1}' | sort -u)
log "10x missing-BAM S2 repair started"
log "GSE list: $GSE_LIST"
log "GSE count: ${#GSES[@]}"
log "Source root: $SOURCE_ROOT"
log "BAM mirror/target root: $TARGET_ROOT"
log "Cache dir: $CACHE_DIR"
log "SAMTOOLS_ENV_BIN: $SAMTOOLS_ENV_BIN"
log "Parameters: parallel=$PARALLEL parallel_bw=$PARALLEL_BW threads=$THREADS sync_warehouse=$SYNC_WAREHOUSE bam_place_mode=$BAM_PLACE_MODE force_copy=$FORCE_COPY"

for gse in "${GSES[@]}"; do
  log "[$gse] start"
  before_child="$(count_bw "$gse" child)"
  before_parent="$(count_bw "$gse" parent)"
  log "[$gse] analysis BW before: child=$before_child parent=$before_parent"

  if ! copy_bam_for_gse "$gse"; then
    log "[$gse] BAM copy failed; see ${LOG_ROOT}/${gse}_bam_copy.log"
    printf '%s\tbam_copy_failed\t%s\n' "$gse" "${LOG_ROOT}/${gse}_bam_copy.log" >> "$FAILED"
    continue
  fi

  bam_count="$(count_target_bam "$gse")"
  log "[$gse] target BAM count after copy: $bam_count"
  if [[ "$bam_count" -eq 0 ]]; then
    log "[$gse] no target BAM after copy"
    printf '%s\tno_target_bam\t%s\n' "$gse" "${TARGET_ROOT}/${gse}/Final_res" >> "$FAILED"
    continue
  fi

  backup_analysis_coverage "$gse"
  mkdir -p "${PROJECT_ROOT}/analysis/${gse}/outputs/apa/coverage_bw"

  gse_log="${LOG_ROOT}/${gse}_bam_to_bigwig_v6.log"
  log "[$gse] rerun S2 BigWig"
  if ! "$PYTHON" scripts/bam_to_bigwig/bam_to_bigwig_v6.py \
    --gse "$gse" \
    --bam-src "$TARGET_ROOT" \
    --cache-dir "$CACHE_DIR" \
    --parallel "$PARALLEL" \
    --parallel-bw "$PARALLEL_BW" \
    --threads "$THREADS" \
    --granularity both \
    > "$gse_log" 2>&1; then
    log "[$gse] bam_to_bigwig failed; see $gse_log"
    printf '%s\tbam_to_bigwig_failed\t%s\n' "$gse" "$gse_log" >> "$FAILED"
    continue
  fi

  after_child="$(count_bw "$gse" child)"
  after_parent="$(count_bw "$gse" parent)"
  log "[$gse] analysis BW after: child=$after_child parent=$after_parent"
  if [[ "$after_child" -eq 0 && "$after_parent" -eq 0 ]]; then
    log "[$gse] no BW produced"
    printf '%s\tno_bw_produced\t%s\n' "$gse" "$gse_log" >> "$FAILED"
    continue
  fi

  if ! sync_coverage_for_gse "$gse"; then
    log "[$gse] coverage sync failed; see ${LOG_ROOT}/${gse}_coverage_sync.log"
    printf '%s\tcoverage_sync_failed\t%s\n' "$gse" "${LOG_ROOT}/${gse}_coverage_sync.log" >> "$FAILED"
    continue
  fi
  log "[$gse] OK"
done

failed_count="$(grep -c '^GSE' "$FAILED" || true)"
log "10x missing-BAM S2 repair finished; failed_count=$failed_count"
if [[ "$failed_count" -gt 0 ]]; then
  log "Failed list: $FAILED"
fi
