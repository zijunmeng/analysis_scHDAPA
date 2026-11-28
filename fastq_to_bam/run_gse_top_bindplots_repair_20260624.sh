#!/usr/bin/env bash
# Regenerate top-level rbp_expression/sequence_profile/sequence_logo via bindplots.

set -uo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/s1/SHARE/03_scHDAPA}"
GSE_LIST="${GSE_LIST:?Set GSE_LIST}"
RSCRIPT="${RSCRIPT:-/s1/mengzijun/anaconda3/envs/r442/bin/Rscript}"
LIB_PATH="${LIB_PATH:-/s1/SHARE/01_software/R_442_SeuratV5/library}"
LOG_ROOT="${LOG_ROOT:-${PROJECT_ROOT}/scripts/logs/gse_top_bindplots_repair_20260624_$(date +%Y%m%d_%H%M%S)}"
SYNC_PUBLIC="${SYNC_PUBLIC:-1}"

mkdir -p "$LOG_ROOT"
cd "$PROJECT_ROOT" || exit 1

log() {
  printf '[%s] %s\n' "$(date '+%F %T')" "$*" | tee -a "${LOG_ROOT}/master.log"
}

repair_one() {
  local gse="$1"
  local work_dir="${PROJECT_ROOT}/analysis/${gse}/scripts/apa"
  local log_file="${LOG_ROOT}/${gse}_bindplots.log"
  mkdir -p "$work_dir"
  cp "${PROJECT_ROOT}/scripts/templates/apa/03_apa_bindplots.R" "${work_dir}/03_apa_bindplots.R"
  log "bindplots start ${gse}"
  "$RSCRIPT" "${work_dir}/03_apa_bindplots.R" \
    --lib_path "$LIB_PATH" \
    --dataset "$gse" \
    --workdir "${PROJECT_ROOT}/analysis" \
    --skip_fig1 \
    --skip_fig2 \
    > "$log_file" 2>&1
  local rc=$?
  log "bindplots ${gse} exit=${rc}"
  if [[ "$SYNC_PUBLIC" == "1" ]]; then
    python3 scripts/metadata/sync_one_gse_public_outputs_20260621.py \
      --gse "$gse" --database --warehouse \
      > "${LOG_ROOT}/sync_${gse}.log" 2>&1
    log "sync ${gse} exit=$?"
  fi
  return "$rc"
}

fail=0
while IFS= read -r gse; do
  [[ "$gse" =~ ^GSE ]] || continue
  repair_one "$gse" || fail=1
done < "$GSE_LIST"

if [[ "$fail" -ne 0 ]]; then
  log "top bindplots repair finished with failures"
  exit 1
fi
log "top bindplots repair finished OK"
