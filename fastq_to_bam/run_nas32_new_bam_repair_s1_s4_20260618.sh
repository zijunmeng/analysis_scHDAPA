#!/usr/bin/env bash
#===============================================================================
# Repair nas32/apadata/new datasets whose BAM files were regenerated separately.
#
# Matrix/APA source remains under MATRIX_SRC_ROOT, while BAM files for S2 are
# read from BAM_SRC_ROOT. Existing S1 APAinfo datasets are not rerun unless
# FORCE_STAGE1=1.
#===============================================================================

set -uo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/s1/SHARE/03_scHDAPA}"
GSE_LIST="${GSE_LIST:-${PROJECT_ROOT}/scripts/gse_id_dir/gse_list_nas32_new_bam_repair_20260618.txt}"
MATRIX_SRC_ROOT="${MATRIX_SRC_ROOT:-/nas32/lab/Mingki/apadata/new}"
BAM_SRC_ROOT="${BAM_SRC_ROOT:-/nas32/lab/Mingki/apadata/new_bam}"
RSCRIPT="${RSCRIPT:-/s1/mengzijun/anaconda3/envs/r442/bin/Rscript}"
SAMTOOLS_ENV_BIN="${SAMTOOLS_ENV_BIN:-/s1/mengzijun/anaconda3/envs/samtools/bin}"
CACHE_DIR="${CACHE_DIR:-/s972/mengzijun/tmp/nas32_new_bam_repair_20260618_cache}"
LOG_ROOT="${LOG_ROOT:-${PROJECT_ROOT}/scripts/logs/nas32_new_bam_repair_S97_$(date +%Y%m%d_%H%M%S)}"
MATRIX_SUBDIR="${MATRIX_SUBDIR:-Gene/filtered}"

RUN_STAGE1="${RUN_STAGE1:-1}"
RUN_STAGE234="${RUN_STAGE234:-1}"
FORCE_STAGE1="${FORCE_STAGE1:-0}"
SKIP_BINDPLOTS="${SKIP_BINDPLOTS:-0}"

LLM_CONFIG_FILE="${LLM_CONFIG_FILE:-${PROJECT_ROOT}/refs/api_keys/glm5_api.txt}"
LLM_MODEL="${LLM_MODEL:-}"
LLM_BASE_URL="${LLM_BASE_URL:-}"

S2_CONCURRENT="${S2_CONCURRENT:-2}"
S2_PARALLEL="${S2_PARALLEL:-24}"
S2_PARALLEL_BW="${S2_PARALLEL_BW:-8}"
S2_THREADS="${S2_THREADS:-6}"

S4_CONCURRENT="${S4_CONCURRENT:-2}"
S4_JOBS="${S4_JOBS:-16}"

if [[ -n "$SAMTOOLS_ENV_BIN" ]]; then
  export PATH="${SAMTOOLS_ENV_BIN}:${PATH}"
fi

mkdir -p "$LOG_ROOT" "$CACHE_DIR"

log() {
  printf '[%s] %s\n' "$(date '+%F %T')" "$*" | tee -a "${LOG_ROOT}/master.log"
}

require_file() {
  if [[ ! -f "$1" ]]; then
    log "ERROR: file not found: $1"
    exit 1
  fi
}

require_exe() {
  if [[ ! -x "$1" ]]; then
    log "ERROR: executable not found: $1"
    exit 1
  fi
}

stage1_done() {
  local gse="$1"
  [[ -s "${PROJECT_ROOT}/analysis/${gse}/outputs/database/${gse}_APAinfo.csv" ]]
}

has_bam_for_gse() {
  local gse="$1"
  find "${BAM_SRC_ROOT}/${gse}/results" -mindepth 3 -maxdepth 3 -type f \
    -name "Aligned.sortedByCoord.out.bam" 2>/dev/null | grep -q .
}

check_stage234_tools() {
  local missing=0
  for tool in samtools bamCoverage bedtools parallel fimo miranda; do
    if ! command -v "$tool" >/dev/null 2>&1; then
      log "ERROR: required tool not in PATH for S2/S4: $tool"
      missing=1
    fi
  done
  if [[ "$missing" -ne 0 ]]; then
    log "Hint: set SAMTOOLS_ENV_BIN=/path/to/samtools/env/bin or activate the samtools env."
    exit 1
  fi
}

make_stage1_ok_list() {
  local ok_list="$1"
  local fail_list="$2"
  : > "$ok_list"
  : > "$fail_list"
  while IFS= read -r gse; do
    [[ "$gse" =~ ^GSE ]] || continue
    if stage1_done "$gse"; then
      echo "$gse" >> "$ok_list"
    else
      echo "$gse" >> "$fail_list"
    fi
  done < "$GSE_LIST"
  log "Stage1 OK list: $(grep -c '^GSE' "$ok_list" || true); Stage1 still missing: $(grep -c '^GSE' "$fail_list" || true)"
}

make_bam_ready_list() {
  local in_list="$1"
  local out_list="$2"
  local no_bam="$3"
  : > "$out_list"
  : > "$no_bam"
  while IFS= read -r gse; do
    [[ "$gse" =~ ^GSE ]] || continue
    if has_bam_for_gse "$gse"; then
      echo "$gse" >> "$out_list"
    else
      echo "$gse" >> "$no_bam"
    fi
  done < "$in_list"
  log "S2 BAM-ready GSE: $(grep -c '^GSE' "$out_list" || true); no-BAM GSE: $(grep -c '^GSE' "$no_bam" || true)"
}

run_stage1_one() {
  local gse="$1"
  local idx="$2"
  local total="$3"
  local log_file="${LOG_ROOT}/S1_${gse}.log"
  local status_file="${LOG_ROOT}/S1_${gse}.status"
  local force_flag=""
  local bind_flag=""

  [[ "$FORCE_STAGE1" == "1" ]] && force_flag="-f"
  [[ "$SKIP_BINDPLOTS" == "1" ]] && bind_flag="--skip-bindplots"

  log "S1 [$idx/$total] START $gse force=${FORCE_STAGE1} matrix_src=${MATRIX_SRC_ROOT} matrix=${MATRIX_SUBDIR}"

  if [[ "$FORCE_STAGE1" != "1" ]] && stage1_done "$gse"; then
    printf 'skipped_existing\n' > "$status_file"
    log "S1 [$idx/$total] SKIP $gse APAinfo exists"
    return 0
  fi

  (
    set -e
    cd "$PROJECT_ROOT"
    "$RSCRIPT" "${PROJECT_ROOT}/scripts/starsolo_mtx_to_h5.R" \
      "$gse" "$MATRIX_SRC_ROOT" "${PROJECT_ROOT}/raw_data" "$MATRIX_SUBDIR"
    env \
      RSCRIPT="$RSCRIPT" \
      LLM_CONFIG_FILE="$LLM_CONFIG_FILE" \
      LLM_MODEL="$LLM_MODEL" \
      LLM_BASE_URL="$LLM_BASE_URL" \
      bash "${PROJECT_ROOT}/scripts/04_run_full_pipeline.sh" \
        -g "$gse" --skip-transfer $force_flag $bind_flag
  ) > "$log_file" 2>&1

  local exit_code=$?
  if [[ "$exit_code" -eq 0 ]]; then
    printf 'ok\n' > "$status_file"
    log "S1 [$idx/$total] OK $gse"
  else
    printf 'failed:%s\n' "$exit_code" > "$status_file"
    log "S1 [$idx/$total] FAIL $gse exit=$exit_code"
  fi
  return "$exit_code"
}

run_stage1_batch() {
  local total idx success fail skipped gse status
  total="$(grep -c '^GSE' "$GSE_LIST" || true)"
  idx=0
  success=0
  fail=0
  skipped=0

  log "Stage1 batch started; total=$total"
  while IFS= read -r gse; do
    [[ "$gse" =~ ^GSE ]] || continue
    idx=$((idx + 1))
    run_stage1_one "$gse" "$idx" "$total"
    status="$(cat "${LOG_ROOT}/S1_${gse}.status" 2>/dev/null || true)"
    case "$status" in
      ok) success=$((success + 1)) ;;
      skipped_existing) skipped=$((skipped + 1)) ;;
      *) fail=$((fail + 1)) ;;
    esac
  done < "$GSE_LIST"

  log "Stage1 batch finished; ok=$success skipped=$skipped failed=$fail total=$total"
}

run_stage234_batch() {
  check_stage234_tools

  local stage1_ok="${LOG_ROOT}/gse_stage1_ok.txt"
  local stage1_missing="${LOG_ROOT}/gse_stage1_missing.txt"
  local bam_list="${LOG_ROOT}/gse_stage1_ok_with_bam.txt"
  local no_bam="${LOG_ROOT}/gse_stage1_ok_without_bam.txt"

  make_stage1_ok_list "$stage1_ok" "$stage1_missing"
  if [[ ! -s "$stage1_ok" ]]; then
    log "Stage2/3/4 skipped: no GSE has APAinfo"
    return 1
  fi

  log "Stage2/3/4 batch started for $(grep -c '^GSE' "$stage1_ok" || true) Stage1-ready GSE"
  make_bam_ready_list "$stage1_ok" "$bam_list" "$no_bam"

  local s2_pid=""
  if [[ -s "$bam_list" ]]; then
    bash "${PROJECT_ROOT}/scripts/bam_to_bigwig/batch_bam_to_bigwig.sh" \
      -l "$bam_list" \
      --bam-src "$BAM_SRC_ROOT" \
      -c "$S2_CONCURRENT" \
      --parallel "$S2_PARALLEL" \
      --parallel-bw "$S2_PARALLEL_BW" \
      --threads "$S2_THREADS" \
      --cache-dir "$CACHE_DIR" \
      --skip-existing \
      --log-dir "${LOG_ROOT}/stage2_bam_to_bigwig" \
      > "${LOG_ROOT}/stage2_bam_to_bigwig.log" 2>&1 &
    s2_pid=$!
    log "Stage2 BAM->BigWig PID=$s2_pid"
  else
    log "Stage2 skipped: no Stage1-ready GSE with BAM"
  fi

  env RSCRIPT="$RSCRIPT" bash "${PROJECT_ROOT}/scripts/gsm_analysis/02_run_gsm_apa_exports.sh" \
    -l "$stage1_ok" \
    --skip-rna-dotplot \
    > "${LOG_ROOT}/stage3_gsm_export.log" 2>&1 &
  local s3_pid=$!
  log "Stage3 GSM export PID=$s3_pid"

  bash "${PROJECT_ROOT}/scripts/mechanism_tracks/00_run_mechanism_pipeline_v3.sh" \
    -l "$stage1_ok" \
    -c "$S4_CONCURRENT" \
    -j "$S4_JOBS" \
    --skip-existing \
    > "${LOG_ROOT}/stage4_mechanism_tracks.log" 2>&1 &
  local s4_pid=$!
  log "Stage4 mechanism tracks PID=$s4_pid"

  local fail=0 s2_exit=0 s3_exit=0 s4_exit=0
  if [[ -n "$s2_pid" ]]; then
    wait "$s2_pid"; s2_exit=$?
    [[ "$s2_exit" -ne 0 ]] && fail=1
    log "Stage2 finished exit=$s2_exit"
  fi

  wait "$s3_pid"; s3_exit=$?
  [[ "$s3_exit" -ne 0 ]] && fail=1
  log "Stage3 finished exit=$s3_exit"

  wait "$s4_pid"; s4_exit=$?
  [[ "$s4_exit" -ne 0 ]] && fail=1
  log "Stage4 finished exit=$s4_exit"

  if [[ "$fail" -eq 0 ]]; then
    log "Stage2/3/4 batch finished OK"
  else
    log "Stage2/3/4 batch finished with failures; inspect logs under $LOG_ROOT"
    return 1
  fi
}

main() {
  require_file "$GSE_LIST"
  require_exe "$RSCRIPT"

  log "nas32 new_bam repair S1-S4 started"
  log "GSE_LIST=$GSE_LIST"
  log "MATRIX_SRC_ROOT=$MATRIX_SRC_ROOT"
  log "BAM_SRC_ROOT=$BAM_SRC_ROOT"
  log "RSCRIPT=$RSCRIPT"
  log "SAMTOOLS_ENV_BIN=$SAMTOOLS_ENV_BIN"
  log "CACHE_DIR=$CACHE_DIR"
  log "LOG_ROOT=$LOG_ROOT"
  log "MATRIX_SUBDIR=$MATRIX_SUBDIR"
  log "LLM_CONFIG_FILE=$LLM_CONFIG_FILE"
  log "S2 params: concurrent=$S2_CONCURRENT parallel=$S2_PARALLEL parallel_bw=$S2_PARALLEL_BW threads=$S2_THREADS"
  log "S4 params: concurrent=$S4_CONCURRENT jobs=$S4_JOBS"

  if [[ "$RUN_STAGE1" == "1" ]]; then
    run_stage1_batch
  else
    log "Stage1 skipped by RUN_STAGE1=$RUN_STAGE1"
  fi

  if [[ "$RUN_STAGE234" == "1" ]]; then
    run_stage234_batch
  else
    log "Stage2/3/4 skipped by RUN_STAGE234=$RUN_STAGE234"
  fi

  log "nas32 new_bam repair S1-S4 finished"
}

main "$@"
