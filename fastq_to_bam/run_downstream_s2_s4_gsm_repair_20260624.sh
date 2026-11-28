#!/usr/bin/env bash
# Repair downstream S2 BigWig, S3 GSM export, S4 mechanism and sync public outputs.

set -uo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/s1/SHARE/03_scHDAPA}"
GSE_LIST="${GSE_LIST:?Set GSE_LIST}"
SRC_ROOT="${SRC_ROOT:-/nas23/lab/Mingki/new_1}"
RSCRIPT="${RSCRIPT:-/s1/mengzijun/anaconda3/envs/r442/bin/Rscript}"
SAMTOOLS_ENV_BIN="${SAMTOOLS_ENV_BIN:-/s1/mengzijun/anaconda3/envs/samtools/bin}"
CACHE_DIR="${CACHE_DIR:-/s2/mengzijun/tmp/downstream_s2_s4_gsm_20260624}"
LOG_ROOT="${LOG_ROOT:-${PROJECT_ROOT}/scripts/logs/downstream_s2_s4_gsm_20260624_$(date +%Y%m%d_%H%M%S)}"

S2_CONCURRENT="${S2_CONCURRENT:-1}"
S2_PARALLEL="${S2_PARALLEL:-24}"
S2_PARALLEL_BW="${S2_PARALLEL_BW:-8}"
S2_THREADS="${S2_THREADS:-6}"
S4_CONCURRENT="${S4_CONCURRENT:-1}"
S4_JOBS="${S4_JOBS:-16}"
RUN_S2="${RUN_S2:-1}"
RUN_S3="${RUN_S3:-1}"
RUN_S4="${RUN_S4:-1}"
SYNC_PUBLIC="${SYNC_PUBLIC:-1}"

mkdir -p "$LOG_ROOT" "$CACHE_DIR"
cd "$PROJECT_ROOT" || exit 1
if [[ -n "$SAMTOOLS_ENV_BIN" ]]; then
  export PATH="${SAMTOOLS_ENV_BIN}:${PATH}"
fi

log() {
  printf '[%s] %s\n' "$(date '+%F %T')" "$*" | tee -a "${LOG_ROOT}/master.log"
}

wait_and_record() {
  local pid="$1"
  local name="$2"
  local rc=0
  wait "$pid" || rc=$?
  log "${name} finished exit=${rc}"
  return "$rc"
}

main() {
  log "downstream repair started"
  log "GSE_LIST=${GSE_LIST}"
  log "SRC_ROOT=${SRC_ROOT}"
  log "RSCRIPT=${RSCRIPT}"
  log "SAMTOOLS_ENV_BIN=${SAMTOOLS_ENV_BIN}"
  log "CACHE_DIR=${CACHE_DIR}"
  log "S2 concurrent=${S2_CONCURRENT} parallel=${S2_PARALLEL} parallel_bw=${S2_PARALLEL_BW} threads=${S2_THREADS}"
  log "S4 concurrent=${S4_CONCURRENT} jobs=${S4_JOBS}"

  local pids=()
  local names=()

  if [[ "$RUN_S2" == "1" ]]; then
    bash scripts/bam_to_bigwig/batch_bam_to_bigwig.sh \
      -l "$GSE_LIST" \
      --bam-src "$SRC_ROOT" \
      -c "$S2_CONCURRENT" \
      --parallel "$S2_PARALLEL" \
      --parallel-bw "$S2_PARALLEL_BW" \
      --threads "$S2_THREADS" \
      --cache-dir "${CACHE_DIR}/bam_to_bigwig" \
      --skip-existing \
      --log-dir "${LOG_ROOT}/stage2_bam_to_bigwig" \
      > "${LOG_ROOT}/stage2_bam_to_bigwig.log" 2>&1 &
    local s2_pid="$!"
    pids+=("$s2_pid")
    names+=("S2 BigWig")
    log "S2 BigWig PID=${s2_pid}"
  fi

  if [[ "$RUN_S3" == "1" ]]; then
    env RSCRIPT="$RSCRIPT" bash scripts/gsm_analysis/02_run_gsm_apa_exports.sh \
      -l "$GSE_LIST" \
      --skip-rna-dotplot \
      > "${LOG_ROOT}/stage3_gsm_export.log" 2>&1 &
    local s3_pid="$!"
    pids+=("$s3_pid")
    names+=("S3 GSM export")
    log "S3 GSM export PID=${s3_pid}"
  fi

  if [[ "$RUN_S4" == "1" ]]; then
    env RSCRIPT="$RSCRIPT" bash scripts/mechanism_tracks/00_run_mechanism_pipeline_v3.sh \
      -l "$GSE_LIST" \
      -c "$S4_CONCURRENT" \
      -j "$S4_JOBS" \
      --skip-existing \
      > "${LOG_ROOT}/stage4_mechanism.log" 2>&1 &
    local s4_pid="$!"
    pids+=("$s4_pid")
    names+=("S4 mechanism")
    log "S4 mechanism PID=${s4_pid}"
  fi

  local fail=0
  local idx=0
  for pid in "${pids[@]}"; do
    if ! wait_and_record "$pid" "${names[$idx]}"; then
      fail=1
    fi
    idx=$((idx + 1))
  done

  if [[ "$SYNC_PUBLIC" == "1" ]]; then
    log "sync public outputs to summary + warehouse"
    while IFS= read -r gse; do
      [[ "$gse" =~ ^GSE ]] || continue
      python3 scripts/metadata/sync_one_gse_public_outputs_20260621.py \
        --gse "$gse" --database --gsm --coverage --mechanism --warehouse \
        > "${LOG_ROOT}/sync_${gse}.log" 2>&1
      rc=$?
      log "sync ${gse} exit=${rc}"
      [[ "$rc" -ne 0 ]] && fail=1
    done < "$GSE_LIST"
  fi

  if [[ "$fail" -ne 0 ]]; then
    log "downstream repair finished with failures"
    exit 1
  fi
  log "downstream repair finished OK"
}

main "$@"
