#!/usr/bin/env bash
set -uo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/s1/SHARE/03_scHDAPA}"
SRC_ROOT="${SRC_ROOT:-/nas23/lab/Mingki/new_1}"
RSCRIPT="${RSCRIPT:-/s1/mengzijun/anaconda3/envs/r442/bin/Rscript}"
SAMTOOLS_ENV_BIN="${SAMTOOLS_ENV_BIN:-/s1/mengzijun/anaconda3/envs/samtools/bin}"
CACHE_DIR="${CACHE_DIR:-/s972/mengzijun/tmp/nas23_remaining_0618_repair}"
LOG_ROOT="${LOG_ROOT:-${PROJECT_ROOT}/scripts/logs/nas23_remaining_0618_repair_$(date +%Y%m%d_%H%M%S)}"

RNA_LIST="${RNA_LIST:-${PROJECT_ROOT}/scripts/gse_id_dir/nas23_0618_rna_retry.txt}"
APA_LIST="${APA_LIST:-${PROJECT_ROOT}/scripts/gse_id_dir/nas23_0618_apa_retry.txt}"
DOWNSTREAM_LIST="${DOWNSTREAM_LIST:-${PROJECT_ROOT}/scripts/gse_id_dir/nas23_0618_downstream_fix.txt}"
APA_PREFILTER_CELL_DIR="${APA_PREFILTER_CELL_DIR:-${CACHE_DIR}/apa_keep_cells}"

S2_CONCURRENT="${S2_CONCURRENT:-1}"
S2_PARALLEL="${S2_PARALLEL:-12}"
S2_PARALLEL_BW="${S2_PARALLEL_BW:-6}"
S2_THREADS="${S2_THREADS:-4}"
S4_CONCURRENT="${S4_CONCURRENT:-1}"
S4_JOBS="${S4_JOBS:-16}"

mkdir -p "$LOG_ROOT" "$CACHE_DIR" "$APA_PREFILTER_CELL_DIR"
export PATH="${SAMTOOLS_ENV_BIN}:${PATH}"

log() {
  printf '[%s] %s\n' "$(date '+%F %T')" "$*" | tee -a "${LOG_ROOT}/master.log"
}

run_rna_retry_one() {
  local gse="$1"
  local log_file="${LOG_ROOT}/${gse}_rna_retry.log"
  local status_file="${LOG_ROOT}/${gse}.rna.status"
  local work_dir="${PROJECT_ROOT}/analysis/${gse}/scripts/rna"
  local input_file="${PROJECT_ROOT}/analysis/${gse}/outputs/rna/seu_clustered.qs"
  local out_file="${PROJECT_ROOT}/analysis/${gse}/outputs/rna/seu_annotated_AI_${gse}.qs"

  log "RNA RETRY START ${gse}: Step5 only with heuristic fallback"
  if [[ ! -d "$work_dir" || ! -f "$input_file" ]]; then
    printf 'failed:missing_step4\n' > "$status_file"
    log "RNA RETRY FAIL ${gse}: missing work_dir or Step4 object"
    return 1
  fi

  cp "${PROJECT_ROOT}/scripts/templates/rna/05_rna_annotation_llm.R" "${work_dir}/05_rna_annotation_llm.R"
  if env \
      RSCRIPT="$RSCRIPT" \
      LLM_CONFIG_FILE="${LLM_CONFIG_FILE:-${PROJECT_ROOT}/refs/api_keys/glm5_api.txt}" \
      LLM_FALLBACK_MODE="${LLM_FALLBACK_MODE:-heuristic}" \
      RUN_CLUSTREE=FALSE \
      "$RSCRIPT" "${work_dir}/05_rna_annotation_llm.R" \
        --lib_path "/s1/SHARE/01_software/R_442_SeuratV5/library" \
        --work_dir "$work_dir" \
        --input_file "$input_file" \
        --dataset "$gse" \
        --out_dir "../../outputs/rna" \
        --plot_dir "../../figures/rna" \
        --api_key_file "${LLM_CONFIG_FILE:-${PROJECT_ROOT}/refs/api_keys/glm5_api.txt}" \
        --prompt_file "${PROJECT_ROOT}/refs/rna/自动化注释提示词v42.md" \
        --cluster_res "RNA_snn_res.1" \
        --utils_path "${PROJECT_ROOT}/utils/rna/01_rna_qc_annotation_utils.R" \
      > "$log_file" 2>&1; then
    if [[ -f "$out_file" ]]; then
      printf 'ok\n' > "$status_file"
      log "RNA RETRY OK ${gse}"
    else
      printf 'failed:no_output\n' > "$status_file"
      log "RNA RETRY FAIL ${gse}: no annotated Seurat output"
      return 1
    fi
  else
    printf 'failed\n' > "$status_file"
    log "RNA RETRY FAIL ${gse}; see ${log_file}"
    return 1
  fi
}

run_apa_pipeline_one() {
  local gse="$1"
  local log_file="${LOG_ROOT}/${gse}_apa_pipeline.log"
  local status_file="${LOG_ROOT}/${gse}.apa_pipeline.status"
  local skip_assay=0
  [[ "$gse" == "GSE253462" ]] && skip_assay=1

  log "APA PIPELINE START ${gse}: skip_seurat_apa_assay=${skip_assay}"
  if env \
      RSCRIPT="$RSCRIPT" \
      SKIP_SEURAT_APA_ASSAY="$skip_assay" \
      bash "${PROJECT_ROOT}/scripts/03_run_apa_pipeline.sh" -g "$gse" -f --skip-bindplots --skip-rna-dotplot \
      > "$log_file" 2>&1; then
    printf 'ok\n' > "$status_file"
    log "APA PIPELINE OK ${gse}"
  else
    printf 'failed\n' > "$status_file"
    log "APA PIPELINE FAIL ${gse}; see ${log_file}"
    return 1
  fi
}

filter_stage1_ok_list() {
  local input="$1"
  local output="$2"
  : > "$output"
  local gse
  while IFS= read -r gse; do
    [[ "$gse" =~ ^GSE ]] || continue
    if [[ -f "${PROJECT_ROOT}/analysis/${gse}/outputs/database/${gse}_APAinfo.csv" ]]; then
      echo "$gse" >> "$output"
    else
      log "DOWNSTREAM SKIP ${gse}: APAinfo missing"
    fi
  done < "$input"
}

main() {
  cd "$PROJECT_ROOT" || exit 1
  log "nas23 remaining 0618 repair started"
  log "SRC_ROOT=$SRC_ROOT"
  log "RSCRIPT=$RSCRIPT"
  log "SAMTOOLS_ENV_BIN=$SAMTOOLS_ENV_BIN"
  log "CACHE_DIR=$CACHE_DIR"
  log "LOG_ROOT=$LOG_ROOT"
  log "RNA_LIST=$RNA_LIST"
  log "APA_LIST=$APA_LIST"
  log "DOWNSTREAM_LIST=$DOWNSTREAM_LIST"

  local gse
  if [[ -f "$RNA_LIST" ]]; then
    while IFS= read -r gse; do
      [[ "$gse" =~ ^GSE ]] || continue
      if [[ "$gse" == "GSE197677" || "$gse" == "GSE215451" ]]; then
        run_rna_retry_one "$gse" || true
      fi
    done < "$RNA_LIST"
  fi

  for gse in GSE197677 GSE215451 GSE253462; do
    run_apa_pipeline_one "$gse" || true
  done

  local stage1_ok="${LOG_ROOT}/downstream_stage1_ok.txt"
  filter_stage1_ok_list "$DOWNSTREAM_LIST" "$stage1_ok"
  local stage1_ok_s3="${LOG_ROOT}/downstream_stage1_ok_for_s3.txt"
  grep -v '^GSE253462$' "$stage1_ok" > "$stage1_ok_s3" || true
  local n_ok
  n_ok="$(grep -c '^GSE' "$stage1_ok" || true)"
  local n_ok_s3
  n_ok_s3="$(grep -c '^GSE' "$stage1_ok_s3" || true)"
  log "DOWNSTREAM stage1_ok=${n_ok}; list=${stage1_ok}"
  log "DOWNSTREAM stage1_ok_for_s3=${n_ok_s3}; list=${stage1_ok_s3}"
  if [[ "$n_ok" -eq 0 ]]; then
    log "No downstream-ready GSE, stop"
    exit 1
  fi

  log "Stage2 BAM->BigWig START"
  bash "${PROJECT_ROOT}/scripts/bam_to_bigwig/batch_bam_to_bigwig.sh" \
    -l "$stage1_ok" \
    --bam-src "$SRC_ROOT" \
    -c "$S2_CONCURRENT" \
    --parallel "$S2_PARALLEL" \
    --parallel-bw "$S2_PARALLEL_BW" \
    --threads "$S2_THREADS" \
    --cache-dir "${CACHE_DIR}/bigwig_cache" \
    --skip-existing \
    --log-dir "${LOG_ROOT}/stage2_bam_to_bigwig" \
    > "${LOG_ROOT}/stage2_bam_to_bigwig.log" 2>&1
  local s2_exit=$?
  log "Stage2 BAM->BigWig FINISHED exit=${s2_exit}"

  log "Stage3 GSM export START"
  local s3_exit=0
  if [[ "$n_ok_s3" -gt 0 ]]; then
    env RSCRIPT="$RSCRIPT" bash "${PROJECT_ROOT}/scripts/gsm_analysis/02_run_gsm_apa_exports.sh" \
      -l "$stage1_ok_s3" \
      --skip-rna-dotplot \
      > "${LOG_ROOT}/stage3_gsm_export.log" 2>&1
    s3_exit=$?
  else
    log "Stage3 GSM export SKIP: no non-GSE253462 datasets"
  fi
  log "Stage3 GSM export FINISHED exit=${s3_exit}"

  log "Stage4 mechanism tracks START"
  bash "${PROJECT_ROOT}/scripts/mechanism_tracks/00_run_mechanism_pipeline_v3.sh" \
    -l "$stage1_ok" \
    -c "$S4_CONCURRENT" \
    -j "$S4_JOBS" \
    --skip-existing \
    > "${LOG_ROOT}/stage4_mechanism_tracks.log" 2>&1
  local s4_exit=$?
  log "Stage4 mechanism tracks FINISHED exit=${s4_exit}"

  if [[ "$s2_exit" -ne 0 || "$s3_exit" -ne 0 || "$s4_exit" -ne 0 ]]; then
    log "nas23 remaining 0618 repair finished with downstream failures: S2=${s2_exit} S3=${s3_exit} S4=${s4_exit}"
    exit 1
  fi

  log "nas23 remaining 0618 repair finished"
}

main "$@"
