#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/s1/SHARE/03_scHDAPA}"
RSCRIPT="${RSCRIPT:-/s1/mengzijun/anaconda3/envs/r442/bin/Rscript}"
LOG_ROOT="${LOG_ROOT:-${PROJECT_ROOT}/scripts/logs/nas23_remaining_0618_step5_and_gse253462_$(date +%Y%m%d_%H%M%S)}"
LLM_CONFIG_FILE="${LLM_CONFIG_FILE:-${PROJECT_ROOT}/refs/api_keys/glm5_api.txt}"
LLM_FALLBACK_MODE="${LLM_FALLBACK_MODE:-heuristic}"

mkdir -p "$LOG_ROOT"

log() {
  printf '[%s] %s\n' "$(date '+%F %T')" "$*" | tee -a "${LOG_ROOT}/master.log"
}

run_step5_only() {
  local gse="$1"
  local work_dir="${PROJECT_ROOT}/analysis/${gse}/scripts/rna"
  local input_file="${PROJECT_ROOT}/analysis/${gse}/outputs/rna/seu_clustered.qs"
  local out_file="${PROJECT_ROOT}/analysis/${gse}/outputs/rna/seu_annotated_AI_${gse}.qs"
  local log_file="${LOG_ROOT}/${gse}_rna_step5.log"

  if [[ ! -d "$work_dir" || ! -f "$input_file" ]]; then
    log "RNA Step5 SKIP ${gse}: missing Step4 object"
    return 1
  fi

  cp "${PROJECT_ROOT}/scripts/templates/rna/05_rna_annotation_llm.R" "${work_dir}/05_rna_annotation_llm.R"
  log "RNA Step5 START ${gse}"
  if env \
      RSCRIPT="$RSCRIPT" \
      LLM_CONFIG_FILE="$LLM_CONFIG_FILE" \
      LLM_FALLBACK_MODE="$LLM_FALLBACK_MODE" \
      "$RSCRIPT" "${work_dir}/05_rna_annotation_llm.R" \
        --lib_path "/s1/SHARE/01_software/R_442_SeuratV5/library" \
        --work_dir "$work_dir" \
        --input_file "$input_file" \
        --dataset "$gse" \
        --out_dir "../../outputs/rna" \
        --plot_dir "../../figures/rna" \
        --api_key_file "$LLM_CONFIG_FILE" \
        --prompt_file "${PROJECT_ROOT}/refs/rna/自动化注释提示词v42.md" \
        --cluster_res "RNA_snn_res.1" \
        --utils_path "${PROJECT_ROOT}/utils/rna/01_rna_qc_annotation_utils.R" \
      > "$log_file" 2>&1; then
    if [[ -f "$out_file" ]]; then
      log "RNA Step5 OK ${gse}"
    else
      log "RNA Step5 FAIL ${gse}: output missing"
      return 1
    fi
  else
    log "RNA Step5 FAIL ${gse}; see ${log_file}"
    return 1
  fi
}

run_apa_big_object_fix() {
  local gse="GSE253462"
  local apa_dir="${PROJECT_ROOT}/analysis/${gse}/outputs/apa"
  local rna_dir="${PROJECT_ROOT}/analysis/${gse}/outputs/rna"
  local log_file="${LOG_ROOT}/${gse}_apa_big_object_fix.log"

  log "APA big-object START ${gse}"
  if [[ ! -f "${rna_dir}/seu_annotated_AI_${gse}.qs" ]]; then
    log "APA big-object FAIL ${gse}: annotated RNA object missing"
    return 1
  fi
  if [[ ! -f "${apa_dir}/AllCellType_smartRUD_${gse}.qs" || ! -f "${apa_dir}/AllCellType_PolyACounts_${gse}.qs" ]]; then
    log "APA big-object FAIL ${gse}: external APA qs missing"
    return 1
  fi

  "$RSCRIPT" -e '
    suppressPackageStartupMessages({library(qs); library(Seurat)})
    project_root <- Sys.getenv("PROJECT_ROOT", unset = "/s1/SHARE/03_scHDAPA")
    gse <- "GSE253462"
    apa_dir <- file.path(project_root, "analysis", gse, "outputs", "apa")
    rna_dir <- file.path(project_root, "analysis", gse, "outputs", "rna")
    seu <- qread(file.path(rna_dir, paste0("seu_annotated_AI_", gse, ".qs")))
    seu$APA_assay_external <- TRUE
    seu$APA_smartRUD_file <- paste0("AllCellType_smartRUD_", gse, ".qs")
    seu$APA_PolyACounts_file <- paste0("AllCellType_PolyACounts_", gse, ".qs")
    qsave(seu, file.path(apa_dir, paste0("AllCellType_smartRUD_PolyA_Counts_", gse, ".qs")))
  ' > "$log_file" 2>&1

  log "APA big-object OK ${gse}"
}

main() {
  cd "$PROJECT_ROOT"
  log "nas23 remaining repair helper started"
  run_step5_only "GSE197677"
  run_step5_only "GSE215451"
  run_apa_big_object_fix
  log "helper finished"
}

main "$@"
