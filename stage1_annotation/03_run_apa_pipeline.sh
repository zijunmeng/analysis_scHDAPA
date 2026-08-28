#!/bin/bash
#===============================================================================
# 通用 APA 分析 Pipeline
# 功能: 对指定 GSE 数据集执行完整 APA 分析流程
#
#   Step 1: 01_merge.R                        — 合并各样本 PACds
#   Step 2: 02_movAPA.R                       — movAPA 分析 (QC/IP/注释/DEPAC/RUD/pas_heatmap/gpi_distribution)
#   Step 3: 03_apa_bindplots.R                — APA 可视化 + sequence_profile/sequence_logo/rbp_expression CSV
#   Step 4: 04_export_cell_type_specificity.R — 导出 pac_stats/pas_distribution/global_scatter/go_enrichment
#   Step 5: 05_export_APAinfo.R               — 导出 APAinfo CSV
#   Step 6: 06_export_correlation.R           — 导出 celltype_correlation CSV (APA + RNA)
#   Step 7: 09_export_rna_dotplot.R           — 导出 rna_dotplot CSV (child top2 + parent top5)
#   Step 8: 07_export_apa_glm.R               — 导出 apa_glm CSV (PDUI Pseudobulk effect decomposition)
#
# 用法:
#   bash 03_run_apa_pipeline.sh -g GSE106543
#   bash 03_run_apa_pipeline.sh -g GSE106543 -f          # 强制全部重跑
#   bash 03_run_apa_pipeline.sh -g GSE106543 --skip-bindplots
#   bash 03_run_apa_pipeline.sh -l gse_list.txt          # 批量执行
#===============================================================================

# ==============================================================================
# 0. 固定环境配置 (所有数据集共用)
# ==============================================================================
PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
LIB_PATH="/s1/SHARE/01_software/R_442_SeuratV5/library"
RSCRIPT="${RSCRIPT:-$(which Rscript 2>/dev/null)}"
if [ -z "$RSCRIPT" ] || [ ! -x "$RSCRIPT" ]; then
    echo "ERROR: Rscript not found. Set RSCRIPT env var or add Rscript to PATH." >&2
    exit 1
fi
# 自动设置 LD_LIBRARY_PATH，确保 R 能找到 conda 环境中的共享库（如 libglpk）
RSCRIPT_DIR="$(dirname "$(readlink -f "$RSCRIPT")")"
CONDA_LIB="${RSCRIPT_DIR}/../lib"
if [ -d "$CONDA_LIB" ]; then
    export LD_LIBRARY_PATH="${CONDA_LIB}:${LD_LIBRARY_PATH:-}"
fi
BASE_DIR="${PROJECT_ROOT}/raw_data"
ANALYSIS_ROOT="${PROJECT_ROOT}/analysis"

# PolyA_DB 参考注释文件
REF_ANNODB="${PROJECT_ROOT}/refs/apa/annodb.bed"

# Cell Type Specificity 导出参数
CELLTYPE_COLUMN="AI_Parent"
DISEASE_COLUMN="std_Disease_State"
SAMPLE_COLUMN="orig.ident"
SKIP_SEURAT_APA_ASSAY="${SKIP_SEURAT_APA_ASSAY:-0}"

# ==============================================================================
# 1. 解析命令行参数
# ==============================================================================
RED='\033[0;31m'
GREEN='\033[0;32m'
BLUE='\033[0;34m'
NC='\033[0m'

show_help() {
    echo "用法:"
    echo "  bash 03_run_apa_pipeline.sh -g <GSE_ID>              # 单个数据集"
    echo "  bash 03_run_apa_pipeline.sh -l <gse_list.txt>        # 从文件批量执行"
    echo ""
    echo "选项:"
    echo "  -g, --gse <ID>         GSE 编号"
    echo "  -l, --list <file>      GSE 列表文件 (每行一个 GSE 编号)"
    echo "  -f, --force            强制全部重跑 (忽略已有输出)"
    echo "  --skip-bindplots       跳过 Step 3 (APA 可视化)"
    echo "  --skip-rna-dotplot     跳过 Step 7 (rna_dotplot CSV)"
    echo "  -h, --help             显示帮助"
    exit 0
}

DATASET_ID=""
GSE_LIST_FILE=""
FORCE_RERUN=false
SKIP_BINDPLOTS=false
SKIP_RNA_DOTPLOT=false

while [[ $# -gt 0 ]]; do
    case $1 in
        -g|--gse) DATASET_ID="$2"; shift 2 ;;
        -l|--list) GSE_LIST_FILE="$2"; shift 2 ;;
        -f|--force) FORCE_RERUN=true; shift ;;
        --skip-bindplots) SKIP_BINDPLOTS=true; shift ;;
        --skip-rna-dotplot|--skip_rna_dotplot) SKIP_RNA_DOTPLOT=true; shift ;;
        -h|--help) show_help ;;
        *) echo -e "${RED}未知选项: $1${NC}"; exit 1 ;;
    esac
done

# ==============================================================================
# 批量模式: 从列表文件逐个执行
# ==============================================================================
if [ -n "$GSE_LIST_FILE" ]; then
    if [ ! -f "$GSE_LIST_FILE" ]; then
        echo -e "${RED}错误: 列表文件不存在: $GSE_LIST_FILE${NC}"
        exit 1
    fi
    TOTAL=$(grep -c '^GSE' "$GSE_LIST_FILE")
    CURRENT=0
    SUCCESS=0
    FAIL=0
    BATCH_START=$SECONDS
    SCRIPT_PATH="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
    FORCE_FLAG=""
    SKIP_FLAG=""
    SKIP_RNA_FLAG=""
    [ "$FORCE_RERUN" = true ] && FORCE_FLAG="-f"
    [ "$SKIP_BINDPLOTS" = true ] && SKIP_FLAG="--skip-bindplots"
    [ "$SKIP_RNA_DOTPLOT" = true ] && SKIP_RNA_FLAG="--skip-rna-dotplot"

    echo "=========================================================="
    echo -e "${BLUE}批量模式: 共 ${TOTAL} 个数据集${NC}"
    echo "列表文件: $GSE_LIST_FILE"
    echo "=========================================================="

    while IFS= read -r line; do
        [[ -z "$line" || ! "$line" =~ ^GSE ]] && continue
        GSE_ID=$(echo "$line" | tr -d '[:space:]')
        ((CURRENT++))

        echo ""
        echo "#################### [${CURRENT}/${TOTAL}] ${GSE_ID} ####################"

        GSE_START=$SECONDS
        bash "$SCRIPT_PATH" -g "$GSE_ID" $FORCE_FLAG $SKIP_FLAG $SKIP_RNA_FLAG
        if [ $? -eq 0 ]; then
            ((SUCCESS++))
        else
            ((FAIL++))
            echo -e "${RED}!!! ${GSE_ID} 失败，继续下一个...${NC}"
        fi
        GSE_ELAPSED=$(( SECONDS - GSE_START ))
        echo -e ">>> ${GSE_ID} 耗时: $(( GSE_ELAPSED / 3600 ))时$(( (GSE_ELAPSED % 3600) / 60 ))分$(( GSE_ELAPSED % 60 ))秒"
    done < "$GSE_LIST_FILE"

    echo ""
    BATCH_ELAPSED=$(( SECONDS - BATCH_START ))
    echo "=========================================================="
    echo -e "${BLUE}批量执行完成!${NC}"
    echo -e "成功: ${GREEN}${SUCCESS}${NC}, 失败: ${RED}${FAIL}${NC}, 总计: ${TOTAL}"
    echo "总耗时: $(( BATCH_ELAPSED / 3600 ))时$(( (BATCH_ELAPSED % 3600) / 60 ))分$(( BATCH_ELAPSED % 60 ))秒"
    echo "=========================================================="
    exit 0
fi

if [ -z "$DATASET_ID" ]; then
    echo -e "${RED}错误: 必须使用 -g 指定 GSE_ID 或 -l 指定列表文件${NC}"
    show_help
fi

# ==============================================================================
# 2. 推导数据集相关路径
# ==============================================================================
WORK_DIR="${ANALYSIS_ROOT}/${DATASET_ID}/scripts/apa"
LOG_DIR="${ANALYSIS_ROOT}/${DATASET_ID}/logs"

if [ ! -d "$WORK_DIR" ]; then
    echo -e "${RED}错误: 脚本目录不存在: $WORK_DIR${NC}"
    exit 1
fi

mkdir -p "${LOG_DIR}"
TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
LOG_FILE="${LOG_DIR}/full_pipeline_${TIMESTAMP}.log"

SAMPLE_COUNT=$(ls -d ${BASE_DIR}/${DATASET_ID}/GSM* 2>/dev/null | wc -l)

# ==============================================================================
# 3. 断点续跑逻辑
# ==============================================================================
run_step() {
    local description=$1
    local out_file=$2
    local cmd=$3

    echo "----------------------------------------------------------"
    if [ "$FORCE_RERUN" = false ] && [ -f "$out_file" ]; then
        echo ">>> [SKIP] $description"
        echo "    Reason: Output file already exists: $out_file"
    else
        echo ">>> [RUN] $description"
        eval "$cmd"
        if [ $? -ne 0 ]; then
            echo -e "${RED}!!! [ERROR] $description 失败，脚本停止。${NC}"
            exit 1
        fi
    fi
}

# ==============================================================================
# 4. 同步 R 脚本（从 GSE106543 模板复制）
# ==============================================================================
TEMPLATE_APA="${ANALYSIS_ROOT}/../scripts/templates/apa"
APA_SCRIPTS=("01_merge.R" "02_movAPA.R" "03_apa_bindplots.R" "04_export_cell_type_specificity.R" "05_export_APAinfo.R" "06_export_correlation.R" "07_export_apa_glm.R" "09_export_rna_dotplot.R")

for script in "${APA_SCRIPTS[@]}"; do
    cp "${TEMPLATE_APA}/${script}" "${WORK_DIR}/${script}"
    echo ">>> [SYNC] ${script} -> ${WORK_DIR}/"
done

# ==============================================================================
# 5. 执行 Pipeline
# ==============================================================================
exec > >(tee -a "${LOG_FILE}") 2>&1

cd "$WORK_DIR" || { echo -e "${RED}!!! 目录不存在: $WORK_DIR${NC}"; exit 1; }

PIPELINE_START=$SECONDS

echo "=========================================================="
echo -e "${BLUE}Full APA Pipeline + CSV Export for ${DATASET_ID}${NC}"
echo "=========================================================="
echo "Samples:        ${SAMPLE_COUNT}"
echo "Checkpoints:    $([ "$FORCE_RERUN" = true ] && echo 'OFF (Force Rerun)' || echo 'ON (Resume Mode)')"
echo "Skip Bindplots: ${SKIP_BINDPLOTS}"
echo "Skip RNA Dot:   ${SKIP_RNA_DOTPLOT}"
echo "Log:            ${LOG_FILE}"
echo "=========================================================="

# --- Step 1: Merge PACds ---
OUT_STEP1="${ANALYSIS_ROOT}/${DATASET_ID}/outputs/apa/merged_PACds_${DATASET_ID}_${SAMPLE_COUNT}samples.qs"

ANNODB_ARG=""
[ -f "$REF_ANNODB" ] && ANNODB_ARG="--ref_annodb '$REF_ANNODB'"

CMD_STEP1="$RSCRIPT 01_merge.R \
    --lib_path '$LIB_PATH' \
    --work_dir '$WORK_DIR' \
    --dataset '$DATASET_ID' \
    --base_dir '$BASE_DIR' \
    --out_dir '../../outputs/apa'"
run_step "Step 1: Merge PACds" "$OUT_STEP1" "$CMD_STEP1"

# --- Step 2: movAPA Analysis ---
OUT_STEP2="${ANALYSIS_ROOT}/${DATASET_ID}/outputs/apa/AllCellType_smartRUD_PolyA_Counts_${DATASET_ID}.qs"
SKIP_SEURAT_APA_ARG=""
[ "$SKIP_SEURAT_APA_ASSAY" = "1" ] && SKIP_SEURAT_APA_ARG="--skip_seurat_apa_assay"
CMD_STEP2="$RSCRIPT 02_movAPA.R \
    --lib_path '$LIB_PATH' \
    --renv '$LIB_PATH' \
    --dataset '$DATASET_ID' \
    --workdir '$ANALYSIS_ROOT' \
    $ANNODB_ARG \
    $SKIP_SEURAT_APA_ARG"
run_step "Step 2: movAPA Analysis" "$OUT_STEP2" "$CMD_STEP2"

# --- Step 3: APA Bindplots (可选) ---
if [ "$SKIP_BINDPLOTS" = false ]; then
    OUT_STEP3="${ANALYSIS_ROOT}/${DATASET_ID}/figures/apa/${DATASET_ID}_movStat_overview.pdf"
    CMD_STEP3="$RSCRIPT 03_apa_bindplots.R \
        --lib_path '$LIB_PATH' \
        --dataset '$DATASET_ID' \
        --workdir '$ANALYSIS_ROOT'"
    run_step "Step 3: APA Bindplots" "$OUT_STEP3" "$CMD_STEP3"
else
    echo "----------------------------------------------------------"
    echo ">>> [SKIP] Step 3: APA Bindplots (--skip-bindplots)"
fi

# --- Step 4: Cell Type Specificity CSV Export ---
OUT_STEP4="${ANALYSIS_ROOT}/${DATASET_ID}/outputs/database/${DATASET_ID}_pac_stats.csv"
CMD_STEP4="$RSCRIPT 04_export_cell_type_specificity.R \
    --lib_path '$LIB_PATH' \
    --dataset '$DATASET_ID' \
    --workdir '$ANALYSIS_ROOT' \
    --celltype_column '$CELLTYPE_COLUMN' \
    --disease_column '$DISEASE_COLUMN' \
    --go_padj 0.05 \
    --go_top_n 10 \
    --scatter_log2fc_thd 1.0"
run_step "Step 4: Cell Type Specificity CSV Export" "$OUT_STEP4" "$CMD_STEP4"

# --- Step 5: APAinfo CSV Export ---
OUT_STEP5="${ANALYSIS_ROOT}/${DATASET_ID}/outputs/database/${DATASET_ID}_APAinfo.csv"
CMD_STEP5="$RSCRIPT 05_export_APAinfo.R \
    --lib_path '$LIB_PATH' \
    --dataset '$DATASET_ID' \
    --workdir '$ANALYSIS_ROOT'"
run_step "Step 5: APAinfo CSV Export" "$OUT_STEP5" "$CMD_STEP5"

# --- Step 6: Celltype Correlation CSV Export ---
OUT_STEP6="${ANALYSIS_ROOT}/${DATASET_ID}/outputs/database/${DATASET_ID}_celltype_correlation.csv"
CMD_STEP6="$RSCRIPT 06_export_correlation.R \
    --lib_path '$LIB_PATH' \
    --dataset '$DATASET_ID' \
    --workdir '$ANALYSIS_ROOT' \
    --child_column 'AI_CellType' \
    --parent_column 'AI_Parent'"
run_step "Step 6: Celltype Correlation CSV Export" "$OUT_STEP6" "$CMD_STEP6"

# --- Step 7: RNA DotPlot CSV Export ---
if [ "$SKIP_RNA_DOTPLOT" = false ]; then
    OUT_STEP7="${ANALYSIS_ROOT}/${DATASET_ID}/outputs/database/${DATASET_ID}_rna_dotplot.csv"
    CMD_STEP7="$RSCRIPT 09_export_rna_dotplot.R \
        --lib_path '$LIB_PATH' \
        --dataset '$DATASET_ID' \
        --workdir '$ANALYSIS_ROOT'"
    run_step "Step 7: RNA DotPlot CSV Export" "$OUT_STEP7" "$CMD_STEP7"
else
    echo "----------------------------------------------------------"
    echo ">>> [SKIP] Step 7: RNA DotPlot CSV Export (--skip-rna-dotplot)"
fi

# --- Step 8: APA GLM CSV Export ---
OUT_STEP8="${ANALYSIS_ROOT}/${DATASET_ID}/outputs/database/${DATASET_ID}_apa_glm.csv"
CMD_STEP8="$RSCRIPT 07_export_apa_glm.R \
    --lib_path '$LIB_PATH' \
    --dataset '$DATASET_ID' \
    --workdir '$ANALYSIS_ROOT' \
    --disease_column '$DISEASE_COLUMN' \
    --sample_column '$SAMPLE_COLUMN' \
    --celltype_child 'AI_CellType' \
    --celltype_parent 'AI_Parent'"
run_step "Step 8: APA GLM CSV Export" "$OUT_STEP8" "$CMD_STEP8"

# ==============================================================================
# 5. 同步到 summary/database/<GSE_ID>/
# ==============================================================================
SUMMARY_DIR="${PROJECT_ROOT}/summary/database/${DATASET_ID}"
mkdir -p "$SUMMARY_DIR"
cp "${ANALYSIS_ROOT}/${DATASET_ID}/outputs/database/"* "$SUMMARY_DIR/" 2>/dev/null
echo ""
echo ">>> [SYNC] database 文件已同步至: ${SUMMARY_DIR}"

# 合并 pas_heatmap.csv + rna_dotplot.csv → celltype_heatmap.csv
RNA_DOT="${SUMMARY_DIR}/${DATASET_ID}_rna_dotplot.csv"
PAS_HEAT="${SUMMARY_DIR}/${DATASET_ID}_pas_heatmap.csv"
CELL_HEAT="${SUMMARY_DIR}/${DATASET_ID}_celltype_heatmap.csv"

if [ -f "$RNA_DOT" ] && [ -f "$PAS_HEAT" ]; then
    $RSCRIPT -e "
.libPaths('${LIB_PATH}')
library(dplyr)
gse <- '${DATASET_ID}'
rna <- read.csv('${RNA_DOT}', stringsAsFactors=FALSE)
apa <- read.csv('${PAS_HEAT}', stringsAsFactors=FALSE)

# RNA 转统一 schema（兼容新旧两种格式）
if ('CellType' %in% colnames(rna)) {
  rna_new <- data.frame(
    study_id=gse, modality='RNA', comparison='All', granularity='child',
    pas_type=NA_character_, cell_type=rna[['CellType']], gene=rna[['Gene']],
    z_score=rna[['AverageExpressionScaled']], pct_expressed=rna[['PercentExpressed']],
    stringsAsFactors=FALSE)
} else {
  rna_new <- rna
}

# APA 转统一 schema
if (!'modality' %in% colnames(apa)) {
  apa_new <- data.frame(
    study_id=apa[['study_id']], modality='APA',
    comparison=apa[['comparison']], granularity=apa[['granularity']],
    pas_type=apa[['pas_type']], cell_type=apa[['cell_type']],
    gene=apa[['gene']], z_score=apa[['z_score']],
    pct_expressed=NA_real_, stringsAsFactors=FALSE)
} else {
  apa_new <- apa
}

combined <- bind_rows(rna_new, apa_new)
write.csv(combined, '${CELL_HEAT}', row.names=FALSE, quote=TRUE)
cat('>>> celltype_heatmap.csv 生成完成:', nrow(combined), '行\n')
" 2>/dev/null
    echo ">>> [MERGE] celltype_heatmap.csv 已生成: ${CELL_HEAT}"
else
    echo ">>> [SKIP] celltype_heatmap.csv 合并跳过（缺少源文件）"
fi

# ==============================================================================
# 6. 完成
# ==============================================================================
PIPELINE_ELAPSED=$(( SECONDS - PIPELINE_START ))
echo ""
echo "=========================================================="
echo -e "${GREEN}Full Pipeline Completed Successfully!${NC}"
echo "Dataset:    ${DATASET_ID}"
echo "APA Output: ${ANALYSIS_ROOT}/${DATASET_ID}/outputs/apa/"
echo "CSV Output: ${ANALYSIS_ROOT}/${DATASET_ID}/outputs/database/"
echo "Summary:    ${SUMMARY_DIR}"
echo "总耗时: $(( PIPELINE_ELAPSED / 3600 ))时$(( (PIPELINE_ELAPSED % 3600) / 60 ))分$(( PIPELINE_ELAPSED % 60 ))秒"
echo "Log:        ${LOG_FILE}"
echo "=========================================================="
