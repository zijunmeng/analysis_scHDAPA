#!/bin/bash
#===============================================================================
# 通用 RNA 分析 Pipeline
# 功能: 对指定 GSE 数据集执行 Step 1-5 的 RNA 分析流程
#
# 用法:
#   bash run_rna_pipeline.sh -g GSE130157
#   bash run_rna_pipeline.sh -g GSE130157 -f          # 强制全部重跑
#
# 批量执行:
#   for id in GSE106543 GSE130157 GSE111014; do
#       bash run_rna_pipeline.sh -g $id
#   done
#
# 或从文件读取:
#   while read id; do
#       bash run_rna_pipeline.sh -g $id
#   done < gse_list.txt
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
UTILS_PATH="${PROJECT_ROOT}/utils/rna/01_rna_qc_annotation_utils.R"
BASE_DIR="${PROJECT_ROOT}/raw_data"
API_KEY_FILE="${LLM_CONFIG_FILE:-${API_KEY_FILE:-${PROJECT_ROOT}/refs/api_keys/glm5_api.txt}}"
PROMPT_FILE="${PROJECT_ROOT}/refs/rna/自动化注释提示词v42.md"
LLM_MODEL="${LLM_MODEL:-}"
LLM_BASE_URL="${LLM_BASE_URL:-}"

# 算法参数
QC_NMADS="${QC_NMADS:-3}"
MIN_FEATURES="${MIN_FEATURES:-200}"
MAX_MITO="${MAX_MITO:-25}"
DECONTX_NMADS="${DECONTX_NMADS:-3}"
DECONTX_MAX_THRESHOLD="${DECONTX_MAX_THRESHOLD:-0.5}"
MIN_CELLS_FOR_DECONTX="${MIN_CELLS_FOR_DECONTX:-50}"
CLUSTERING_N_FEATURES="${CLUSTERING_N_FEATURES:-3000}"
CLUSTERING_RES="${CLUSTERING_RES:-1.0}"
RUN_CLUSTREE="${RUN_CLUSTREE:-TRUE}"

# ==============================================================================
# 1. 解析命令行参数
# ==============================================================================
RED='\033[0;31m'
GREEN='\033[0;32m'
BLUE='\033[0;34m'
NC='\033[0m'

show_help() {
    echo "用法:"
    echo "  bash run_rna_pipeline.sh -g <GSE_ID>              # 单个数据集"
    echo "  bash run_rna_pipeline.sh -l <gse_list.txt>        # 从文件批量执行"
    echo ""
    echo "选项:"
    echo "  -g, --gse <ID>       GSE 编号"
    echo "  -l, --list <file>    GSE 列表文件 (每行一个 GSE 编号)"
    echo "  -f, --force          强制全部重跑 (忽略已有输出)"
    echo "  -h, --help           显示帮助"
    exit 0
}

DATASET_ID=""
GSE_LIST_FILE=""
FORCE_RERUN=false

while [[ $# -gt 0 ]]; do
    case $1 in
        -g|--gse) DATASET_ID="$2"; shift 2 ;;
        -l|--list) GSE_LIST_FILE="$2"; shift 2 ;;
        -f|--force) FORCE_RERUN=true; shift ;;
        -h|--help) show_help ;;
        *) echo -e "${RED}未知选项: $1${NC}"; exit 1 ;;
    esac
done

# 如果指定了列表文件，递归调用自身逐个执行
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
    [ "$FORCE_RERUN" = true ] && FORCE_FLAG="-f"

    echo "=========================================================="
    echo -e "${BLUE}批量模式: 共 ${TOTAL} 个数据集${NC}"
    echo "列表文件: $GSE_LIST_FILE"
    echo "=========================================================="

    while IFS= read -r line; do
        # 跳过空行和非 GSE 开头的行
        [[ -z "$line" || ! "$line" =~ ^GSE ]] && continue
        GSE_ID=$(echo "$line" | tr -d '[:space:]')
        ((CURRENT++))

        echo ""
        echo "#################### [${CURRENT}/${TOTAL}] ${GSE_ID} ####################"

        GSE_START=$SECONDS
        bash "$SCRIPT_PATH" -g "$GSE_ID" $FORCE_FLAG
        if [ $? -eq 0 ]; then
            ((SUCCESS++))
        else
            ((FAIL++))
            echo -e "${RED}!!! ${GSE_ID} 失败，继续下一个...${NC}"
        fi
        GSE_ELAPSED=$(( SECONDS - GSE_START ))
        echo -e ">>> ${GSE_ID} 耗时: $(( GSE_ELAPSED / 60 ))分$(( GSE_ELAPSED % 60 ))秒"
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
WORK_DIR="${PROJECT_ROOT}/analysis/${DATASET_ID}/scripts/rna"
OUT_DIR="../../outputs/rna"
PLOT_DIR="../../figures/rna"

# 检查脚本目录是否存在
if [ ! -d "$WORK_DIR" ]; then
    echo -e "${RED}错误: 脚本目录不存在: $WORK_DIR${NC}"
    echo "请先运行: bash ${PROJECT_ROOT}/scripts/init_gse_directory.sh -g $DATASET_ID"
    exit 1
fi

# 自动扫描样本
SAMPLES=$(ls -d ${BASE_DIR}/${DATASET_ID}/GSM* 2>/dev/null | xargs -n1 basename | paste -sd,)
if [ -z "$SAMPLES" ]; then
    echo -e "${RED}错误: 在 ${BASE_DIR}/${DATASET_ID}/ 下未找到 GSM 样本目录${NC}"
    exit 1
fi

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
TEMPLATE_RNA="${PROJECT_ROOT}/scripts/templates/rna"
RNA_SCRIPTS=("01_rna_loading_qc.R" "02_rna_doublets_detecting.R" "03_rna_ambient_RNA_removal.R" "04_rna_clustering.R" "05_rna_annotation_llm.R")

for script in "${RNA_SCRIPTS[@]}"; do
    cp "${TEMPLATE_RNA}/${script}" "${WORK_DIR}/${script}"
    echo ">>> [SYNC] ${script} -> ${WORK_DIR}/"
done

# ==============================================================================
# 5. 执行 Pipeline
# ==============================================================================
cd "$WORK_DIR" || exit

PIPELINE_START=$SECONDS
SAMPLE_COUNT=$(echo "$SAMPLES" | tr ',' '\n' | wc -l)
echo "=========================================================="
echo -e "${BLUE}Starting Pipeline for ${DATASET_ID}${NC}"
echo "Samples: ${SAMPLE_COUNT} (${SAMPLES})"
echo "Checkpoints: $([ "$FORCE_RERUN" = true ] && echo "OFF (Force Rerun)" || echo "ON (Resume Mode)")"
echo "=========================================================="

# --- Step 1: Loading & Basic QC ---
OUT_STEP1="$OUT_DIR/seu_after_basic_filtering.qs"
CMD_STEP1="$RSCRIPT 01_rna_loading_qc.R \
    --lib_path '$LIB_PATH' --work_dir '$WORK_DIR' \
    --dataset '$DATASET_ID' --base_dir '$BASE_DIR' --samples '$SAMPLES' \
    --out_dir '$OUT_DIR' --plot_dir '$PLOT_DIR' \
    --nmads '$QC_NMADS' --min_features '$MIN_FEATURES' --max_mito '$MAX_MITO' \
    --utils_path '$UTILS_PATH'"
run_step "Step 1: Loading and Basic QC" "$OUT_STEP1" "$CMD_STEP1"

# --- Step 2: Doublet Detection ---
OUT_STEP2="$OUT_DIR/seu_after_rm_db.qs"
CMD_STEP2="$RSCRIPT 02_rna_doublets_detecting.R \
    --lib_path '$LIB_PATH' --work_dir '$WORK_DIR' \
    --input_file '$OUT_STEP1' \
    --out_dir '$OUT_DIR' --plot_dir '$PLOT_DIR' \
    --utils_path '$UTILS_PATH'"
run_step "Step 2: Doublet Detection" "$OUT_STEP2" "$CMD_STEP2"

# --- Step 3: Ambient RNA Removal ---
OUT_STEP3="$OUT_DIR/seu_after_decontx.qs"
CMD_STEP3="$RSCRIPT 03_rna_ambient_RNA_removal.R \
    --lib_path '$LIB_PATH' --work_dir '$WORK_DIR' \
    --input_file '$OUT_STEP2' \
    --out_dir '$OUT_DIR' --plot_dir '$PLOT_DIR' \
    --nmads '$DECONTX_NMADS' --max_threshold '$DECONTX_MAX_THRESHOLD' --min_cells '$MIN_CELLS_FOR_DECONTX' \
    --utils_path '$UTILS_PATH'"
run_step "Step 3: Ambient RNA Removal" "$OUT_STEP3" "$CMD_STEP3"

# --- Step 4: Clustering & Harmony ---
OUT_STEP4="$OUT_DIR/seu_clustered.qs"
CMD_STEP4="$RSCRIPT 04_rna_clustering.R \
    --lib_path '$LIB_PATH' \
    --work_dir '$WORK_DIR' \
    --input_file '$OUT_STEP3' \
    --out_dir '$OUT_DIR' \
    --plot_dir '$PLOT_DIR' \
    --n_features '$CLUSTERING_N_FEATURES' \
    --default_res '$CLUSTERING_RES' \
    --run_clustree '$RUN_CLUSTREE' \
    --utils_path '$UTILS_PATH'"
run_step "Step 4: Clustering & Harmony" "$OUT_STEP4" "$CMD_STEP4"

# --- Step 5: LLM Annotation ---
OUT_STEP5="$OUT_DIR/seu_annotated_AI_${DATASET_ID}.qs"
CMD_STEP5="$RSCRIPT 05_rna_annotation_llm.R \
    --lib_path '$LIB_PATH' --work_dir '$WORK_DIR' \
    --input_file '$OUT_STEP4' \
    --dataset '$DATASET_ID' \
    --out_dir '$OUT_DIR' --plot_dir '$PLOT_DIR' \
    --api_key_file '$API_KEY_FILE' \
    --prompt_file '$PROMPT_FILE' \
    --cluster_res 'RNA_snn_res.1' \
    ${LLM_MODEL:+--model '$LLM_MODEL'} \
    ${LLM_BASE_URL:+--base_url '$LLM_BASE_URL'} \
    --utils_path '$UTILS_PATH'"
run_step "Step 5: LLM Cell Type Annotation" "$OUT_STEP5" "$CMD_STEP5"

echo ""
PIPELINE_ELAPSED=$(( SECONDS - PIPELINE_START ))
echo "=========================================================="
echo -e "${GREEN}Pipeline Completed Successfully!${NC}"
echo "Final Object: $OUT_STEP5"
echo "总耗时: $(( PIPELINE_ELAPSED / 3600 ))时$(( (PIPELINE_ELAPSED % 3600) / 60 ))分$(( PIPELINE_ELAPSED % 60 ))秒"
echo "=========================================================="
