#!/bin/bash
#===============================================================================
# 04b_batch_scatter_pvalue.sh
# 批量为所有有多组比较的数据集重跑 global_scatter.csv (添加 p_value 列)
#
# 用法:
#   # 单个数据集
#   bash 04b_batch_scatter_pvalue.sh -g GSE111896
#
#   # 批量 (自动扫描所有有非空 global_scatter.csv 的数据集)
#   bash 04b_batch_scatter_pvalue.sh --all
#
#   # 指定列表文件
#   bash 04b_batch_scatter_pvalue.sh -l gse_list.txt
#
#   # 后台运行
#   nohup env RSCRIPT=~/anaconda3/envs/r442/bin/Rscript \
#       bash /s1/SHARE/03_scHDAPA/scripts/04b_batch_scatter_pvalue.sh --all \
#       > /s1/SHARE/03_scHDAPA/scripts/logs/batch_scatter_pvalue.log 2>&1 &
#===============================================================================

SCRIPTS_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
ANALYSIS_DIR="${PROJECT_ROOT}/analysis"
LIB_PATH="/s1/SHARE/01_software/R_442_SeuratV5/library"

RED='\033[0;31m'
GREEN='\033[0;32m'
BLUE='\033[0;34m'
YELLOW='\033[1;33m'
NC='\033[0m'

# --- Rscript 定位 ---
RSCRIPT="${RSCRIPT:-/s1/mengzijun/anaconda3/envs/r442/bin/Rscript}"
if [ ! -x "$RSCRIPT" ]; then
    echo -e "${RED}错误: Rscript 不存在: ${RSCRIPT}${NC}"
    exit 1
fi
# 自动设置 LD_LIBRARY_PATH
RSCRIPT_DIR="$(dirname "$(readlink -f "$RSCRIPT")")"
CONDA_LIB="${RSCRIPT_DIR}/../lib"
if [ -d "$CONDA_LIB" ]; then
    export LD_LIBRARY_PATH="${CONDA_LIB}:${LD_LIBRARY_PATH:-}"
fi
echo -e "${BLUE}使用 Rscript: ${RSCRIPT}${NC}"
echo -e "${BLUE}使用 LIB_PATH: ${LIB_PATH}${NC}"

# --- 参数解析 ---
DATASET_ID=""
GSE_LIST_FILE=""
SCAN_ALL=false

while [[ $# -gt 0 ]]; do
    case $1 in
        -g|--gse)   DATASET_ID="$2"; shift 2 ;;
        -l|--list)  GSE_LIST_FILE="$2"; shift 2 ;;
        --all)      SCAN_ALL=true; shift ;;
        -h|--help)
            echo "用法:"
            echo "  bash 04b_batch_scatter_pvalue.sh -g <GSE_ID>"
            echo "  bash 04b_batch_scatter_pvalue.sh -l <gse_list.txt>"
            echo "  bash 04b_batch_scatter_pvalue.sh --all"
            exit 0 ;;
        *) echo -e "${RED}未知选项: $1${NC}"; exit 1 ;;
    esac
done

# --- 构建数据集列表 ---
GSE_LIST=()

if [ -n "$DATASET_ID" ]; then
    GSE_LIST=("$DATASET_ID")
elif [ -n "$GSE_LIST_FILE" ]; then
    while IFS= read -r line; do
        [[ -z "$line" || ! "$line" =~ ^GSE ]] && continue
        GSE_LIST+=("$(echo "$line" | tr -d '[:space:]')")
    done < "$GSE_LIST_FILE"
elif [ "$SCAN_ALL" = true ]; then
    # 扫描所有有非空 global_scatter.csv 的数据集
    echo -e "${BLUE}>>> 扫描所有有多组比较的数据集...${NC}"
    for csv_file in "${ANALYSIS_DIR}"/GSE*/outputs/database/*_global_scatter.csv; do
        [ ! -f "$csv_file" ] && continue
        lines=$(wc -l < "$csv_file")
        if [ "$lines" -gt 2 ]; then
            gse=$(basename "$(dirname "$(dirname "$(dirname "$csv_file")")")")
            GSE_LIST+=("$gse")
        fi
    done
else
    echo -e "${RED}错误: 必须指定 -g, -l 或 --all${NC}"
    exit 1
fi

TOTAL=${#GSE_LIST[@]}
echo -e "${BLUE}>>> 待处理数据集: ${TOTAL} 个${NC}"
echo ""

# --- 批量执行 ---
CURRENT=0
SUCCESS=0
FAIL=0
SKIP=0
BATCH_START=$SECONDS

for GSE_ID in "${GSE_LIST[@]}"; do
    ((CURRENT++))
    echo -e "${BLUE}[${CURRENT}/${TOTAL}] ${GSE_ID}${NC}"

    # 检查必要文件是否存在
    SEU_FILE="${ANALYSIS_DIR}/${GSE_ID}/outputs/apa/AllCellType_smartRUD_PolyA_Counts_${GSE_ID}.qs"
    PD_FILE="${ANALYSIS_DIR}/${GSE_ID}/outputs/apa/AllCellType_scAPAtrapds3UTR_PD_${GSE_ID}.qs"

    if [ ! -f "$SEU_FILE" ] || [ ! -f "$PD_FILE" ]; then
        echo -e "  ${YELLOW}跳过: 缺少必要文件${NC}"
        ((SKIP++))
        continue
    fi

    GSE_START=$SECONDS
    "$RSCRIPT" "${SCRIPTS_DIR}/04b_add_scatter_pvalue.R" \
        --lib_path "$LIB_PATH" \
        --dataset "$GSE_ID" \
        --workdir "$ANALYSIS_DIR" \
        2>&1 | tail -5

    if [ ${PIPESTATUS[0]} -eq 0 ]; then
        ((SUCCESS++))
        echo -e "  ${GREEN}✓ 成功${NC}"
    else
        ((FAIL++))
        echo -e "  ${RED}✗ 失败${NC}"
    fi

    GSE_ELAPSED=$(( SECONDS - GSE_START ))
    echo -e "  耗时: ${GSE_ELAPSED}s"
    echo ""
done

# --- 汇总 ---
BATCH_ELAPSED=$(( SECONDS - BATCH_START ))
echo "=========================================================="
echo -e "${BLUE}批量执行完成!${NC}"
echo -e "成功: ${GREEN}${SUCCESS}${NC}, 失败: ${RED}${FAIL}${NC}, 跳过: ${YELLOW}${SKIP}${NC}, 总计: ${TOTAL}"
echo "总耗时: $(( BATCH_ELAPSED / 3600 ))时$(( (BATCH_ELAPSED % 3600) / 60 ))分$(( BATCH_ELAPSED % 60 ))秒"
echo "=========================================================="
