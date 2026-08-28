#!/bin/bash
#===============================================================================
# 04_run_full_pipeline.sh
# 功能: 全流程总调度脚本，依次执行:
#   Step 0: 初始化目录结构        (00_init_gse_directory.sh)
#   Step 1: H5/RDA 数据转移       (01_h5_transfer.sh)
#   Step 2: RNA 分析 Pipeline     (02_run_rna_pipeline.sh)
#   Step 3: APA 分析 Pipeline     (03_run_apa_pipeline.sh)
#
# 用法:
#   bash 04_run_full_pipeline.sh -g GSE106543
#   bash 04_run_full_pipeline.sh -g GSE106543 -f          # 强制全部重跑
#   bash 04_run_full_pipeline.sh -g GSE106543 --skip-rna  # 跳过 RNA
#   bash 04_run_full_pipeline.sh -g GSE106543 --skip-apa  # 跳过 APA
#   bash 04_run_full_pipeline.sh -l gse_list.txt          # 批量执行
#
# 数据源选项 (传给 01_h5_transfer.sh):
#   bash 04_run_full_pipeline.sh -g GSE106543 -s /nas23/lab/Mingki/apa_data_s2
#===============================================================================

SCRIPTS_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
DEFAULT_SRC_ROOT="/nas23/lab/Mingki/apa_data_s3"

RED='\033[0;31m'
GREEN='\033[0;32m'
BLUE='\033[0;34m'
YELLOW='\033[1;33m'
NC='\033[0m'

# ==============================================================================
# 1. 解析参数
# ==============================================================================
show_help() {
    echo "用法:"
    echo "  bash 04_run_full_pipeline.sh -g <GSE_ID>              # 单个数据集"
    echo "  bash 04_run_full_pipeline.sh -l <gse_list.txt>        # 批量执行"
    echo ""
    echo "选项:"
    echo "  -g, --gse <ID>       GSE 编号"
    echo "  -l, --list <file>    GSE 列表文件 (每行一个 GSE 编号)"
    echo "  -s, --source <dir>   H5/RDA 源根目录 (默认: $DEFAULT_SRC_ROOT)"
    echo "  -f, --force          强制全部重跑 (忽略已有输出)"
    echo "  --skip-transfer      跳过 Step 1 数据转移"
    echo "  --skip-rna           跳过 Step 2 RNA Pipeline"
    echo "  --skip-apa           跳过 Step 3 APA Pipeline"
    echo "  --skip-bindplots     APA Pipeline 跳过 bindplots (传给 03)"
    echo "  -h, --help           显示帮助"
    exit 0
}

DATASET_ID=""
GSE_LIST_FILE=""
SRC_ROOT="$DEFAULT_SRC_ROOT"
FORCE_RERUN=false
SKIP_TRANSFER=false
SKIP_RNA=false
SKIP_APA=false
SKIP_BINDPLOTS=false

while [[ $# -gt 0 ]]; do
    case $1 in
        -g|--gse)          DATASET_ID="$2"; shift 2 ;;
        -l|--list)         GSE_LIST_FILE="$2"; shift 2 ;;
        -s|--source)       SRC_ROOT="$2"; shift 2 ;;
        -f|--force)        FORCE_RERUN=true; shift ;;
        --skip-transfer)   SKIP_TRANSFER=true; shift ;;
        --skip-rna)        SKIP_RNA=true; shift ;;
        --skip-apa)        SKIP_APA=true; shift ;;
        --skip-bindplots)  SKIP_BINDPLOTS=true; shift ;;
        -h|--help)         show_help ;;
        *) echo -e "${RED}未知选项: $1${NC}"; exit 1 ;;
    esac
done

# ==============================================================================
# 2. 批量模式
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

    # 构建透传参数
    PASS_FLAGS=""
    [ "$FORCE_RERUN"    = true ] && PASS_FLAGS="$PASS_FLAGS -f"
    [ "$SKIP_TRANSFER"  = true ] && PASS_FLAGS="$PASS_FLAGS --skip-transfer"
    [ "$SKIP_RNA"       = true ] && PASS_FLAGS="$PASS_FLAGS --skip-rna"
    [ "$SKIP_APA"       = true ] && PASS_FLAGS="$PASS_FLAGS --skip-apa"
    [ "$SKIP_BINDPLOTS" = true ] && PASS_FLAGS="$PASS_FLAGS --skip-bindplots"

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
        bash "$SCRIPTS_DIR/04_run_full_pipeline.sh" -g "$GSE_ID" -s "$SRC_ROOT" $PASS_FLAGS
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

# ==============================================================================
# 3. 单数据集模式
# ==============================================================================
if [ -z "$DATASET_ID" ]; then
    echo -e "${RED}错误: 必须使用 -g 指定 GSE_ID 或 -l 指定列表文件${NC}"
    show_help
fi

FORCE_FLAG=""
[ "$FORCE_RERUN" = true ] && FORCE_FLAG="-f"

SKIP_BIND_FLAG=""
[ "$SKIP_BINDPLOTS" = true ] && SKIP_BIND_FLAG="--skip-bindplots"

PIPELINE_START=$SECONDS

echo "=========================================================="
echo -e "${BLUE}Full Pipeline: ${DATASET_ID}${NC}"
echo "Force Rerun: $([ "$FORCE_RERUN" = true ] && echo "YES" || echo "NO")"
echo "Steps: Init | $([ "$SKIP_TRANSFER" = true ] && echo -e "${YELLOW}Transfer(SKIP)${NC}" || echo "Transfer") | $([ "$SKIP_RNA" = true ] && echo -e "${YELLOW}RNA(SKIP)${NC}" || echo "RNA") | $([ "$SKIP_APA" = true ] && echo -e "${YELLOW}APA(SKIP)${NC}" || echo "APA")"
echo "=========================================================="

# --- Step 0: 初始化目录 ---
echo ""
echo -e "${BLUE}>>> Step 0: 初始化目录结构${NC}"
bash "$SCRIPTS_DIR/00_init_gse_directory.sh" -g "$DATASET_ID" $FORCE_FLAG
if [ $? -ne 0 ]; then
    echo -e "${RED}!!! Step 0 失败，终止。${NC}"
    exit 1
fi

# --- Step 1: 数据转移 ---
if [ "$SKIP_TRANSFER" = true ]; then
    echo ""
    echo -e "${YELLOW}>>> Step 1: 数据转移 [SKIP]${NC}"
else
    echo ""
    echo -e "${BLUE}>>> Step 1: H5/RDA 数据转移${NC}"
    bash "$SCRIPTS_DIR/01_h5_transfer.sh" -g "$DATASET_ID" -s "$SRC_ROOT"
    if [ $? -ne 0 ]; then
        echo -e "${RED}!!! Step 1 失败，终止。${NC}"
        exit 1
    fi
fi

# --- Step 2: RNA Pipeline ---
if [ "$SKIP_RNA" = true ]; then
    echo ""
    echo -e "${YELLOW}>>> Step 2: RNA Pipeline [SKIP]${NC}"
else
    echo ""
    echo -e "${BLUE}>>> Step 2: RNA Pipeline${NC}"
    bash "$SCRIPTS_DIR/02_run_rna_pipeline.sh" -g "$DATASET_ID" $FORCE_FLAG
    if [ $? -ne 0 ]; then
        echo -e "${RED}!!! Step 2 失败，终止。${NC}"
        exit 1
    fi
fi

# --- Step 3: APA Pipeline ---
if [ "$SKIP_APA" = true ]; then
    echo ""
    echo -e "${YELLOW}>>> Step 3: APA Pipeline [SKIP]${NC}"
else
    echo ""
    echo -e "${BLUE}>>> Step 3: APA Pipeline${NC}"
    bash "$SCRIPTS_DIR/03_run_apa_pipeline.sh" -g "$DATASET_ID" $FORCE_FLAG $SKIP_BIND_FLAG
    if [ $? -ne 0 ]; then
        echo -e "${RED}!!! Step 3 失败，终止。${NC}"
        exit 1
    fi
fi

# ==============================================================================
# 4. 完成
# ==============================================================================
PIPELINE_ELAPSED=$(( SECONDS - PIPELINE_START ))
echo ""
echo "=========================================================="
echo -e "${GREEN}Full Pipeline Completed: ${DATASET_ID}${NC}"
echo "总耗时: $(( PIPELINE_ELAPSED / 3600 ))时$(( (PIPELINE_ELAPSED % 3600) / 60 ))分$(( PIPELINE_ELAPSED % 60 ))秒"
echo "=========================================================="
