#!/bin/bash
#===============================================================================
# 通用 GSE 数据集目录初始化脚本
# 功能: 根据 GSE 编号，在 analysis/ 下创建标准目录层级结构
#
# 用法:
#   bash 01_init_gse_directory.sh -g GSE130157
#   bash 01_init_gse_directory.sh -g GSE130157 -f     # 强制重建（清空已有目录）
#   bash 01_init_gse_directory.sh -l gse_list.txt     # 从文件批量创建
#===============================================================================

# ==============================================================================
# 0. 固定配置
# ==============================================================================
DEFAULT_BASE="/s1/SHARE/03_scHDAPA/analysis"

RED='\033[0;31m'
GREEN='\033[0;32m'
BLUE='\033[0;34m'
NC='\033[0m'

# ==============================================================================
# 1. 解析命令行参数
# ==============================================================================
show_help() {
    echo "用法:"
    echo "  bash 01_init_gse_directory.sh -g <GSE_ID>              # 单个数据集"
    echo "  bash 01_init_gse_directory.sh -l <gse_list.txt>        # 从文件批量创建"
    echo ""
    echo "选项:"
    echo "  -g, --gse <ID>      GSE 编号"
    echo "  -l, --list <file>   GSE 列表文件 (每行一个 GSE 编号)"
    echo "  -b, --base <dir>    基础目录 (默认: $DEFAULT_BASE)"
    echo "  -f, --force         强制重建 (重新创建已存在的目录)"
    echo "  -h, --help          显示帮助"
    exit 0
}

GSE_ID=""
GSE_LIST_FILE=""
BASE_DIR="$DEFAULT_BASE"
FORCE_RERUN=false

while [[ $# -gt 0 ]]; do
    case $1 in
        -g|--gse)   GSE_ID="$2"; shift 2 ;;
        -l|--list)  GSE_LIST_FILE="$2"; shift 2 ;;
        -b|--base)  BASE_DIR="$2"; shift 2 ;;
        -f|--force) FORCE_RERUN=true; shift ;;
        -h|--help)  show_help ;;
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
    [ "$FORCE_RERUN" = true ] && FORCE_FLAG="-f"

    echo "=========================================================="
    echo -e "${BLUE}批量模式: 共 ${TOTAL} 个数据集${NC}"
    echo "列表文件: $GSE_LIST_FILE"
    echo "=========================================================="

    while IFS= read -r line; do
        [[ -z "$line" || ! "$line" =~ ^GSE ]] && continue
        gse=$(echo "$line" | tr -d '[:space:]')
        ((CURRENT++))

        echo ""
        echo "#################### [${CURRENT}/${TOTAL}] ${gse} ####################"

        GSE_START=$SECONDS
        bash "$SCRIPT_PATH" -g "$gse" -b "$BASE_DIR" $FORCE_FLAG
        if [ $? -eq 0 ]; then
            ((SUCCESS++))
        else
            ((FAIL++))
            echo -e "${RED}!!! ${gse} 失败，继续下一个...${NC}"
        fi
        GSE_ELAPSED=$(( SECONDS - GSE_START ))
        echo -e ">>> ${gse} 耗时: ${GSE_ELAPSED}秒"
    done < "$GSE_LIST_FILE"

    echo ""
    BATCH_ELAPSED=$(( SECONDS - BATCH_START ))
    echo "=========================================================="
    echo -e "${BLUE}批量初始化完成!${NC}"
    echo -e "成功: ${GREEN}${SUCCESS}${NC}, 失败: ${RED}${FAIL}${NC}, 总计: ${TOTAL}"
    echo "总耗时: $(( BATCH_ELAPSED / 3600 ))时$(( (BATCH_ELAPSED % 3600) / 60 ))分$(( BATCH_ELAPSED % 60 ))秒"
    echo "=========================================================="
    exit 0
fi

if [ -z "$GSE_ID" ]; then
    echo -e "${RED}错误: 必须使用 -g 指定 GSE_ID 或 -l 指定列表文件${NC}"
    show_help
fi

# ==============================================================================
# 2. 创建目录结构
# ==============================================================================
ROOT="${BASE_DIR}/${GSE_ID}"

echo -e "${BLUE}正在为 ${GSE_ID} 初始化目录结构...${NC}"
echo "根目录: $ROOT"
echo "----------------------------------------------------------"

# 与 GSE106543 保持一致的完整目录层级
DIRS=(
    "figures/apa"
    "figures/rna"
    "interim/apa"
    "interim/rna"
    "logs"
    "outputs/apa"
    "outputs/apa/coverage_bw/child"
    "outputs/apa/coverage_bw/parent"
    "outputs/database"
    "outputs/rna"
    "scripts/apa"
    "scripts/rna"
    "test/data"
    "test/figures/apa"
    "test/figures/rna"
    "test/outputs/apa"
    "test/outputs/rna"
    "test/scripts/apa"
    "test/scripts/rna"
)

created=0
skipped=0

for d in "${DIRS[@]}"; do
    target="${ROOT}/${d}"
    if [ -d "$target" ] && [ "$FORCE_RERUN" = false ]; then
        ((skipped++))
    else
        mkdir -p "$target"
        ((created++))
    fi
done

echo "----------------------------------------------------------"
if [ "$FORCE_RERUN" = true ]; then
    echo -e "${GREEN}完成! (强制模式)${NC} 创建/确认: ${created} 个目录"
else
    echo -e "${GREEN}完成!${NC} 新建: ${created}, 已存在跳过: ${skipped}"
fi
echo ""
echo "目录结构:"
find "$ROOT" -type d | sort | sed "s|${BASE_DIR}/||" | sed 's|[^/]*/|  |g'
