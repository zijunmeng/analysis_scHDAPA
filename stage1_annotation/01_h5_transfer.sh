#!/bin/bash
#===============================================================================
# 项目名称: scHDAPA 数据同步工具
# 功能: 将原始 .h5 和 .rda 文件从存储服务器同步到项目 raw_data 目录
#
# 路径逻辑：
# H5:  源 [SRC]/[GSE]/Final_res/[GSM]/[GSM]_filtered_feature_bc_matrix.h5
#      目标 [TGT]/[GSE]/[GSM]/[GSM]_filtered_feature_bc_matrix.h5
# RDA: 源 [SRC]/[GSE]/Final_res/[GSM]/APA.notails.onestep/scAPAtrapData.rda
#      目标 [TGT]/[GSE]/[GSM]/APA.notails.onestep/scAPAtrapData.rda
#
# 用法:
#   bash 01_h5_transfer.sh -g GSE106543                    # 同时转移 h5 + rda
#   bash 01_h5_transfer.sh -g GSE106543 --h5-only          # 只转移 h5
#   bash 01_h5_transfer.sh -g GSE106543 --rda-only         # 只转移 rda
#   bash 01_h5_transfer.sh -g GSE130157 -s /nas23/lab/Mingki/apa_data_s2
#===============================================================================

DEFAULT_SRC_ROOT="/nas23/lab/Mingki/apa_data_s3"
DEFAULT_TGT_ROOT="/s1/SHARE/03_scHDAPA/raw_data"
H5_SUFFIX="_filtered_feature_bc_matrix.h5"
RDA_SUBPATH="APA.notails.onestep/scAPAtrapData.rda"

RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

show_help() {
    echo "用法:"
    echo "  bash 01_h5_transfer.sh -g <GSE_ID>              # 单个数据集"
    echo "  bash 01_h5_transfer.sh -l <gse_list.txt>        # 从文件批量转移"
    echo ""
    echo "选项:"
    echo "  -g, --gse <ID>       GSE 编号"
    echo "  -l, --list <file>    GSE 列表文件 (每行一个 GSE 编号)"
    echo "  -s, --source <dir>   源根目录 (默认: $DEFAULT_SRC_ROOT)"
    echo "  -t, --target <dir>   目标根目录 (默认: $DEFAULT_TGT_ROOT)"
    echo "  -m, --move           使用移动(mv)代替复制(cp)"
    echo "  --h5-only            只转移 h5 文件"
    echo "  --rda-only           只转移 rda 文件"
    echo "  -h, --help           显示帮助"
    exit 0
}

GSE_ID=""
GSE_LIST_FILE=""
SRC_ROOT=$DEFAULT_SRC_ROOT
TGT_ROOT=$DEFAULT_TGT_ROOT
OP_CMD="cp"
DO_H5=true
DO_RDA=true

normalize_sample_id() {
    local src_id="$1"
    case "$src_id" in
        GSM*) printf '%s\n' "$src_id" ;;
        *) printf 'GSM_%s\n' "$src_id" ;;
    esac
}

resolve_h5_source() {
    local sample_path="$1"
    local src_id="$2"
    local tgt_id="$3"
    local candidate=""

    for candidate in \
        "${sample_path}/${src_id}${H5_SUFFIX}" \
        "${sample_path}/${tgt_id}${H5_SUFFIX}"; do
        if [ -f "$candidate" ]; then
            printf '%s\n' "$candidate"
            return 0
        fi
    done

    candidate=$(find "$sample_path" -maxdepth 1 -type f -name "*${H5_SUFFIX}" -print -quit 2>/dev/null)
    if [ -n "$candidate" ]; then
        printf '%s\n' "$candidate"
        return 0
    fi

    return 1
}

while [[ $# -gt 0 ]]; do
    case $1 in
        -g|--gse) GSE_ID="$2"; shift 2 ;;
        -l|--list) GSE_LIST_FILE="$2"; shift 2 ;;
        -s|--source) SRC_ROOT="$2"; shift 2 ;;
        -t|--target) TGT_ROOT="$2"; shift 2 ;;
        -m|--move) OP_CMD="mv"; shift ;;
        --h5-only) DO_H5=true; DO_RDA=false; shift ;;
        --rda-only) DO_H5=false; DO_RDA=true; shift ;;
        -h|--help) show_help ;;
        *) echo "未知选项: $1"; exit 1 ;;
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
    SCRIPT_PATH="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"

    # 构建透传参数
    EXTRA_ARGS="-s $SRC_ROOT -t $TGT_ROOT"
    [ "$OP_CMD" = "mv" ] && EXTRA_ARGS="$EXTRA_ARGS -m"
    ! $DO_H5 && EXTRA_ARGS="$EXTRA_ARGS --rda-only"
    ! $DO_RDA && EXTRA_ARGS="$EXTRA_ARGS --h5-only"

    echo -e "${BLUE}批量模式: 共 ${TOTAL} 个数据集${NC}"
    CURRENT=0
    SUCCESS=0
    FAIL=0
    BATCH_START=$SECONDS

    while IFS= read -r line; do
        [[ -z "$line" || ! "$line" =~ ^GSE ]] && continue
        gse=$(echo "$line" | tr -d '[:space:]')
        ((CURRENT++))
        echo ""
        echo "#################### [${CURRENT}/${TOTAL}] ${gse} ####################"
        GSE_START=$SECONDS
        bash "$SCRIPT_PATH" -g "$gse" $EXTRA_ARGS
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
    echo -e "${BLUE}批量转移完成!${NC}"
    echo -e "成功: ${GREEN}${SUCCESS}${NC}, 失败: ${RED}${FAIL}${NC}, 总计: ${TOTAL}"
    echo "总耗时: $(( BATCH_ELAPSED / 3600 ))时$(( (BATCH_ELAPSED % 3600) / 60 ))分$(( BATCH_ELAPSED % 60 ))秒"
    echo "=========================================================="
    exit 0
fi

if [ -z "$GSE_ID" ]; then
    echo -e "${RED}错误: 必须使用 -g 指定 GSE_ID 或 -l 指定列表文件${NC}"
    show_help
fi

REAL_SRC_DIR="${SRC_ROOT}/${GSE_ID}/Final_res"
REAL_TGT_DIR="${TGT_ROOT}/${GSE_ID}"

if [ ! -d "$REAL_SRC_DIR" ]; then
    echo -e "${RED}错误: 源目录不存在: $REAL_SRC_DIR${NC}"
    exit 1
fi

MODE=""
$DO_H5 && MODE="${MODE}H5 "
$DO_RDA && MODE="${MODE}RDA "

echo -e "${BLUE}开始同步数据: ${GSE_ID} [${MODE}]${NC}"
echo "源目录: $REAL_SRC_DIR"
echo "目标目录: $REAL_TGT_DIR"
echo "------------------------------------------------"

h5_success=0; h5_fail=0
rda_success=0; rda_fail=0

for sample_path in "${REAL_SRC_DIR}"/*; do
    [ -d "$sample_path" ] || continue
    SRC_SAMPLE_ID=$(basename "$sample_path")
    GSM_ID=$(normalize_sample_id "$SRC_SAMPLE_ID")

    if [ "$SRC_SAMPLE_ID" != "$GSM_ID" ]; then
        echo -e "${BLUE}[样本映射]${NC} ${SRC_SAMPLE_ID} -> ${GSM_ID}"
    fi

    # --- H5 ---
    if $DO_H5; then
        H5_FILENAME="${GSM_ID}${H5_SUFFIX}"
        src_h5=$(resolve_h5_source "$sample_path" "$SRC_SAMPLE_ID" "$GSM_ID" || true)
        tgt_h5_dir="${REAL_TGT_DIR}/${GSM_ID}"
        tgt_h5="${tgt_h5_dir}/${H5_FILENAME}"

        if [ -n "$src_h5" ] && [ -f "$src_h5" ]; then
            mkdir -p "$tgt_h5_dir"
            if $OP_CMD "$src_h5" "$tgt_h5"; then
                echo -e "${GREEN}[H5  成功]${NC} $GSM_ID"
                ((h5_success++))
            else
                echo -e "${RED}[H5  失败]${NC} $GSM_ID"
                ((h5_fail++))
            fi
        else
            echo -e "${YELLOW}[H5  跳过]${NC} $GSM_ID 找不到 *${H5_SUFFIX}"
            ((h5_fail++))
        fi
    fi

    # --- RDA ---
    if $DO_RDA; then
        src_rda="${sample_path}/${RDA_SUBPATH}"
        tgt_rda_dir="${REAL_TGT_DIR}/${GSM_ID}/APA.notails.onestep"
        tgt_rda="${tgt_rda_dir}/scAPAtrapData.rda"

        if [ -f "$src_rda" ]; then
            mkdir -p "$tgt_rda_dir"
            if $OP_CMD "$src_rda" "$tgt_rda"; then
                echo -e "${GREEN}[RDA 成功]${NC} $GSM_ID"
                ((rda_success++))
            else
                echo -e "${RED}[RDA 失败]${NC} $GSM_ID"
                ((rda_fail++))
            fi
        else
            echo -e "${YELLOW}[RDA 跳过]${NC} $GSM_ID 找不到 $RDA_SUBPATH"
            ((rda_fail++))
        fi
    fi
done

echo "------------------------------------------------"
echo -e "${BLUE}同步结束!${NC}"
$DO_H5 && echo -e "H5:  成功 ${GREEN}${h5_success}${NC}, 失败/跳过 ${RED}${h5_fail}${NC}"
$DO_RDA && echo -e "RDA: 成功 ${GREEN}${rda_success}${NC}, 失败/跳过 ${RED}${rda_fail}${NC}"
