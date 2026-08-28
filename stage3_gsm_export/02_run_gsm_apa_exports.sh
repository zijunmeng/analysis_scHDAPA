#!/bin/bash
#===============================================================================
# GSM 级别完整导出 (Deep Research 页面所有图的数据)
#
# 用法:
#   bash 02_run_gsm_apa_exports.sh -g GSE130888
#   bash 02_run_gsm_apa_exports.sh -g GSE130888 --gsm GSM3755687  # 只处理一个 GSM
#   bash 02_run_gsm_apa_exports.sh -l gse_list.txt
#===============================================================================

set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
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

GSE_ID=""
GSE_LIST=""
GSM_ID=""
SKIP_RNA_DOTPLOT=false

while [[ $# -gt 0 ]]; do
    case $1 in
        -g|--gse) GSE_ID="$2"; shift 2 ;;
        -l|--list) GSE_LIST="$2"; shift 2 ;;
        --gsm) GSM_ID="$2"; shift 2 ;;
        --skip-rna-dotplot|--skip_rna_dotplot) SKIP_RNA_DOTPLOT=true; shift ;;
        -h|--help) echo "用法: bash $0 -g <GSE_ID> [--gsm <GSM_ID>] [--skip-rna-dotplot]"; exit 0 ;;
        *) echo "未知选项: $1"; exit 1 ;;
    esac
done

if [[ -n "$GSE_LIST" ]]; then
    ANALYSIS_DIR="/s1/SHARE/03_scHDAPA/analysis"
    
    # 先过滤出阶段一完成的数据集
    GSE_LIST_FILTERED="${GSE_LIST}.stage1_ok.tmp"
    > "$GSE_LIST_FILTERED"
    SKIPPED_COUNT=0
    
    while IFS= read -r line; do
        [[ -z "$line" || ! "$line" =~ ^GSE ]] && continue
        gse=$(echo "$line" | tr -d '[:space:]')
        APAINFO="${ANALYSIS_DIR}/${gse}/outputs/database/${gse}_APAinfo.csv"
        if [[ -f "$APAINFO" ]]; then
            echo "$gse" >> "$GSE_LIST_FILTERED"
        else
            echo "⚠️  跳过 $gse: 阶段一未完成"
            SKIPPED_COUNT=$((SKIPPED_COUNT + 1))
        fi
    done < "$GSE_LIST"
    
    TOTAL=$(grep -c '^GSE' "$GSE_LIST_FILTERED" || true)
    if [[ $TOTAL -eq 0 ]]; then
        echo "错误: 没有数据集完成阶段一，无法启动阶段三"
        rm -f "$GSE_LIST_FILTERED"
        exit 1
    fi
    
    echo ""
    echo "✅ 阶段一完成的数据集: ${TOTAL} 个"
    if [[ $SKIPPED_COUNT -gt 0 ]]; then
        echo "❌ 跳过的数据集: ${SKIPPED_COUNT} 个"
    fi
    echo ""
    
    CURRENT=0
    FAILED_COUNT=0
    while IFS= read -r line; do
        [[ -z "$line" || ! "$line" =~ ^GSE ]] && continue
        gse=$(echo "$line" | tr -d '[:space:]')
        CURRENT=$((CURRENT + 1))
        echo "#################### [${CURRENT}/${TOTAL}] ${gse} ####################"
        SKIP_FLAG=""
        $SKIP_RNA_DOTPLOT && SKIP_FLAG="--skip-rna-dotplot"
        if ! bash "$0" -g "$gse" $SKIP_FLAG; then
            echo "❌ 失败: ${gse}"
            FAILED_COUNT=$((FAILED_COUNT + 1))
        fi
    done < "$GSE_LIST_FILTERED"
    
    rm -f "$GSE_LIST_FILTERED"
    if [[ "$FAILED_COUNT" -gt 0 ]]; then
        echo "错误: ${FAILED_COUNT}/${TOTAL} 个 GSE 的 GSM export 失败"
        exit 1
    fi
    exit 0
fi

if [[ -z "$GSE_ID" ]]; then
    echo "错误: 必须指定 -g 或 -l"
    exit 1
fi

START_TIME=$(date '+%Y-%m-%d %H:%M:%S')
PIPELINE_START=$(date +%s)

echo "============================================================"
echo "GSM 级别完整导出: ${GSE_ID}"
echo "============================================================"
echo "开始时间: $START_TIME"
echo ""

GSM_ARG=""
[[ -n "$GSM_ID" ]] && GSM_ARG="--gsm $GSM_ID"
SKIP_DOTPLOT_ARG=""
$SKIP_RNA_DOTPLOT && SKIP_DOTPLOT_ARG="--skip_rna_dotplot"

$RSCRIPT "${SCRIPT_DIR}/gsm_full_export_worker.R" \
    --lib_path "$LIB_PATH" \
    --gse "$GSE_ID" \
    --workdir "${PROJECT_ROOT}/analysis" \
    $GSM_ARG \
    $SKIP_DOTPLOT_ARG
RSCRIPT_EXIT=$?
if [[ "$RSCRIPT_EXIT" -ne 0 ]]; then
    echo ""
    echo "ERROR: GSM export worker failed for ${GSE_ID}, exit=${RSCRIPT_EXIT}" >&2
    exit "$RSCRIPT_EXIT"
fi

PIPELINE_END=$(date +%s)
PIPELINE_ELAPSED=$((PIPELINE_END - PIPELINE_START))

echo ""
echo "============================================================"
echo "完成: ${GSE_ID}"
echo "============================================================"
echo "开始时间: $START_TIME"
echo "结束时间: $(date '+%Y-%m-%d %H:%M:%S')"
echo "运行时长: $((PIPELINE_ELAPSED/3600))h $((PIPELINE_ELAPSED%3600/60))m $((PIPELINE_ELAPSED%60))s"
