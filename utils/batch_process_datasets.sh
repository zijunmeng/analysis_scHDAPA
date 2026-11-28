#!/bin/bash

# ==============================================================================
# 批量处理多个数据集
# 用于构建单细胞 APA 数据库
# ==============================================================================

# 配置
WORKDIR="/s1/SHARE/03_scHDAPA/analysis"
RENV="/s2/public/mengzijun/envs/R433"
RSCRIPT="/opt/R/4.3.3/bin/Rscript"

# 数据集列表文件
DATASET_LIST="${1:-datasets.txt}"

# 检查数据集列表文件
if [ ! -f "${DATASET_LIST}" ]; then
    echo "错误：数据集列表文件不存在: ${DATASET_LIST}"
    echo ""
    echo "用法: bash batch_process_datasets.sh [datasets.txt]"
    echo ""
    echo "datasets.txt 格式（每行一个数据集ID）:"
    echo "GSE106543"
    echo "GSE111014"
    echo "GSE111896"
    echo "..."
    exit 1
fi

# 读取数据集列表
mapfile -t DATASETS < "${DATASET_LIST}"
TOTAL=${#DATASETS[@]}

echo "=============================================================================="
echo "批量处理数据集"
echo "=============================================================================="
echo "数据集数量: ${TOTAL}"
echo "工作目录: ${WORKDIR}"
echo ""

# 创建日志目录
BATCH_LOG_DIR="${WORKDIR}/batch_logs"
mkdir -p ${BATCH_LOG_DIR}

TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
BATCH_LOG="${BATCH_LOG_DIR}/batch_${TIMESTAMP}.log"
SUMMARY_FILE="${BATCH_LOG_DIR}/summary_${TIMESTAMP}.txt"

echo "批量日志: ${BATCH_LOG}"
echo "汇总文件: ${SUMMARY_FILE}"
echo ""

# 初始化汇总文件
echo "数据集处理汇总 - ${TIMESTAMP}" > ${SUMMARY_FILE}
echo "======================================" >> ${SUMMARY_FILE}
echo "" >> ${SUMMARY_FILE}

# 统计变量
SUCCESS_COUNT=0
FAIL_COUNT=0
SKIP_COUNT=0

# 处理每个数据集
for i in "${!DATASETS[@]}"; do
    DATASET="${DATASETS[$i]}"
    INDEX=$((i + 1))
    
    echo "=============================================================================="
    echo "[${INDEX}/${TOTAL}] 处理数据集: ${DATASET}"
    echo "=============================================================================="
    
    DATASET_DIR="${WORKDIR}/${DATASET}"
    
    # 检查数据集目录是否存在
    if [ ! -d "${DATASET_DIR}" ]; then
        echo "⊘ 跳过: 数据集目录不存在"
        echo "[${INDEX}/${TOTAL}] ${DATASET} - SKIP (目录不存在)" >> ${SUMMARY_FILE}
        SKIP_COUNT=$((SKIP_COUNT + 1))
        continue
    fi
    
    # 检查必需的输入文件
    REQUIRED_FILES=(
        "${DATASET_DIR}/outputs/apa/merged_PACds_${DATASET}_*.qs"
        "${DATASET_DIR}/outputs/rna/seu_annotated_AI_${DATASET}.qs"
    )
    
    MISSING=0
    for pattern in "${REQUIRED_FILES[@]}"; do
        if ! ls ${pattern} 1> /dev/null 2>&1; then
            echo "⊘ 缺少文件: ${pattern}"
            MISSING=1
        fi
    done
    
    if [ ${MISSING} -eq 1 ]; then
        echo "⊘ 跳过: 缺少必需文件"
        echo "[${INDEX}/${TOTAL}] ${DATASET} - SKIP (缺少文件)" >> ${SUMMARY_FILE}
        SKIP_COUNT=$((SKIP_COUNT + 1))
        continue
    fi
    
    # 运行完整流程
    echo ""
    echo "步骤 1/2: 运行 movAPA 分析..."
    
    ${RSCRIPT} ${DATASET_DIR}/scripts/apa/03_movAPA2.R \
        --lib_path ${RENV} \
        --dataset ${DATASET} \
        --workdir ${WORKDIR} \
        >> ${BATCH_LOG} 2>&1
    
    if [ $? -ne 0 ]; then
        echo "✗ movAPA 分析失败"
        echo "[${INDEX}/${TOTAL}] ${DATASET} - FAIL (movAPA)" >> ${SUMMARY_FILE}
        FAIL_COUNT=$((FAIL_COUNT + 1))
        continue
    fi
    
    echo "✓ movAPA 分析完成"
    echo ""
    echo "步骤 2/2: 导出数据库指标..."
    
    ${RSCRIPT} ${DATASET_DIR}/scripts/apa/07_export_database_metrics.R \
        --lib_path ${RENV} \
        --dataset ${DATASET} \
        --workdir ${WORKDIR} \
        >> ${BATCH_LOG} 2>&1
    
    if [ $? -ne 0 ]; then
        echo "✗ 数据库导出失败"
        echo "[${INDEX}/${TOTAL}] ${DATASET} - FAIL (导出)" >> ${SUMMARY_FILE}
        FAIL_COUNT=$((FAIL_COUNT + 1))
        continue
    fi
    
    echo "✓ 数据库导出完成"
    echo "[${INDEX}/${TOTAL}] ${DATASET} - SUCCESS" >> ${SUMMARY_FILE}
    SUCCESS_COUNT=$((SUCCESS_COUNT + 1))
    
    echo ""
done

# 输出汇总
echo "" >> ${SUMMARY_FILE}
echo "======================================" >> ${SUMMARY_FILE}
echo "处理汇总:" >> ${SUMMARY_FILE}
echo "  总数: ${TOTAL}" >> ${SUMMARY_FILE}
echo "  成功: ${SUCCESS_COUNT}" >> ${SUMMARY_FILE}
echo "  失败: ${FAIL_COUNT}" >> ${SUMMARY_FILE}
echo "  跳过: ${SKIP_COUNT}" >> ${SUMMARY_FILE}
echo "======================================" >> ${SUMMARY_FILE}

echo ""
echo "=============================================================================="
echo "批量处理完成！"
echo "=============================================================================="
echo "总数: ${TOTAL}"
echo "成功: ${SUCCESS_COUNT}"
echo "失败: ${FAIL_COUNT}"
echo "跳过: ${SKIP_COUNT}"
echo ""
echo "详细日志: ${BATCH_LOG}"
echo "汇总文件: ${SUMMARY_FILE}"
echo "=============================================================================="
