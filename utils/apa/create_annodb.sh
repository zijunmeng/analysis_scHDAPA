#!/bin/bash

# =============================================================================
# 从 scAPAtrap Atlas 创建 annodb.bed 文件
# =============================================================================

RSCRIPT="/opt/R/4.3.3/bin/Rscript"
SCRIPT_DIR="/s1/SHARE/03_scHDAPA/utils/apa"

# 使用 tidyr 版本（更快）
SCRIPT_PATH="${SCRIPT_DIR}/create_annodb_from_atlas_tidyr.R"

# 如果没有 tidyr，使用基础 R 版本
# SCRIPT_PATH="${SCRIPT_DIR}/create_annodb_from_atlas.R"

echo "=============================================================================="
echo "从 scAPAtrap Atlas 创建 annodb.bed"
echo "=============================================================================="
echo ""

# 检查 Atlas 文件是否存在
ATLAS_FILE="/s1/SHARE/03_scHDAPA/refs/apa/atlas.clusters.3.0.GRCh38.GENCODE_42.bed"

if [ ! -f "${ATLAS_FILE}" ]; then
    echo "错误：Atlas 文件不存在: ${ATLAS_FILE}"
    echo ""
    echo "请确保文件存在于正确的位置。"
    exit 1
fi

echo "Atlas 文件: ${ATLAS_FILE}"
echo "文件大小: $(du -h ${ATLAS_FILE} | cut -f1)"
echo ""
echo "注意：文件较大，处理可能需要几分钟..."
echo ""

# 运行 R 脚本
${RSCRIPT} ${SCRIPT_PATH}

# 检查是否成功
if [ $? -eq 0 ]; then
    echo ""
    echo "=============================================================================="
    echo "✓ 成功创建 annodb.bed"
    echo "=============================================================================="
    echo ""
    echo "输出文件: /s1/SHARE/03_scHDAPA/refs/apa/annodb.bed"
    echo ""
    echo "现在可以在 movAPA 分析中使用此文件："
    echo "  修改 run_movAPA2.sh 中的 ANNODB 变量："
    echo "  ANNODB=\"/s1/SHARE/03_scHDAPA/refs/apa/annodb.bed\""
    echo ""
    echo "或使用专门的脚本："
    echo "  bash run_movAPA2_with_polyaDB.sh"
    echo ""
else
    echo ""
    echo "=============================================================================="
    echo "✗ 创建失败"
    echo "=============================================================================="
    exit 1
fi
