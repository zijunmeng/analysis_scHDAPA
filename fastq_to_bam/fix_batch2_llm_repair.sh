#!/bin/bash
# 第二批: 利用新版 LLM 注释修复重跑
# - GSE181294
# - GSE212966
#
# 用法:
#   bash /s1/SHARE/03_scHDAPA/scripts/fix_batch2_llm_repair.sh

set -u

RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
PIPELINE="/s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh"
LOGDIR="/s1/SHARE/03_scHDAPA/scripts/logs"
STAMP=$(date +"%Y%m%d_%H%M%S")

mkdir -p "$LOGDIR"

echo "=== 第二批: 提交 GSE181294 / GSE212966 ==="
echo "日志目录: $LOGDIR"
echo "时间戳: $STAMP"
echo ""

nohup env RSCRIPT="$RSCRIPT" bash "$PIPELINE" \
    -g GSE181294 --skip-transfer \
    > "${LOGDIR}/${STAMP}_batch2_GSE181294.log" 2>&1 &
echo "GSE181294 PID: $! | ${LOGDIR}/${STAMP}_batch2_GSE181294.log"

nohup env RSCRIPT="$RSCRIPT" bash "$PIPELINE" \
    -g GSE212966 --skip-transfer \
    > "${LOGDIR}/${STAMP}_batch2_GSE212966.log" 2>&1 &
echo "GSE212966 PID: $! | ${LOGDIR}/${STAMP}_batch2_GSE212966.log"

echo ""
echo "=== 第二批已全部提交 ==="
