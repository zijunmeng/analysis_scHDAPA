#!/usr/bin/env bash
# Submit nas32 new_bam repair on S97.

set -euo pipefail

PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
RUN_SCRIPT="${PROJECT_ROOT}/scripts/run_nas32_new_bam_repair_s1_s4_20260618.sh"
GSE_LIST="${PROJECT_ROOT}/scripts/gse_id_dir/gse_list_nas32_new_bam_repair_20260618.txt"
LOG_DIR="${PROJECT_ROOT}/scripts/logs"
PID_FILE="${LOG_DIR}/nas32_new_bam_repair_S97_20260618.pid"
RUN_INFO="${LOG_DIR}/nas32_new_bam_repair_S97_20260618.runinfo"

RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
SAMTOOLS_ENV_BIN="/s1/mengzijun/anaconda3/envs/samtools/bin"
MATRIX_SRC_ROOT="/nas32/lab/Mingki/apadata/new"
BAM_SRC_ROOT="/nas32/lab/Mingki/apadata/new_bam"
CACHE_DIR="/s972/mengzijun/tmp/nas32_new_bam_repair_20260618_cache"
LLM_CONFIG_FILE="${PROJECT_ROOT}/refs/api_keys/glm5_api.txt"

mkdir -p "$LOG_DIR" "$CACHE_DIR"

if [[ -s "$PID_FILE" ]]; then
  old_pid="$(cat "$PID_FILE" 2>/dev/null || true)"
  if [[ -n "$old_pid" ]] && kill -0 "$old_pid" 2>/dev/null; then
    echo "ERROR: existing nas32 new_bam repair appears to be running: PID=$old_pid" >&2
    echo "Check: $RUN_INFO" >&2
    exit 1
  fi
fi

timestamp="$(date +%Y%m%d_%H%M%S)"
LOG_ROOT="${LOG_DIR}/nas32_new_bam_repair_S97_20260618_${timestamp}"
NOHUP_LOG="${LOG_ROOT}.nohup.log"

setsid env \
  PATH="${SAMTOOLS_ENV_BIN}:${PATH}" \
  PROJECT_ROOT="$PROJECT_ROOT" \
  RSCRIPT="$RSCRIPT" \
  SAMTOOLS_ENV_BIN="$SAMTOOLS_ENV_BIN" \
  GSE_LIST="$GSE_LIST" \
  MATRIX_SRC_ROOT="$MATRIX_SRC_ROOT" \
  BAM_SRC_ROOT="$BAM_SRC_ROOT" \
  CACHE_DIR="$CACHE_DIR" \
  LOG_ROOT="$LOG_ROOT" \
  LLM_CONFIG_FILE="$LLM_CONFIG_FILE" \
  MATRIX_SUBDIR="Gene/filtered" \
  RUN_STAGE1=1 \
  RUN_STAGE234=1 \
  FORCE_STAGE1=0 \
  SKIP_BINDPLOTS=0 \
  S2_CONCURRENT=2 \
  S2_PARALLEL=24 \
  S2_PARALLEL_BW=8 \
  S2_THREADS=6 \
  S4_CONCURRENT=2 \
  S4_JOBS=16 \
  bash "$RUN_SCRIPT" \
  > "$NOHUP_LOG" 2>&1 < /dev/null &

pid=$!
echo "$pid" > "$PID_FILE"
cat > "$RUN_INFO" <<EOF
submitted_at=$(date '+%F %T')
pid=$pid
project_root=$PROJECT_ROOT
run_script=$RUN_SCRIPT
gse_list=$GSE_LIST
matrix_src_root=$MATRIX_SRC_ROOT
bam_src_root=$BAM_SRC_ROOT
cache_dir=$CACHE_DIR
log_root=$LOG_ROOT
nohup_log=$NOHUP_LOG
rscript=$RSCRIPT
samtools_env_bin=$SAMTOOLS_ENV_BIN
llm_config_file=$LLM_CONFIG_FILE
stage1=RUN_STAGE1=1 FORCE_STAGE1=0
stage234=RUN_STAGE234=1
s2=S2_CONCURRENT=2 S2_PARALLEL=24 S2_PARALLEL_BW=8 S2_THREADS=6
s4=S4_CONCURRENT=2 S4_JOBS=16
EOF

echo "Submitted nas32 new_bam repair on S97."
echo "PID: $pid"
echo "Run info: $RUN_INFO"
echo "Nohup log: $NOHUP_LOG"
echo "Master log: $LOG_ROOT/master.log"
