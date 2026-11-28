#!/usr/bin/env bash
set -euo pipefail

cd /s1/SHARE/03_scHDAPA
mkdir -p scripts/logs /s972/mengzijun/tmp/nas23_remaining_0618_repair

STAMP="nas23_remaining_0618_repair_S97_$(date +%Y%m%d_%H%M%S)"
LOG_ROOT="/s1/SHARE/03_scHDAPA/scripts/logs/${STAMP}"
NOHUP_LOG="/s1/SHARE/03_scHDAPA/scripts/logs/${STAMP}.nohup.log"
PID_FILE="/s1/SHARE/03_scHDAPA/scripts/logs/${STAMP}.pid"
RUNINFO_FILE="/s1/SHARE/03_scHDAPA/scripts/logs/${STAMP}.runinfo"

setsid env \
  RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript" \
  SAMTOOLS_ENV_BIN="/s1/mengzijun/anaconda3/envs/samtools/bin" \
  SRC_ROOT="/nas23/lab/Mingki/new_1" \
  CACHE_DIR="/s972/mengzijun/tmp/nas23_remaining_0618_repair" \
  LOG_ROOT="${LOG_ROOT}" \
  LLM_CONFIG_FILE="/s1/SHARE/03_scHDAPA/refs/api_keys/glm5_api.txt" \
  LLM_FALLBACK_MODE="heuristic" \
  S2_CONCURRENT=1 \
  S2_PARALLEL=12 \
  S2_PARALLEL_BW=6 \
  S2_THREADS=4 \
  S4_CONCURRENT=1 \
  S4_JOBS=16 \
  bash scripts/run_nas23_remaining_0618_repair.sh \
  > "${NOHUP_LOG}" 2>&1 < /dev/null &

pid=$!
echo "$pid" > "${PID_FILE}"
cat > "${RUNINFO_FILE}" <<EOF
submitted_at=$(date '+%F %T')
pid=${pid}
server=S97
project_root=/s1/SHARE/03_scHDAPA
run_script=/s1/SHARE/03_scHDAPA/scripts/run_nas23_remaining_0618_repair.sh
src_root=/nas23/lab/Mingki/new_1
cache_dir=/s972/mengzijun/tmp/nas23_remaining_0618_repair
log_root=${LOG_ROOT}
nohup_log=${NOHUP_LOG}
pid_file=${PID_FILE}
rscript=/s1/mengzijun/anaconda3/envs/r442/bin/Rscript
samtools=/s1/mengzijun/anaconda3/envs/samtools/bin/samtools
samtools_env_bin=/s1/mengzijun/anaconda3/envs/samtools/bin
llm_config_file=/s1/SHARE/03_scHDAPA/refs/api_keys/glm5_api.txt
s2=S2_CONCURRENT=1 S2_PARALLEL=12 S2_PARALLEL_BW=6 S2_THREADS=4
s4=S4_CONCURRENT=1 S4_JOBS=16
EOF

echo "PID=${pid}"
echo "LOG_ROOT=${LOG_ROOT}"
echo "NOHUP_LOG=${NOHUP_LOG}"
echo "PID_FILE=${PID_FILE}"
echo "RUNINFO_FILE=${RUNINFO_FILE}"
