#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="/s1/SHARE/03_scHDAPA"
LOG_DIR="${PROJECT_ROOT}/scripts/logs/repair_three_gse_S98_20260621_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$LOG_DIR"
cd "$PROJECT_ROOT"

setsid bash -lc '
  cd /s1/SHARE/03_scHDAPA
  bash scripts/repair_GSE254315_gsm_go_S98_20260621.sh
' > "${LOG_DIR}/GSE254315_gsm_go.nohup.log" 2>&1 < /dev/null &
echo $! > "${LOG_DIR}/GSE254315_gsm_go.pid"

setsid bash -lc '
  cd /s1/SHARE/03_scHDAPA
  bash scripts/repair_GSE173950_s2_S98_20260621.sh
  bash scripts/repair_GSE253462_s2_s4_S98_20260621.sh
' > "${LOG_DIR}/GSE173950_then_GSE253462_s2_s4.nohup.log" 2>&1 < /dev/null &
echo $! > "${LOG_DIR}/GSE173950_then_GSE253462_s2_s4.pid"

cat > "${LOG_DIR}/README.txt" <<EOF
Submitted on: $(date '+%F %T')
Host target: S98

Jobs:
1) GSE254315 / GSM GO-KEGG aggregate repair
   log: ${LOG_DIR}/GSE254315_gsm_go.nohup.log
   pid: ${LOG_DIR}/GSE254315_gsm_go.pid

2) S2/S4 lane, sequential to reduce IO pressure
   first: GSE173950 S2 BigWig + summary sync
   then:  GSE253462 S2 BigWig + S4 mechanism + summary sync
   log: ${LOG_DIR}/GSE173950_then_GSE253462_s2_s4.nohup.log
   pid: ${LOG_DIR}/GSE173950_then_GSE253462_s2_s4.pid
EOF

echo "Submitted S98 repair jobs."
echo "LOG_DIR=${LOG_DIR}"
