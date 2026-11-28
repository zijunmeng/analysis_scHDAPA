#!/usr/bin/env bash
set -euo pipefail

HOSTNAME_SHORT=$(hostname -s)
case "$HOSTNAME_SHORT" in
    90|S90|s90)
        export R_LIBS="/s1/SHARE/01_software/R_442_SeuratV5/library"
        export RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
        export SAMTOOLS="/s1/mengzijun/anaconda3/envs/samtools/bin/samtools"
        export TMPDIR="/s2/mengzijun/tmp"
        CONDA_SH="/s1/mengzijun/anaconda3/etc/profile.d/conda.sh"
        ;;
    91|S91|s91)
        export R_LIBS="/s1/SHARE/01_software/R_442_SeuratV5/library"
        export RSCRIPT="$HOME/anaconda3/envs/r442/bin/Rscript"
        export SAMTOOLS="$HOME/anaconda3/envs/samtools/bin/samtools"
        export TMPDIR="/s3/mengzijun/tmp"
        export SCANPY="$HOME/anaconda3/envs/samtools/bin/scanpy"
        CONDA_SH="$HOME/anaconda3/etc/profile.d/conda.sh"
        ;;
    97|S97|s97)
        export R_LIBS="/s1/SHARE/01_software/R_442_SeuratV5/library"
        export RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
        export SAMTOOLS="/s1/mengzijun/anaconda3/envs/samtools/bin/samtools"
        export TMPDIR="/s972/mengzijun/tmp"
        CONDA_SH="/s1/mengzijun/anaconda3/etc/profile.d/conda.sh"
        ;;
    98|S98|s98)
        export R_LIBS="/s1/SHARE/01_software/R_442_SeuratV5/library"
        export RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
        export SAMTOOLS="/s1/mengzijun/anaconda3/envs/samtools/bin/samtools"
        export TMPDIR="/s982/mengzijun/tmp"
        CONDA_SH="/s1/mengzijun/anaconda3/etc/profile.d/conda.sh"
        ;;
    *)
        echo "错误：未知服务器 $HOSTNAME_SHORT，请检查环境配置。" >&2
        exit 1
        ;;
esac

ROOT="/s1/SHARE/03_scHDAPA"
GSE_LIST="${1:?Usage: bash scripts/download_apa_benchmark_sra_fastq_20260718.sh <gse_list.txt> [out_root]}"
OUT_ROOT="${2:-${TMPDIR}/scHDAPA_apa_benchmark_gse12_sra_fastq_20260718/${HOSTNAME_SHORT}}"

ARIA2_JOBS="${ARIA2_JOBS:-8}"
ARIA2_CONN_PER_SERVER="${ARIA2_CONN_PER_SERVER:-8}"
ARIA2_SPLIT="${ARIA2_SPLIT:-8}"
CONVERT_FASTQ="${CONVERT_FASTQ:-1}"
CONVERT_PARALLEL="${CONVERT_PARALLEL:-2}"
FASTERQ_THREADS="${FASTERQ_THREADS:-8}"
PIGZ_THREADS="${PIGZ_THREADS:-8}"

mkdir -p "$OUT_ROOT" "$TMPDIR"

if [ -f "$CONDA_SH" ]; then
  # shellcheck disable=SC1090
  set +u
  source "$CONDA_SH"
  conda activate samtools || true
  set -u
fi

need_tool() {
  if ! command -v "$1" >/dev/null 2>&1; then
    echo "ERROR: required tool not found in PATH: $1" >&2
    exit 1
  fi
}

need_tool python3
need_tool curl
need_tool aria2c
if [ "$CONVERT_FASTQ" = "1" ]; then
  need_tool fasterq-dump
  need_tool pigz
fi

valid_runinfo_file() {
  local f="$1"
  [ -s "$f" ] || return 1
  grep -q '^Run,' "$f" || return 1
  awk -F, 'NR > 1 && $1 ~ /^[SED]RR[0-9]+$/ {found=1} END {exit found ? 0 : 1}' "$f"
}

fetch_runinfo_url() {
  local label="$1"
  local url="$2"
  local out="$3"
  echo "[$label] Fetch RunInfo: $url"
  if ! curl -L --fail --retry 8 --retry-delay 10 --connect-timeout 30 "$url" -o "${out}.tmp"; then
    rm -f "${out}.tmp"
    return 1
  fi
  if valid_runinfo_file "${out}.tmp"; then
    mv "${out}.tmp" "$out"
    return 0
  fi
  rm -f "${out}.tmp"
  return 1
}

geo_series_prefix() {
  local gse="$1"
  local n="${gse#GSE}"
  printf 'GSE%dnnn' "$((n / 1000))"
}

extract_sra_accessions_from_geo_soft() {
  local gse="$1"
  local out="$2"
  local prefix
  prefix=$(geo_series_prefix "$gse")
  local soft_gz="${out}.soft.gz"
  local soft_url="https://ftp.ncbi.nlm.nih.gov/geo/series/${prefix}/${gse}/soft/${gse}_family.soft.gz"
  echo "[$gse] Fetch GEO SOFT for SRA accession mapping: $soft_url"
  curl -L --fail --retry 8 --retry-delay 10 --connect-timeout 30 "$soft_url" -o "${soft_gz}.tmp"
  mv "${soft_gz}.tmp" "$soft_gz"
  python3 - "$soft_gz" "$out" <<'PY'
import gzip
import re
import sys

soft_gz, out = sys.argv[1], sys.argv[2]
patterns = [
    r"PRJNA\d+", r"PRJEB\d+", r"PRJDB\d+",
    r"SRP\d+", r"ERP\d+", r"DRP\d+",
    r"SRX\d+", r"ERX\d+", r"DRX\d+",
    r"SRR\d+", r"ERR\d+", r"DRR\d+",
]
rx = re.compile("|".join(f"(?:{p})" for p in patterns))
seen = set()
vals = []
with gzip.open(soft_gz, "rt", encoding="utf-8", errors="replace") as handle:
    for line in handle:
        for m in rx.findall(line):
            if m not in seen:
                seen.add(m)
                vals.append(m)

def rank(acc):
    if acc.startswith(("PRJNA", "PRJEB", "PRJDB")):
        return 0
    if acc.startswith(("SRP", "ERP", "DRP")):
        return 1
    if acc.startswith(("SRX", "ERX", "DRX")):
        return 2
    return 3

vals.sort(key=lambda x: (rank(x), x))
with open(out, "w", encoding="utf-8") as handle:
    for v in vals:
        handle.write(v + "\n")
print(f"accessions={len(vals)}")
PY
}

fetch_runinfo_for_accessions() {
  local gse="$1"
  local acc_file="$2"
  local runinfo="$3"
  local combined="${runinfo}.combined.tmp"
  local one="${runinfo}.one.tmp"
  rm -f "$combined" "$one"
  local wrote_header=0
  local n_ok=0
  while IFS= read -r acc; do
    [ -z "$acc" ] && continue
    local url="https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=${acc}"
    echo "[$gse] Fetch RunInfo by accession: $acc"
    if curl -L --fail --retry 4 --retry-delay 5 --connect-timeout 30 "$url" -o "$one" && valid_runinfo_file "$one"; then
      if [ "$wrote_header" -eq 0 ]; then
        cat "$one" > "$combined"
        wrote_header=1
      else
        awk 'NR > 1' "$one" >> "$combined"
      fi
      n_ok=$((n_ok + 1))
      case "$acc" in
        PRJNA*|PRJEB*|PRJDB*|SRP*|ERP*|DRP*)
          break
          ;;
      esac
    fi
  done < "$acc_file"
  rm -f "$one"
  if [ "$n_ok" -gt 0 ] && valid_runinfo_file "$combined"; then
    python3 - "$combined" "$runinfo" <<'PY'
import csv
import sys

src, dst = sys.argv[1], sys.argv[2]
with open(src, newline="", encoding="utf-8", errors="replace") as handle:
    reader = csv.DictReader(handle)
    rows = list(reader)
    fieldnames = reader.fieldnames or []
seen = set()
uniq = []
for row in rows:
    run = row.get("Run", "")
    if run and run not in seen:
        seen.add(run)
        uniq.append(row)
with open(dst, "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(uniq)
print(f"runs={len(uniq)}")
PY
    rm -f "$combined"
    return 0
  fi
  rm -f "$combined"
  return 1
}

download_runinfo() {
  local gse="$1"
  local runinfo="$2"
  if valid_runinfo_file "$runinfo"; then
    echo "[$gse] RunInfo exists: $runinfo"
    return 0
  fi

  local direct_url="https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=${gse}"
  if fetch_runinfo_url "$gse" "$direct_url" "$runinfo"; then
    return 0
  fi

  local esearch_json="${runinfo}.esearch.json"
  local esearch_url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=${gse}&retmode=json&retmax=100000"
  echo "[$gse] Fetch SRA uid list: $esearch_url"
  if curl -L --fail --retry 8 --retry-delay 10 --connect-timeout 30 "$esearch_url" -o "${esearch_json}.tmp"; then
    mv "${esearch_json}.tmp" "$esearch_json"
  else
    rm -f "${esearch_json}.tmp"
    : > "$esearch_json"
  fi

  local ids
  ids=$(python3 - "$esearch_json" <<'PY'
import json
import sys

try:
    with open(sys.argv[1], "r", encoding="utf-8") as handle:
        data = json.load(handle)
    ids = data.get("esearchresult", {}).get("idlist", [])
except Exception:
    ids = []
print(",".join(ids))
PY
)
  if [ -n "$ids" ]; then
    local url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=${ids}&rettype=runinfo&retmode=text"
    echo "[$gse] Fetch RunInfo by SRA uid count=$(printf '%s' "$ids" | awk -F, '{print NF}')"
    if fetch_runinfo_url "$gse" "$url" "$runinfo"; then
      return 0
    fi
  fi

  local acc_file="${runinfo}.geo_sra_accessions.txt"
  if extract_sra_accessions_from_geo_soft "$gse" "$acc_file" && [ -s "$acc_file" ]; then
    echo "[$gse] GEO-derived SRA accession count: $(wc -l < "$acc_file" | tr -d ' ')"
    if fetch_runinfo_for_accessions "$gse" "$acc_file" "$runinfo"; then
      return 0
    fi
  fi

  echo "ERROR: failed to resolve SRA RunInfo for $gse from GSE direct, eutils, and GEO SOFT mapping" >&2
  exit 1
}

normalize_sra_names() {
  local sra_dir="$1"
  find "$sra_dir" -maxdepth 1 -type f -name 'SRR*' ! -name '*.sra' -print0 |
    while IFS= read -r -d '' f; do
      if [ ! -e "${f}.sra" ]; then
        mv "$f" "${f}.sra"
      fi
    done
}

convert_one_sra() {
  local sra_file="$1"
  local fastq_dir="$2"
  local gse="$3"
  local run
  run=$(basename "$sra_file")
  run="${run%.sra}"
  if ls "${fastq_dir}/${run}_"*.fastq.gz >/dev/null 2>&1; then
    echo "[$gse][$run] FASTQ exists, skip"
    return 0
  fi
  local tmp="${TMPDIR}/fasterq_${gse}_${run}_$$"
  mkdir -p "$tmp"
  echo "[$gse][$run] fasterq-dump"
  fasterq-dump \
    -O "$tmp" \
    -t "$tmp" \
    -e "$FASTERQ_THREADS" \
    -p \
    --split-files \
    --include-technical \
    "$sra_file"
  find "$tmp" -maxdepth 1 -type f -name "${run}_*.fastq" -print0 |
    xargs -0 -r -n 1 -P 1 pigz -p "$PIGZ_THREADS"
  find "$tmp" -maxdepth 1 -type f -name "${run}_*.fastq.gz" -print0 |
    while IFS= read -r -d '' fq; do
      mv "$fq" "$fastq_dir/"
    done
  rm -rf "$tmp"
}

export -f convert_one_sra
export TMPDIR FASTERQ_THREADS PIGZ_THREADS

while IFS= read -r gse; do
  [ -z "$gse" ] && continue
  [[ "$gse" =~ ^# ]] && continue
  gse="${gse//$'\r'/}"
  gse_dir="${OUT_ROOT}/${gse}"
  runinfo_dir="${gse_dir}/runinfo"
  sra_dir="${gse_dir}/sra"
  fastq_dir="${gse_dir}/fastq_raw"
  log_dir="${gse_dir}/logs"
  mkdir -p "$runinfo_dir" "$sra_dir" "$fastq_dir" "$log_dir"

  runinfo="${runinfo_dir}/${gse}_runinfo.csv"
  links="${runinfo_dir}/${gse}_sra_links.txt"
  manifest="${runinfo_dir}/${gse}_run_manifest.csv"

  download_runinfo "$gse" "$runinfo"
  python3 "${ROOT}/scripts/apa_benchmark_prepare_sra_runinfo_20260718.py" \
    --gse "$gse" \
    --runinfo "$runinfo" \
    --links "$links" \
    --manifest "$manifest" | tee "${log_dir}/prepare_runinfo.log"

  echo "[$gse] Download SRA with aria2c"
  aria2c \
    --input-file="$links" \
    --dir="$sra_dir" \
    --check-certificate=false \
    --max-concurrent-downloads="$ARIA2_JOBS" \
    --max-connection-per-server="$ARIA2_CONN_PER_SERVER" \
    --split="$ARIA2_SPLIT" \
    --min-split-size=20M \
    --continue=true \
    --auto-file-renaming=false \
    --allow-overwrite=false \
    --max-tries=10 \
    --retry-wait=20 \
    --summary-interval=60 \
    --console-log-level=warn \
    --download-result=full \
    --log="${log_dir}/aria2c.log" \
    --log-level=warn

  normalize_sra_names "$sra_dir"

  if [ "$CONVERT_FASTQ" = "1" ]; then
    echo "[$gse] Convert SRA to FASTQ; parallel=$CONVERT_PARALLEL; fasterq_threads=$FASTERQ_THREADS"
    find "$sra_dir" -maxdepth 1 -type f -name '*.sra' -print0 |
      xargs -0 -r -n 1 -P "$CONVERT_PARALLEL" bash -c 'convert_one_sra "$3" "$1" "$2"' _ "$fastq_dir" "$gse"
  else
    echo "[$gse] CONVERT_FASTQ=0, skip FASTQ conversion"
  fi

  {
    echo "gse,sra_count,fastq_gz_count,sra_size_gb,fastq_size_gb"
    sra_count=$(find "$sra_dir" -maxdepth 1 -type f -name '*.sra' | wc -l | tr -d ' ')
    fq_count=$(find "$fastq_dir" -maxdepth 1 -type f -name '*.fastq.gz' | wc -l | tr -d ' ')
    sra_size=$(du -sBG "$sra_dir" 2>/dev/null | awk '{gsub("G", "", $1); print $1+0}')
    fq_size=$(du -sBG "$fastq_dir" 2>/dev/null | awk '{gsub("G", "", $1); print $1+0}')
    echo "${gse},${sra_count},${fq_count},${sra_size},${fq_size}"
  } > "${gse_dir}/${gse}_download_status.csv"
  cat "${gse_dir}/${gse}_download_status.csv"
done < "$GSE_LIST"

echo "DONE. Output root: $OUT_ROOT"
