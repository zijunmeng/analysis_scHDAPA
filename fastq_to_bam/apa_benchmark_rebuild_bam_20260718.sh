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
        SERVER_TAG="S90"
        ;;
    91|S91|s91)
        export R_LIBS="/s1/SHARE/01_software/R_442_SeuratV5/library"
        export RSCRIPT="$HOME/anaconda3/envs/r442/bin/Rscript"
        export SAMTOOLS="$HOME/anaconda3/envs/samtools/bin/samtools"
        export TMPDIR="/s3/mengzijun/tmp"
        export SCANPY="$HOME/anaconda3/envs/samtools/bin/scanpy"
        CONDA_SH="$HOME/anaconda3/etc/profile.d/conda.sh"
        SERVER_TAG="S91"
        ;;
    97|S97|s97)
        export R_LIBS="/s1/SHARE/01_software/R_442_SeuratV5/library"
        export RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
        export SAMTOOLS="/s1/mengzijun/anaconda3/envs/samtools/bin/samtools"
        export TMPDIR="/s972/mengzijun/tmp"
        CONDA_SH="/s1/mengzijun/anaconda3/etc/profile.d/conda.sh"
        SERVER_TAG="S97"
        ;;
    98|S98|s98)
        export R_LIBS="/s1/SHARE/01_software/R_442_SeuratV5/library"
        export RSCRIPT="/s1/mengzijun/anaconda3/envs/r442/bin/Rscript"
        export SAMTOOLS="/s1/mengzijun/anaconda3/envs/samtools/bin/samtools"
        export TMPDIR="/s982/mengzijun/tmp"
        CONDA_SH="/s1/mengzijun/anaconda3/etc/profile.d/conda.sh"
        SERVER_TAG="S98"
        ;;
    *)
        echo "错误：未知服务器 $HOSTNAME_SHORT，请检查环境配置。" >&2
        exit 1
        ;;
esac

ROOT="/s1/SHARE/03_scHDAPA"
TASK_TSV="${TASK_TSV:?TASK_TSV is required: two columns <GSE><TAB><download_root>}"
OUT_ROOT="${OUT_ROOT:-${TMPDIR}/scHDAPA_apa_benchmark_bam_rebuild_20260718/${SERVER_TAG}}"
CELLRANGER="${CELLRANGER:-/s1/SHARE/01_software/cellranger-9.0.0/cellranger}"
TRANSCRIPTOME="${TRANSCRIPTOME:-/s1/SHARE/00_ref_genecode/refdata-gex-GRCh38-2024-A}"

CONVERT_PARALLEL="${CONVERT_PARALLEL:-3}"
FASTERQ_THREADS="${FASTERQ_THREADS:-10}"
PIGZ_THREADS="${PIGZ_THREADS:-8}"
MERGE_THREADS="${MERGE_THREADS:-8}"
CELLRANGER_CONCURRENT="${CELLRANGER_CONCURRENT:-2}"
CELLRANGER_CORES="${CELLRANGER_CORES:-24}"
CELLRANGER_MEMGB="${CELLRANGER_MEMGB:-120}"
REMOVE_READ="${REMOVE_READ:-R1}"

mkdir -p "$OUT_ROOT" "$TMPDIR"

if [ -f "$CONDA_SH" ]; then
  set +u
  # shellcheck disable=SC1090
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
need_tool fasterq-dump
need_tool pigz

if [ ! -x "$CELLRANGER" ]; then
  echo "ERROR: CELLRANGER is not executable: $CELLRANGER" >&2
  exit 1
fi
if [ ! -d "$TRANSCRIPTOME" ]; then
  echo "ERROR: transcriptome reference not found: $TRANSCRIPTOME" >&2
  exit 1
fi
if [ ! -s "$TASK_TSV" ]; then
  echo "ERROR: TASK_TSV not found or empty: $TASK_TSV" >&2
  exit 1
fi

log_msg() {
  echo "[$(date '+%F %T')] $*"
}

normalize_sra_names() {
  local sra_dir="$1"
  find "$sra_dir" -maxdepth 1 -type f \( -name 'SRR[0-9]*' -o -name 'ERR[0-9]*' -o -name 'DRR[0-9]*' \) ! -name '*.*' -print0 |
    while IFS= read -r -d '' f; do
      if [ ! -e "${f}.sra" ]; then
        mv "$f" "${f}.sra"
      fi
    done
}

convert_one_sra() {
  local fastq_dir="$1"
  local gse="$2"
  local sra_file="$3"
  local run
  run=$(basename "$sra_file")
  run="${run%.sra}"
  if ls "${fastq_dir}/${run}"_*".fastq.gz" >/dev/null 2>&1; then
    echo "[$gse][$run] FASTQ exists, skip conversion"
    return 0
  fi
  if ls "${fastq_dir}/${run}"_*".fastq" >/dev/null 2>&1; then
    echo "[$gse][$run] uncompressed FASTQ exists, pigz only"
    pigz -p "$PIGZ_THREADS" -f "${fastq_dir}/${run}"_*.fastq
    return 0
  fi
  if [ -e "${sra_file}.aria2" ]; then
    echo "[$gse][$run] aria2 sidecar exists; download may be incomplete, skip: $sra_file" >&2
    return 1
  fi
  echo "[$gse][$run] fasterq-dump"
  fasterq-dump \
    --split-files \
    --include-technical \
    -e "$FASTERQ_THREADS" \
    -O "$fastq_dir" \
    "$sra_file"
  echo "[$gse][$run] pigz"
  pigz -p "$PIGZ_THREADS" -f "${fastq_dir}/${run}"_*.fastq
}

export FASTERQ_THREADS PIGZ_THREADS
export -f convert_one_sra

make_merge_metadata() {
  local run_manifest="$1"
  local metadata_csv="$2"
  python3 - "$run_manifest" "$metadata_csv" <<'PY'
import csv
import re
import sys

src, dst = sys.argv[1], sys.argv[2]
with open(src, newline="", encoding="utf-8", errors="replace") as handle:
    reader = csv.DictReader(handle)
    rows = list(reader)
if not rows:
    raise SystemExit(f"empty run manifest: {src}")

def sample_name(row):
    for key in ("SampleName", "Sample", "BioSample", "Experiment", "LibraryName"):
        val = (row.get(key) or "").strip()
        if val:
            m = re.search(r"(GSM\d+)", val)
            return m.group(1) if m else re.sub(r"[^A-Za-z0-9_.-]+", "_", val)
    raise SystemExit(f"cannot infer sample name for row: {row}")

with open(dst, "w", newline="", encoding="utf-8") as handle:
    writer = csv.writer(handle)
    writer.writerow(["sample_alias", "run_accession"])
    for row in rows:
        run = (row.get("Run") or "").strip()
        if not re.match(r"^[SED]RR\d+$", run):
            continue
        writer.writerow([sample_name(row), run])
PY
}

run_cellranger_one() {
  local gse="$1"
  local sample_dir="$2"
  local cellranger_root="$3"
  local sample
  sample=$(basename "$sample_dir")
  local bam="${cellranger_root}/${sample}/outs/possorted_genome_bam.bam"
  if [ -s "$bam" ]; then
    echo "[$gse][$sample] BAM exists, skip: $bam"
    return 0
  fi

  if [ -e "${cellranger_root}/${sample}" ] && [ ! -s "$bam" ]; then
    local backup="${cellranger_root}/${sample}.incomplete_$(date +%Y%m%d_%H%M%S)"
    echo "[$gse][$sample] incomplete output exists, move to: $backup"
    mv "${cellranger_root}/${sample}" "$backup"
  fi

  echo "[$gse][$sample] cellranger count"
  (
    cd "$cellranger_root"
    "$CELLRANGER" count \
      --id "$sample" \
      --transcriptome "$TRANSCRIPTOME" \
      --fastqs "$sample_dir" \
      --sample "$sample" \
      --chemistry auto \
      --create-bam true \
      --localcores "$CELLRANGER_CORES" \
      --localmem "$CELLRANGER_MEMGB"
  )
  if [ ! -s "$bam" ]; then
    echo "[$gse][$sample] ERROR: BAM not produced: $bam" >&2
    return 1
  fi
}

export CELLRANGER TRANSCRIPTOME CELLRANGER_CORES CELLRANGER_MEMGB
export -f run_cellranger_one

process_gse() {
  local gse="$1"
  local download_root="$2"
  local gse_dir="${download_root}/${gse}"
  local sra_dir="${gse_dir}/sra"
  local fastq_dir="${gse_dir}/fastq_raw"
  local run_manifest="${gse_dir}/runinfo/${gse}_run_manifest.csv"
  local gse_out="${OUT_ROOT}/${gse}"
  local metadata_csv="${gse_out}/${gse}_cellranger_metadata.csv"
  local organized_fastq="${gse_out}/organized_fastq"
  local cellranger_root="${gse_out}/cellranger_output"
  local log_dir="${gse_out}/logs"

  mkdir -p "$gse_out" "$organized_fastq" "$cellranger_root" "$log_dir"
  log_msg "[$gse] start; download_root=$download_root"

  if [ ! -d "$gse_dir" ]; then
    echo "[$gse] ERROR: GSE download dir not found: $gse_dir" >&2
    return 1
  fi
  if [ ! -d "$sra_dir" ]; then
    echo "[$gse] ERROR: sra dir not found: $sra_dir" >&2
    return 1
  fi
  if [ ! -s "$run_manifest" ]; then
    echo "[$gse] ERROR: run manifest not found: $run_manifest" >&2
    return 1
  fi

  mkdir -p "$fastq_dir"
  normalize_sra_names "$sra_dir"

  local sra_count
  sra_count=$(find "$sra_dir" -maxdepth 1 -type f -name '*.sra' | wc -l | tr -d ' ')
  if [ "$sra_count" -eq 0 ]; then
    echo "[$gse] ERROR: no .sra files in $sra_dir" >&2
    return 1
  fi

  log_msg "[$gse] convert SRA -> FASTQ; sra_count=$sra_count"
  find "$sra_dir" -maxdepth 1 -type f -name '*.sra' -print0 |
    xargs -0 -r -n 1 -P "$CONVERT_PARALLEL" bash -c 'convert_one_sra "$1" "$2" "$3"' _ "$fastq_dir" "$gse"

  make_merge_metadata "$run_manifest" "$metadata_csv"
  log_msg "[$gse] organize FASTQ by sample"
  python3 "${ROOT}/refs/codes/GSE171306_src/pipeline_cellranger.py" merge \
    --metadata "$metadata_csv" \
    --base-path "$fastq_dir" \
    --fastq-dir "$organized_fastq" \
    --threads "$MERGE_THREADS" \
    --remove-read "$REMOVE_READ"

  local sample_count
  sample_count=$(find "$organized_fastq" -mindepth 1 -maxdepth 1 -type d | wc -l | tr -d ' ')
  if [ "$sample_count" -eq 0 ]; then
    echo "[$gse] ERROR: no organized sample FASTQ dirs: $organized_fastq" >&2
    return 1
  fi

  log_msg "[$gse] run cellranger; sample_count=$sample_count; concurrent=$CELLRANGER_CONCURRENT"
  find "$organized_fastq" -mindepth 1 -maxdepth 1 -type d -print0 |
    xargs -0 -r -n 1 -P "$CELLRANGER_CONCURRENT" bash -c 'run_cellranger_one "$1" "$3" "$2"' _ "$gse" "$cellranger_root"

  local bam_count
  bam_count=$(find "$cellranger_root" -path '*/outs/possorted_genome_bam.bam' -type f -size +0c | wc -l | tr -d ' ')
  {
    echo "gse,sra_count,sample_count,bam_count,cellranger_root"
    echo "${gse},${sra_count},${sample_count},${bam_count},${cellranger_root}"
  } > "${gse_out}/${gse}_bam_rebuild_status.csv"
  cat "${gse_out}/${gse}_bam_rebuild_status.csv"
  if [ "$bam_count" -ne "$sample_count" ]; then
    echo "[$gse] ERROR: incomplete BAM rebuild: bam_count=${bam_count}, sample_count=${sample_count}" >&2
    return 1
  fi
  log_msg "[$gse] done"
}

failed=0
while IFS=$'\t' read -r gse download_root extra; do
  [ -z "${gse:-}" ] && continue
  case "$gse" in \#*) continue ;; esac
  if [ -n "${extra:-}" ]; then
    echo "ERROR: invalid TASK_TSV row has more than two columns: $gse $download_root $extra" >&2
    failed=1
    continue
  fi
  if ! process_gse "$gse" "$download_root" > "${OUT_ROOT}/${gse}.bam_rebuild.log" 2>&1; then
    echo "[$gse] FAILED; see ${OUT_ROOT}/${gse}.bam_rebuild.log" >&2
    failed=1
  else
    echo "[$gse] OK; see ${OUT_ROOT}/${gse}.bam_rebuild.log"
  fi
done < "$TASK_TSV"

if [ "$failed" -ne 0 ]; then
  echo "Some GSE failed. Check logs under: $OUT_ROOT" >&2
  exit 1
fi

echo "All GSE completed. OUT_ROOT=$OUT_ROOT"
