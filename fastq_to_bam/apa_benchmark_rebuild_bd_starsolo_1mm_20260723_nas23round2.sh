#!/usr/bin/env bash
# Round-2 (NAS23) BD Rhapsody STARsolo rebuild with --soloCBmatchWLtype 1MM fix.
#   GSE157424 (0/2)
# Round-1 failure (confirmed from Log.out):
#   "EXITING because of fatal PARAMETERS error: --soloCBmatchWLtype 1MM_multi
#    does not work with --soloType CB_UMI_Complex
#    SOLUTION: use allowed option: Exact OR 1MM"
# This script copies apa_benchmark_rebuild_starsolo_non10x_20260721.sh and:
#   * explicitly passes --soloCBmatchWLtype 1MM in the bd_rhapsody branch
#   * FORCE_STARSOLO=1 default (round-1 produced bad/incomplete output)
#   * NAS23 work_rebuild_round2 output, STAR index GRCh38_STAR_db
#   * resume check: skip sample whose Aligned.sortedByCoord.out.bam exists & non-empty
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

ROOT="${ROOT:-/s1/SHARE/03_scHDAPA}"
NAS23_ROOT="${NAS23_ROOT:-/nas23/lab/mengzijun/02_rawdata/01_schdapa/apa_benchmark_202607}"
WORKDIR="${WORKDIR:-${NAS23_ROOT}/work_rebuild_round2}"
# TASK_TSV: <GSE><TAB>bd_rhapsody<TAB><nas23_download_root>
TASK_TSV="${TASK_TSV:?TASK_TSV is required: <GSE><TAB>bd_rhapsody<TAB><nas23_download_root>}"
OUT_ROOT="${OUT_ROOT:-${WORKDIR}/bd_starsolo_1mm_${SERVER_TAG}}"
STAR_INDEX="${STAR_INDEX:-/s1/SHARE/00_ref_genecode/04_genecode_GRCh38_STAR_db}"
STAR_BIN="${STAR_BIN:-$(dirname "$SAMTOOLS")/STAR}"

STAR_CONCURRENT="${STAR_CONCURRENT:-2}"
STAR_THREADS="${STAR_THREADS:-16}"
LIMIT_BAM_SORT_RAM="${LIMIT_BAM_SORT_RAM:-60000000000}"
# round-1 output was fatal-parameter failure -> default force a fresh run
FORCE_STARSOLO="${FORCE_STARSOLO:-1}"

# BD Rhapsody CB_UMI_Complex geometry (unchanged from round-1)
BD_SOLO_CB_POSITION="${BD_SOLO_CB_POSITION:-0_0_0_8 0_21_0_29 0_43_0_51}"
BD_SOLO_UMI_POSITION="${BD_SOLO_UMI_POSITION:-0_52_0_59}"
BD_SOLO_CB_WHITELIST="${BD_SOLO_CB_WHITELIST:-None None None}"
# THE FIX: 1MM_multi is incompatible with CB_UMI_Complex; STAR demands Exact or 1MM.
BD_SOLO_CB_MATCH_WL_TYPE="${BD_SOLO_CB_MATCH_WL_TYPE:-1MM}"

mkdir -p "$OUT_ROOT" "$TMPDIR"

if [ -f "$CONDA_SH" ]; then
  set +u
  # shellcheck disable=SC1090
  source "$CONDA_SH"
  conda activate samtools || true
  set -u
fi

need_path() {
  if [ ! -e "$1" ]; then
    echo "ERROR: required path not found: $1" >&2
    exit 1
  fi
}

need_path "$TASK_TSV"
need_path "$STAR_INDEX"
if ! command -v "$STAR_BIN" >/dev/null 2>&1; then
  echo "ERROR: STAR executable not found in PATH: $STAR_BIN" >&2
  exit 1
fi
if ! "$STAR_BIN" --help 2>&1 | grep -q "CB_UMI_Complex"; then
  echo "ERROR: STAR_BIN does not support STARsolo CB_UMI_Complex: $STAR_BIN" >&2
  echo "Use STAR >= 2.7.9/2.7.10 from the samtools conda env, e.g. $(dirname "$SAMTOOLS")/STAR" >&2
  exit 1
fi

log_msg() {
  echo "[$(date '+%F %T')] $*"
}

make_sample_run_tsv() {
  local run_manifest="$1"
  local sample_run_tsv="$2"
  python3 - "$run_manifest" "$sample_run_tsv" <<'PY'
import csv
import re
import sys

src, dst = sys.argv[1], sys.argv[2]
with open(src, newline="", encoding="utf-8", errors="replace") as handle:
    rows = list(csv.DictReader(handle))
if not rows:
    raise SystemExit(f"empty run manifest: {src}")

def infer_sample(row):
    for key in ("SampleName", "Sample", "BioSample", "Experiment", "LibraryName"):
        val = (row.get(key) or "").strip()
        if val:
            m = re.search(r"(GSM\d+)", val)
            return m.group(1) if m else re.sub(r"[^A-Za-z0-9_.-]+", "_", val)
    raise SystemExit(f"cannot infer sample name for row: {row}")

with open(dst, "w", encoding="utf-8") as out:
    for row in rows:
        run = (row.get("Run") or "").strip()
        if re.match(r"^[SED]RR\d+$", run):
            out.write(f"{infer_sample(row)}\t{run}\n")
PY
}

organize_fastq_by_sample() {
  local gse="$1"
  local fastq_raw="$2"
  local sample_run_tsv="$3"
  local sample_fastq_root="$4"
  python3 - "$gse" "$fastq_raw" "$sample_run_tsv" "$sample_fastq_root" <<'PY'
from collections import defaultdict
from pathlib import Path
import os
import shutil
import sys

gse, fastq_raw, sample_run_tsv, sample_fastq_root = sys.argv[1:]
fastq_raw = Path(fastq_raw)
sample_fastq_root = Path(sample_fastq_root)
sample_fastq_root.mkdir(parents=True, exist_ok=True)

sample_runs = defaultdict(list)
with open(sample_run_tsv, encoding="utf-8") as handle:
    for line in handle:
        if not line.strip():
            continue
        sample, run = line.rstrip("\n").split("\t")[:2]
        sample_runs[sample].append(run)

if not sample_runs:
    raise SystemExit(f"[{gse}] no sample/run rows in {sample_run_tsv}")

def cat_fastqs(srcs, dst):
    expected = sum(s.stat().st_size for s in srcs)
    if dst.exists() and dst.stat().st_size == expected:
        return False
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(dst.suffix + ".tmp")
    with open(tmp, "wb") as out:
        for src in srcs:
            with open(src, "rb") as inp:
                shutil.copyfileobj(inp, out, length=1024 * 1024)
    os.replace(tmp, dst)
    return True

ok = 0
failed = 0
for sample, runs in sorted(sample_runs.items()):
    r1s = []
    r2s = []
    for run in runs:
        r1 = fastq_raw / f"{run}_1.fastq.gz"
        r2 = fastq_raw / f"{run}_2.fastq.gz"
        if not r1.exists() or not r2.exists():
            print(f"[{gse}][{sample}] missing FASTQ pair for {run}: {r1} {r2}", file=sys.stderr)
            failed += 1
            continue
        r1s.append(r1)
        r2s.append(r2)
    if not r1s or not r2s:
        continue
    sample_dir = sample_fastq_root / sample
    cat_fastqs(r1s, sample_dir / f"{sample}_R1.fastq.gz")
    cat_fastqs(r2s, sample_dir / f"{sample}_R2.fastq.gz")
    print(f"[{gse}][{sample}] organized {len(runs)} runs -> {sample_dir}")
    ok += 1

print(f"[{gse}] organize done: ok_samples={ok} failed_rows={failed}")
if ok == 0 or failed:
    raise SystemExit(1)
PY
}

run_starsolo_one() {
  local gse="$1"
  local platform="$2"
  local sample_dir="$3"
  local results_root="$4"
  local sample
  sample=$(basename "$sample_dir")
  local out_dir="${results_root}/${platform}/${sample}"
  local prefix="${out_dir}/"
  local bam="${out_dir}/Aligned.sortedByCoord.out.bam"
  local r1="${sample_dir}/${sample}_R1.fastq.gz"
  local r2="${sample_dir}/${sample}_R2.fastq.gz"

  if [ "$FORCE_STARSOLO" != "1" ] && [ -s "$bam" ]; then
    echo "[$gse][$sample] BAM exists, skip: $bam"
    return 0
  fi

  if [ -e "$out_dir" ] && [ ! -s "$bam" ]; then
    local backup="${out_dir}.incomplete_$(date +%Y%m%d_%H%M%S)"
    echo "[$gse][$sample] move incomplete output to $backup"
    mv "$out_dir" "$backup"
  elif [ "$FORCE_STARSOLO" = "1" ] && [ -e "$out_dir" ]; then
    local backup="${out_dir}.force_backup_$(date +%Y%m%d_%H%M%S)"
    echo "[$gse][$sample] FORCE_STARSOLO=1 move existing output to $backup"
    mv "$out_dir" "$backup"
  fi

  mkdir -p "$out_dir"
  echo "[$gse][$sample] STARsolo platform=$platform soloCBmatchWLtype=$BD_SOLO_CB_MATCH_WL_TYPE"

  if [ "$platform" = "bd_rhapsody" ]; then
    read -r -a bd_cb_positions <<< "$BD_SOLO_CB_POSITION"
    read -r -a bd_umi_positions <<< "$BD_SOLO_UMI_POSITION"
    read -r -a bd_cb_whitelist <<< "$BD_SOLO_CB_WHITELIST"
    # NOTE: --soloCBmatchWLtype 1MM is THE FIX (1MM_multi is incompatible with CB_UMI_Complex).
    "$STAR_BIN" \
      --runThreadN "$STAR_THREADS" \
      --genomeDir "$STAR_INDEX" \
      --readFilesIn "$r2" "$r1" \
      --readFilesCommand zcat \
      --outFileNamePrefix "$prefix" \
      --outSAMtype BAM SortedByCoordinate \
      --limitBAMsortRAM "$LIMIT_BAM_SORT_RAM" \
      --outSAMattributes NH HI nM AS CR UR CB UB GX GN \
      --soloType CB_UMI_Complex \
      --soloCBmatchWLtype "$BD_SOLO_CB_MATCH_WL_TYPE" \
      --soloCBposition "${bd_cb_positions[@]}" \
      --soloUMIposition "${bd_umi_positions[@]}" \
      --soloCBwhitelist "${bd_cb_whitelist[@]}" \
      --soloFeatures Gene GeneFull \
      --soloCellFilter EmptyDrops_CR
  else
    echo "[$gse][$sample] ERROR: this script only supports bd_rhapsody, got: $platform" >&2
    return 1
  fi

  if [ ! -s "$bam" ]; then
    echo "[$gse][$sample] ERROR: BAM not produced: $bam" >&2
    return 1
  fi
}

export STAR_BIN STAR_INDEX STAR_THREADS LIMIT_BAM_SORT_RAM FORCE_STARSOLO
export BD_SOLO_CB_POSITION BD_SOLO_UMI_POSITION BD_SOLO_CB_WHITELIST BD_SOLO_CB_MATCH_WL_TYPE
export -f run_starsolo_one

process_gse() {
  local gse="$1"
  local platform="$2"
  local download_root="$3"
  local gse_dir="${download_root}/${gse}"
  local fastq_raw="${gse_dir}/fastq_raw"
  local run_manifest="${gse_dir}/runinfo/${gse}_run_manifest.csv"
  local gse_out="${OUT_ROOT}/${gse}"
  local sample_fastq_root="${gse_out}/sample_fastq"
  local results_root="${gse_out}/results"
  local sample_run_tsv="${gse_out}/${gse}_sample_runs.tsv"

  mkdir -p "$gse_out" "$sample_fastq_root" "$results_root"
  log_msg "[$gse] START platform=$platform download_root=$download_root"

  need_path "$gse_dir"
  need_path "$fastq_raw"
  need_path "$run_manifest"
  make_sample_run_tsv "$run_manifest" "$sample_run_tsv"
  organize_fastq_by_sample "$gse" "$fastq_raw" "$sample_run_tsv" "$sample_fastq_root"

  local sample_count
  sample_count=$(find "$sample_fastq_root" -mindepth 1 -maxdepth 1 -type d | wc -l | tr -d ' ')
  if [ "$sample_count" -eq 0 ]; then
    echo "[$gse] ERROR: no sample FASTQ dirs: $sample_fastq_root" >&2
    return 1
  fi

  log_msg "[$gse] run STARsolo sample_count=$sample_count concurrent=$STAR_CONCURRENT threads=$STAR_THREADS"
  set +e
  find "$sample_fastq_root" -mindepth 1 -maxdepth 1 -type d -print0 |
    xargs -0 -r -n 1 -P "$STAR_CONCURRENT" bash -c 'run_starsolo_one "$1" "$2" "$4" "$3"' _ "$gse" "$platform" "$results_root"
  local star_exit=$?
  set -e

  local bam_count
  bam_count=$(find "$results_root/$platform" -path '*/Aligned.sortedByCoord.out.bam' -type f -size +0c 2>/dev/null | wc -l | tr -d ' ')
  {
    echo "gse,platform,sample_count,bam_count,results_root,starsolo_xargs_exit,soloCBmatchWLtype,round"
    echo "${gse},${platform},${sample_count},${bam_count},${results_root},${star_exit},${BD_SOLO_CB_MATCH_WL_TYPE},nas23_round2_bd_1mm"
  } > "${gse_out}/${gse}_${platform}_starsolo_status.csv"
  cat "${gse_out}/${gse}_${platform}_starsolo_status.csv"

  if [ "$bam_count" -ne "$sample_count" ]; then
    echo "[$gse] ERROR: incomplete STARsolo BAM rebuild: bam_count=${bam_count}, sample_count=${sample_count}" >&2
    return 1
  fi
  log_msg "[$gse] DONE"
}

failed=0
while IFS=$'\t' read -r gse platform download_root extra; do
  [ -z "${gse:-}" ] && continue
  case "$gse" in \#*) continue ;; esac
  if [ -n "${extra:-}" ]; then
    echo "ERROR: invalid TASK_TSV row (expected 3 cols): $gse $platform $download_root $extra" >&2
    failed=1
    continue
  fi
  if ! process_gse "$gse" "$platform" "$download_root" > "${OUT_ROOT}/${gse}.${platform}.starsolo.log" 2>&1; then
    echo "[$gse] FAILED; see ${OUT_ROOT}/${gse}.${platform}.starsolo.log" >&2
    failed=1
  else
    echo "[$gse] OK; see ${OUT_ROOT}/${gse}.${platform}.starsolo.log"
  fi
done < "$TASK_TSV"

if [ "$failed" -ne 0 ]; then
  echo "Some BD STARsolo GSE failed. Check logs under: $OUT_ROOT" >&2
  exit 1
fi

echo "All BD STARsolo GSE completed. OUT_ROOT=$OUT_ROOT"
