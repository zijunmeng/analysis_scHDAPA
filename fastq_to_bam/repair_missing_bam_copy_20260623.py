#!/usr/bin/env python3
"""Copy or link recovered 10x BAM files into the original apa_data_s98 layout.

Source layout:
  /nas31/lab/Mingki/apa_data/<GSE>/batch_scripts/cellranger_output/<GSM>/outs/possorted_genome_bam.bam

Target layout required by scripts/bam_to_bigwig/bam_to_bigwig_v6.py:
  /nas32/lab/Mingki/apadata/apa_data_s98/<GSE>/Final_res/<GSM>/<GSM>_possorted_genome_bam.bam

When /nas32 does not have enough space, use --mode symlink. The downstream
BigWig script follows the symlink and copies the linked BAM to local cache.
"""

from __future__ import annotations

import argparse
import csv
import shutil
from pathlib import Path


DEFAULT_SOURCE_ROOT = Path("/nas31/lab/Mingki/apa_data")
DEFAULT_TARGET_ROOT = Path("/nas32/lab/Mingki/apadata/apa_data_s98")


def read_gses(args: argparse.Namespace) -> list[str]:
    out: list[str] = []
    if args.gse:
        out.extend(args.gse)
    if args.gse_list:
        for path in args.gse_list:
            for line in Path(path).read_text().splitlines():
                line = line.strip()
                if line and not line.startswith("#"):
                    out.append(line.split()[0])
    seen: set[str] = set()
    return [x for x in out if x.startswith("GSE") and not (x in seen or seen.add(x))]


def gsm_dirs(path: Path) -> dict[str, Path]:
    if not path.is_dir():
        return {}
    return {p.name: p for p in sorted(path.iterdir()) if p.is_dir() and p.name.startswith("GSM")}


def place_one(src: Path, dst: Path, apply: bool, force: bool, mode: str) -> tuple[str, int]:
    if not src.is_file():
        return "missing_source", 0
    size = src.stat().st_size
    if dst.exists() or dst.is_symlink():
        if dst.is_symlink() and Path(os_readlink_abs(dst)).resolve() == src.resolve():
            return "already_linked", size
        if not force:
            try:
                if dst.stat().st_size == size:
                    return "already_same_size", size
            except FileNotFoundError:
                pass
            return "exists_size_mismatch", size
    if apply:
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.exists() or dst.is_symlink():
            dst.unlink()
        if mode == "symlink":
            dst.symlink_to(src)
        else:
            shutil.copy2(src, dst)
    if apply:
        return ("linked" if mode == "symlink" else "copied"), size
    return ("would_link" if mode == "symlink" else "would_copy"), size


def os_readlink_abs(path: Path) -> Path:
    target = Path(path.readlink())
    if target.is_absolute():
        return target
    return path.parent / target


def copy_gse(gse: str, source_root: Path, target_root: Path, apply: bool, force: bool, mode: str) -> list[dict[str, object]]:
    src_root = source_root / gse / "batch_scripts" / "cellranger_output"
    dst_root = target_root / gse / "Final_res"
    src_gsms = gsm_dirs(src_root)
    dst_gsms = gsm_dirs(dst_root)
    all_gsms = sorted(set(src_gsms) | set(dst_gsms))
    rows: list[dict[str, object]] = []
    for gsm in all_gsms:
        src_dir = src_gsms.get(gsm)
        dst_dir = dst_root / gsm
        src_bam = src_dir / "outs" / "possorted_genome_bam.bam" if src_dir else Path("__missing__")
        src_bai = Path(str(src_bam) + ".bai") if src_dir else Path("__missing__")
        dst_bam = dst_dir / f"{gsm}_possorted_genome_bam.bam"
        dst_bai = Path(str(dst_bam) + ".bai")

        bam_status, bam_size = place_one(src_bam, dst_bam, apply=apply, force=force, mode=mode)
        bai_status, bai_size = place_one(src_bai, dst_bai, apply=apply, force=force, mode=mode)
        rows.append(
            {
                "GSE": gse,
                "GSM": gsm,
                "source_gsm_dir": str(src_dir) if src_dir else "",
                "target_gsm_dir": str(dst_dir),
                "source_bam": str(src_bam) if src_dir else "",
                "target_bam": str(dst_bam),
                "bam_status": bam_status,
                "bam_size": bam_size,
                "bai_status": bai_status,
                "bai_size": bai_size,
                "target_had_gsm_dir": gsm in dst_gsms,
            }
        )
    return rows


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gse", action="append")
    parser.add_argument("--gse-list", action="append", type=Path)
    parser.add_argument("--source-root", type=Path, default=DEFAULT_SOURCE_ROOT)
    parser.add_argument("--target-root", type=Path, default=DEFAULT_TARGET_ROOT)
    parser.add_argument("--audit", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--mode", choices=["copy", "symlink"], default="copy")
    args = parser.parse_args()

    gses = read_gses(args)
    if not gses:
        raise SystemExit("No GSE IDs provided")

    rows: list[dict[str, object]] = []
    for gse in gses:
        rows.extend(copy_gse(gse, args.source_root, args.target_root, args.apply, args.force, args.mode))
    write_csv(args.audit, rows)

    copied = sum(1 for r in rows if r["bam_status"] in {"copied", "linked"})
    would_copy = sum(1 for r in rows if r["bam_status"] in {"would_copy", "would_link"})
    already = sum(1 for r in rows if r["bam_status"] in {"already_same_size", "already_linked"})
    bad = [r for r in rows if r["bam_status"] in {"missing_source", "exists_size_mismatch"}]
    total_gib = sum(int(r["bam_size"]) for r in rows if str(r["bam_status"]) in {"copied", "linked", "would_copy", "would_link", "already_same_size", "already_linked"}) / 1024**3
    print(f"gse_count={len(gses)} gsm_rows={len(rows)} apply={args.apply} force={args.force} mode={args.mode}")
    print(f"bam_placed={copied} bam_would_place={would_copy} bam_already={already} total_bam_gib={total_gib:.2f}")
    print(f"bad_rows={len(bad)} audit={args.audit}")
    if bad:
        for row in bad[:20]:
            print(f"BAD {row['GSE']} {row['GSM']} bam_status={row['bam_status']} source={row['source_bam']} target={row['target_bam']}")
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
