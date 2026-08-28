#!/usr/bin/env python3
"""
BAM → BigWig v6 (本地缓存 + 全流程并行)

v5 基础上优化:
  Step 3 也并行化 — 多个 cell type 同时 merge+sort+bamCoverage

用法:
  conda activate samtools
  python bam_to_bigwig_v6.py --gse GSE106543 --parallel 10 --threads 4
  python bam_to_bigwig_v6.py --gse GSE130888 --parallel 10 --threads 4

依赖: samtools, deeptools (bamCoverage)
"""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime


# ─── 工具函数 ───

def slugify(name: str) -> str:
    s = re.sub(r'[^\w]', '_', name)
    return re.sub(r'_+', '_', s).strip('_')

def fmt_time(seconds: float) -> str:
    h, rem = divmod(int(seconds), 3600)
    m, s = divmod(rem, 60)
    if h > 0: return f"{h}h {m}m {s}s"
    if m > 0: return f"{m}m {s}s"
    return f"{s}s"

def fmt_size(nbytes: int) -> str:
    for unit in ['B', 'KB', 'MB', 'GB']:
        if nbytes < 1024: return f"{nbytes:.1f}{unit}"
        nbytes /= 1024
    return f"{nbytes:.1f}TB"

def _cleanup(*paths):
    for p in paths:
        try: os.remove(p)
        except OSError: pass


def cell_sample_id(cell: str) -> str:
    return cell.split("#", 1)[0] if "#" in cell else ""


def resolve_bam_path(bam_root: str, gsm: str):
    candidates = [(gsm, gsm)]
    if gsm.startswith("GSM_"):
        raw = gsm[4:]
        candidates.extend([(raw, raw), (gsm, raw)])

    seen = set()
    for dir_id, file_id in candidates:
        key = (dir_id, file_id)
        if key in seen:
            continue
        seen.add(key)
        for bam_path in (
            os.path.join(bam_root, dir_id, f"{file_id}_possorted_genome_bam.bam"),
            os.path.join(bam_root, dir_id, "Aligned.sortedByCoord.out.bam"),
        ):
            if os.path.exists(bam_path):
                return bam_path, dir_id
    return None, None


def resolve_bam_root(bam_src: str, gse: str) -> str:
    candidates = [
        os.path.join(bam_src, gse, "Final_res"),
        os.path.join(bam_src, gse, "results", "bd_rhapsody"),
        os.path.join(bam_src, gse, "results", "dropseq"),
    ]
    for path in candidates:
        if os.path.isdir(path):
            return path
    return candidates[0]


def barcode_from_row(row: dict) -> str:
    raw = (row.get("raw_barcode") or "").strip()
    if raw and raw.upper() != "NA":
        return raw

    raw_cell = (row.get("raw_Cell") or "").strip()
    if raw_cell and raw_cell.upper() != "NA" and "#" in raw_cell:
        return raw_cell.split("#", 1)[1]

    cell = (row.get("Cell") or "").strip()
    if "#" in cell:
        barcode = cell.split("#", 1)[1]
    else:
        barcode = cell

    return barcode if barcode.endswith("-1") else barcode + "-1"


# ─── Step 1: 构建 barcode 映射 + 生成 barcode 文件 ───

def build_barcode_files(apainfo_path, outdir):
    barcode_groups = defaultdict(lambda: defaultdict(set))
    slug_map = {}
    all_gsms = set()

    with open(apainfo_path, newline='') as f:
        rows = list(csv.DictReader(f))

    orig_ids = [row["orig.ident"] for row in rows]
    cell_ids = [cell_sample_id(row.get("Cell", "")) for row in rows]
    valid_cell_ids = [x for x in cell_ids if x]
    use_cell_ids = (
        len(valid_cell_ids) == len(rows)
        and len(set(valid_cell_ids)) > len(set(orig_ids))
    )
    if use_cell_ids:
        print(f"  样本 ID: 使用 Cell 前缀修正 ({len(set(orig_ids))} → {len(set(valid_cell_ids))})")

    for row, cell_id in zip(rows, cell_ids):
        gsm = cell_id if use_cell_ids else row["orig.ident"]
        barcode = barcode_from_row(row)
        cond_slug = slugify(row["Disease"])
        child_slug = slugify(row["celltype_child"])
        parent_slug = slugify(row["celltype_parent"])

        slug_map[cond_slug] = row["Disease"]
        slug_map[child_slug] = row["celltype_child"]
        slug_map[parent_slug] = row["celltype_parent"]

        barcode_groups[gsm][("child", cond_slug, child_slug)].add(barcode)
        barcode_groups[gsm][("parent", cond_slug, parent_slug)].add(barcode)
        all_gsms.add(gsm)

    bc_dir = os.path.join(outdir, "barcode_lists")
    os.makedirs(bc_dir, exist_ok=True)

    tasks = []
    for gsm in sorted(all_gsms):
        for key, barcodes in barcode_groups[gsm].items():
            gran, cond, ct = key
            fname = f"{gsm}_{gran}_{cond}_{ct}.txt"
            fpath = os.path.join(bc_dir, fname)
            with open(fpath, 'w') as out:
                out.write("\n".join(sorted(barcodes)) + "\n")
            tasks.append((gsm, key, fpath, len(barcodes)))

    return tasks, slug_map, sorted(all_gsms)


# ─── Step 2: samtools view -D 提取 (单个任务 worker) ───

def _extract_one(args):
    gsm, bam_key, barcode_file, bam_path, out_bam = args
    t0 = time.time()
    try:
        subprocess.run(
            ["samtools", "view", "-b", "-D", f"CB:{barcode_file}", "-o", out_bam, bam_path],
            check=True, capture_output=True, text=True
        )
        elapsed = time.time() - t0
        size = os.path.getsize(out_bam) if os.path.exists(out_bam) else 0
        return {"gsm": gsm, "key": bam_key, "out_bam": out_bam,
                "size": size, "elapsed": elapsed, "ok": True}
    except subprocess.CalledProcessError as e:
        return {"gsm": gsm, "key": bam_key, "out_bam": out_bam,
                "elapsed": time.time() - t0, "ok": False,
                "error": e.stderr[:200] if e.stderr else "unknown"}


# ─── Step 3: 单个 cell type 的 merge+sort+bamCoverage (worker) ───

def _one_celltype_to_bw(args):
    """
    Worker: 对一个 cell type 执行 merge → sort → index → bamCoverage。
    在独立进程中运行。
    """
    key, bam_list, gse, outdir, granularity, threads, bin_size, normalize = args
    _, cond, ct = key

    gran_dir = os.path.join(outdir, granularity)
    tmp_dir = os.path.join(outdir, "tmp_bam")
    os.makedirs(gran_dir, exist_ok=True)
    os.makedirs(tmp_dir, exist_ok=True)

    bw_name = f"{gse}_{cond}_{ct}.bw"
    bw_path = os.path.join(gran_dir, bw_name)

    # 唯一前缀防止并行冲突
    prefix = f"{gse}_{granularity}_{cond}_{ct}"
    merged = os.path.join(tmp_dir, f"{prefix}_merged.bam")
    sorted_bam = os.path.join(tmp_dir, f"{prefix}_sorted.bam")

    t0 = time.time()
    ok = True
    error_msg = ""

    try:
        # merge
        if len(bam_list) == 1:
            shutil.move(bam_list[0], merged)
        else:
            subprocess.run(
                ["samtools", "merge", "-@", str(threads), "-f", merged] + bam_list,
                check=True, capture_output=True, text=True
            )
            for b in bam_list: _cleanup(b)

        # sort
        subprocess.run(
            ["samtools", "sort", "-@", str(threads), "-o", sorted_bam, merged],
            check=True, capture_output=True, text=True
        )
        _cleanup(merged)

        # index
        subprocess.run(
            ["samtools", "index", "-@", str(threads), sorted_bam],
            check=True, capture_output=True, text=True
        )

        # bamCoverage
        cmd = ["bamCoverage", "--bam", sorted_bam, "--outFileName", bw_path,
               "--binSize", str(bin_size), "--numberOfProcessors", str(threads),
               "--outFileFormat", "bigwig"]
        if normalize != "None":
            cmd += ["--normalizeUsing", normalize]
        subprocess.run(cmd, check=True, capture_output=True, text=True)

    except subprocess.CalledProcessError as e:
        ok = False
        error_msg = e.stderr[:200] if e.stderr else "unknown"
    finally:
        _cleanup(merged, sorted_bam, sorted_bam + ".bai")

    elapsed = time.time() - t0
    bw_size = os.path.getsize(bw_path) if ok and os.path.exists(bw_path) else 0

    return {
        "key": key, "granularity": granularity, "bw_name": bw_name,
        "bw_size": bw_size, "elapsed": elapsed, "ok": ok, "error": error_msg
    }


# ─── 主流程 ───

def main():
    parser = argparse.ArgumentParser(description="BAM → BigWig v6 (全流程并行)")
    parser.add_argument("--gse", required=True)
    parser.add_argument("--bam-src", default="/nas23/lab/Mingki/apa_data_s3")
    parser.add_argument("--project-root", default="/s1/SHARE/03_scHDAPA")
    parser.add_argument("--cache-dir", default="/s1/SHARE/03_scHDAPA/tmp_bam_cache",
                        help="本地 SSD 缓存目录")
    parser.add_argument("--parallel", type=int, default=10,
                        help="Step 2 并行 samtools view -D 进程数 (默认: 10)")
    parser.add_argument("--parallel-bw", type=int, default=5,
                        help="Step 3 并行 merge+sort+bw 进程数 (默认: 5)")
    parser.add_argument("--threads", type=int, default=4,
                        help="每个 samtools sort/bamCoverage 的线程数 (默认: 4)")
    parser.add_argument("--bin-size", type=int, default=10)
    parser.add_argument("--normalize", default="RPKM")
    parser.add_argument("--skip-existing", action="store_true")
    parser.add_argument(
        "--granularity",
        choices=["both", "child", "parent"],
        default="both",
        help="Only generate one granularity layer, or both layers (default: both)",
    )
    args = parser.parse_args()

    gse = args.gse
    apainfo = os.path.join(args.project_root, f"analysis/{gse}/outputs/database/{gse}_APAinfo.csv")
    bam_root = resolve_bam_root(args.bam_src, gse)
    outdir = os.path.join(args.project_root, f"analysis/{gse}/outputs/apa/coverage_bw")
    cache_dir = os.path.join(args.cache_dir, gse)

    if not os.path.exists(apainfo):
        print(f"错误: APAinfo 不存在: {apainfo}"); sys.exit(1)
    if not os.path.isdir(bam_root):
        print(f"错误: BAM 目录不存在: {bam_root}"); sys.exit(1)

    tmp_dir = os.path.join(cache_dir, "tmp_bam")
    os.makedirs(tmp_dir, exist_ok=True)
    os.makedirs(cache_dir, exist_ok=True)

    t_start = time.time()
    start_time = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    print("=" * 60)
    print(f"BAM → BigWig v6 (全流程并行): {gse}")
    print("=" * 60)
    print(f"开始时间:     {start_time}")
    print(f"APAinfo:      {apainfo}")
    print(f"BAM 目录:     {bam_root}")
    print(f"本地缓存:     {cache_dir}")
    print(f"输出目录:     {outdir}")
    print(f"Step2 并行:   {args.parallel}")
    print(f"Step3 并行:   {args.parallel_bw}")
    print(f"每进程线程:   {args.threads}")
    print(f"层级:         {args.granularity}")
    print()

    # Step 1
    t0 = time.time()
    print(">>> Step 1: 生成 barcode 列表...")
    tasks, slug_map, all_gsms = build_barcode_files(apainfo, outdir)
    if args.granularity != "both":
        tasks = [t for t in tasks if t[1][0] == args.granularity]
    print(f"  GSM: {len(all_gsms)}, 任务数: {len(tasks)}, 耗时: {fmt_time(time.time()-t0)}")
    print()

    with open(os.path.join(outdir, "slug_map.json"), 'w') as f:
        json.dump(slug_map, f, indent=2, ensure_ascii=False)

    # Step 2: 逐个 GSM 拷贝 + 并行提取
    print(f">>> Step 2: 拷贝 + samtools view -D 并行提取...")
    all_sub_bams = defaultdict(list)

    gsm_tasks = defaultdict(list)
    for t in tasks:
        gsm_tasks[t[0]].append(t)

    t_step2 = time.time()
    for gi, gsm in enumerate(all_gsms, 1):
        src_bam, bam_sample_id = resolve_bam_path(bam_root, gsm)
        if not src_bam:
            print(f"  [{gi}/{len(all_gsms)}] {gsm} → 跳过 (BAM 不存在)")
            continue

        bam_size = os.path.getsize(src_bam)
        my_tasks = gsm_tasks[gsm]
        n_ct = len(my_tasks)

        local_bam = os.path.join(cache_dir, f"{gsm}_possorted_genome_bam.bam")
        bam_note = f" [BAM: {bam_sample_id}]" if bam_sample_id != gsm else ""
        print(f"  [{gi}/{len(all_gsms)}] {gsm}{bam_note} ({fmt_size(bam_size)})")

        # 拷贝
        t_copy = time.time()
        print(f"    拷贝到本地...", end="", flush=True)
        shutil.copy2(src_bam, local_bam)
        src_bai = src_bam + ".bai"
        if os.path.exists(src_bai):
            shutil.copy2(src_bai, local_bam + ".bai")
        print(f" {fmt_time(time.time() - t_copy)}")

        # 并行提取
        print(f"    并行提取 {n_ct} 个 cell type...", end="", flush=True)
        t1 = time.time()

        extract_args = []
        for (_, bam_key, bc_file, bc_count) in my_tasks:
            gran, cond, ct = bam_key
            out_bam = os.path.join(tmp_dir, f"{gsm}_{gran}_{cond}_{ct}.bam")
            extract_args.append((gsm, bam_key, bc_file, local_bam, out_bam))

        n_parallel = min(args.parallel, n_ct)
        ok_count = 0
        fail_count = 0

        with ProcessPoolExecutor(max_workers=n_parallel) as executor:
            futures = {executor.submit(_extract_one, a): a for a in extract_args}
            for future in as_completed(futures):
                r = future.result()
                if r["ok"]:
                    all_sub_bams[r["key"]].append(r["out_bam"])
                    ok_count += 1
                else:
                    fail_count += 1
                    print(f"\n    [错误] {r['gsm']} {r['key']}: {r.get('error','')}")

        print(f" {ok_count}ok/{fail_count}fail, {fmt_time(time.time() - t1)}")

        # 清理缓存
        _cleanup(local_bam, local_bam + ".bai")
        print(f"    缓存已清理")

    try: os.rmdir(cache_dir)
    except OSError: pass

    step2_elapsed = time.time() - t_step2
    print(f"  Step 2 总耗时: {fmt_time(step2_elapsed)}")
    print()

    # Step 3: 并行 merge+sort+bamCoverage
    print(f">>> Step 3: 并行 merge+sort+bamCoverage "
          f"(workers={args.parallel_bw}, threads={args.threads})...")

    total_success = total_skip = total_fail = 0

    granularities = ["child", "parent"] if args.granularity == "both" else [args.granularity]
    for granularity in granularities:
        gran_tasks = {k: v for k, v in all_sub_bams.items() if k[0] == granularity}
        n = len(gran_tasks)
        print(f"\n  --- {granularity} ({n} 个 cell type) ---")

        t2 = time.time()

        # 过滤已存在的
        to_process = {}
        for key, bam_list in sorted(gran_tasks.items()):
            _, cond, ct = key
            bw_path = os.path.join(outdir, granularity, f"{gse}_{cond}_{ct}.bw")
            if args.skip_existing and os.path.exists(bw_path):
                print(f"  {granularity}/{gse}_{cond}_{ct}.bw → 跳过")
                total_skip += 1
                for b in bam_list: _cleanup(b)
            else:
                to_process[key] = bam_list

        if not to_process:
            print(f"  全部跳过")
            continue

        # 并行执行
        worker_args = []
        for key, bam_list in sorted(to_process.items()):
            worker_args.append((
                key, bam_list, gse, outdir, granularity,
                args.threads, args.bin_size, args.normalize
            ))

        n_bw_parallel = min(args.parallel_bw, len(worker_args))

        with ProcessPoolExecutor(max_workers=n_bw_parallel) as executor:
            futures = {executor.submit(_one_celltype_to_bw, a): a for a in worker_args}
            for future in as_completed(futures):
                r = future.result()
                if r["ok"]:
                    total_success += 1
                    print(f"  {r['granularity']}/{r['bw_name']} → 完成 "
                          f"({fmt_size(r['bw_size'])}, {fmt_time(r['elapsed'])})")
                else:
                    total_fail += 1
                    print(f"  {r['granularity']}/{r['bw_name']} → 失败 ({r['error']})")

        elapsed = time.time() - t2
        gran_ok = sum(1 for a in worker_args
                      if any(f.result()["ok"] and f.result()["key"] == a[0]
                             for f in futures))
        print(f"  {granularity} 耗时: {fmt_time(elapsed)}")

    # 清理 tmp_bam 中间文件和目录
    if os.path.isdir(tmp_dir):
        shutil.rmtree(tmp_dir, ignore_errors=True)

    total_elapsed = time.time() - t_start
    total_bw = total_success + total_skip + total_fail
    end_time = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    print()
    print("=" * 60)
    print(f"Pipeline 完成: {gse}")
    print("=" * 60)
    print(f"开始时间: {start_time}")
    print(f"结束时间: {end_time}")
    print(f"总计: {total_bw}  成功: {total_success}  跳过: {total_skip}  失败: {total_fail}")
    print(f"总耗时: {fmt_time(total_elapsed)}")


if __name__ == "__main__":
    main()
