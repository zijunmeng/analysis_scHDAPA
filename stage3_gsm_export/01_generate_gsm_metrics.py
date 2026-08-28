#!/usr/bin/env python3
"""
从 APAinfo.csv 生成 GSM 级别的汇总数据，供 Experiment 页面使用。

产出:
  1. {GSE}_gsm_summary.csv          — 每个 GSM 的基本统计
  2. {GSE}_gsm_celltype_composition.csv — 每个 GSM 的细胞类型组成
  3. {GSE}_gsm_pdui_stats.csv       — 每个 GSM × celltype 的 PDUI 统计
  4. {GSE}_gsm_qc_stats.csv         — 每个 GSM × celltype 的 QC 指标

用法:
  python 01_generate_gsm_metrics.py --gse GSE130888
  python 01_generate_gsm_metrics.py -l gse_list.txt
"""

import argparse
import csv
import os
import sys
import time
from collections import defaultdict
from datetime import datetime
import statistics


PROJECT_ROOT = "/s1/SHARE/03_scHDAPA"


def process_one_gse(gse):
    apainfo = os.path.join(PROJECT_ROOT, f"analysis/{gse}/outputs/database/{gse}_APAinfo.csv")
    outdir = os.path.join(PROJECT_ROOT, f"analysis/{gse}/outputs/database/gsm")

    if not os.path.exists(apainfo):
        print(f"  [跳过] APAinfo 不存在: {gse}")
        return False

    os.makedirs(outdir, exist_ok=True)

    # 读取所有 cell 数据
    cells = []
    with open(apainfo, newline='') as f:
        for row in csv.DictReader(f):
            cells.append(row)

    if not cells:
        print(f"  [跳过] APAinfo 为空: {gse}")
        return False

    # ─── 1. GSM Summary ───
    gsm_data = defaultdict(lambda: {
        "cells": 0, "disease": set(), "tissue": set(),
        "celltypes_child": set(), "celltypes_parent": set(),
        "ncount_list": [], "nfeature_list": [],
        "pdui_list": [], "mean_exp_list": []
    })

    for row in cells:
        gsm = row["orig.ident"]
        d = gsm_data[gsm]
        d["cells"] += 1
        d["disease"].add(row.get("Disease", ""))
        d["tissue"].add(row.get("Tissue", ""))
        d["celltypes_child"].add(row.get("celltype_child", ""))
        d["celltypes_parent"].add(row.get("celltype_parent", ""))
        try: d["ncount_list"].append(float(row["nCount_RNA"]))
        except: pass
        try: d["nfeature_list"].append(float(row["nFeature_RNA"]))
        except: pass
        try: d["pdui_list"].append(float(row["PDUI"]))
        except: pass
        try: d["mean_exp_list"].append(float(row["mean_exp"]))
        except: pass

    summary_file = os.path.join(outdir, f"{gse}_gsm_summary.csv")
    with open(summary_file, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(["study_id", "gsm_id", "n_cells", "n_celltypes_child", "n_celltypes_parent",
                     "disease", "tissue",
                     "median_ncount", "median_nfeature", "median_pdui", "median_mean_exp"])
        for gsm in sorted(gsm_data):
            d = gsm_data[gsm]
            w.writerow([
                gse, gsm, d["cells"],
                len(d["celltypes_child"]), len(d["celltypes_parent"]),
                ";".join(sorted(d["disease"])), ";".join(sorted(d["tissue"])),
                f"{statistics.median(d['ncount_list']):.1f}" if d["ncount_list"] else "",
                f"{statistics.median(d['nfeature_list']):.1f}" if d["nfeature_list"] else "",
                f"{statistics.median(d['pdui_list']):.4f}" if d["pdui_list"] else "",
                f"{statistics.median(d['mean_exp_list']):.4f}" if d["mean_exp_list"] else "",
            ])

    # ─── 2. Cell Type Composition ───
    comp = defaultdict(lambda: defaultdict(int))  # gsm -> celltype -> count
    for row in cells:
        comp[row["orig.ident"]][row.get("celltype_child", "")] += 1

    comp_file = os.path.join(outdir, f"{gse}_gsm_celltype_composition.csv")
    with open(comp_file, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(["study_id", "gsm_id", "celltype", "granularity", "n_cells", "proportion"])
        for gsm in sorted(comp):
            total = sum(comp[gsm].values())
            for ct in sorted(comp[gsm]):
                n = comp[gsm][ct]
                w.writerow([gse, gsm, ct, "child", n, f"{n/total:.4f}"])

    # parent 粒度
    comp_parent = defaultdict(lambda: defaultdict(int))
    for row in cells:
        comp_parent[row["orig.ident"]][row.get("celltype_parent", "")] += 1

    with open(comp_file, 'a', newline='') as f:
        w = csv.writer(f)
        for gsm in sorted(comp_parent):
            total = sum(comp_parent[gsm].values())
            for ct in sorted(comp_parent[gsm]):
                n = comp_parent[gsm][ct]
                w.writerow([gse, gsm, ct, "parent", n, f"{n/total:.4f}"])

    # ─── 3. PDUI Stats per GSM × CellType ───
    pdui_data = defaultdict(lambda: defaultdict(list))  # (gsm, ct) -> [pdui values]
    for row in cells:
        try:
            pdui = float(row["PDUI"])
            gsm = row["orig.ident"]
            ct = row.get("celltype_child", "")
            pdui_data[gsm][ct].append(pdui)
        except:
            pass

    pdui_file = os.path.join(outdir, f"{gse}_gsm_pdui_stats.csv")
    with open(pdui_file, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(["study_id", "gsm_id", "celltype", "n_cells",
                     "pdui_mean", "pdui_median", "pdui_sd", "pdui_q25", "pdui_q75"])
        for gsm in sorted(pdui_data):
            for ct in sorted(pdui_data[gsm]):
                vals = pdui_data[gsm][ct]
                if len(vals) < 2:
                    continue
                vals_sorted = sorted(vals)
                q25_idx = len(vals_sorted) // 4
                q75_idx = 3 * len(vals_sorted) // 4
                w.writerow([
                    gse, gsm, ct, len(vals),
                    f"{statistics.mean(vals):.4f}",
                    f"{statistics.median(vals):.4f}",
                    f"{statistics.stdev(vals):.4f}",
                    f"{vals_sorted[q25_idx]:.4f}",
                    f"{vals_sorted[q75_idx]:.4f}",
                ])

    # ─── 4. QC Stats per GSM × CellType ───
    qc_data = defaultdict(lambda: defaultdict(lambda: {"ncount": [], "nfeature": []}))
    for row in cells:
        gsm = row["orig.ident"]
        ct = row.get("celltype_child", "")
        try: qc_data[gsm][ct]["ncount"].append(float(row["nCount_RNA"]))
        except: pass
        try: qc_data[gsm][ct]["nfeature"].append(float(row["nFeature_RNA"]))
        except: pass

    qc_file = os.path.join(outdir, f"{gse}_gsm_qc_stats.csv")
    with open(qc_file, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(["study_id", "gsm_id", "celltype", "n_cells",
                     "median_ncount", "median_nfeature"])
        for gsm in sorted(qc_data):
            for ct in sorted(qc_data[gsm]):
                d = qc_data[gsm][ct]
                n = len(d["ncount"])
                if n == 0: continue
                w.writerow([
                    gse, gsm, ct, n,
                    f"{statistics.median(d['ncount']):.0f}",
                    f"{statistics.median(d['nfeature']):.0f}",
                ])

    n_gsm = len(gsm_data)
    print(f"  {gse}: {n_gsm} GSM, {len(cells)} cells → {outdir}")
    return True


def main():
    parser = argparse.ArgumentParser(description="生成 GSM 级别汇总数据")
    parser.add_argument("--gse", help="单个 GSE ID")
    parser.add_argument("-l", "--list", help="GSE 列表文件")
    args = parser.parse_args()

    t_start = time.time()
    start_time = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    print("=" * 50)
    print("生成 GSM 级别汇总数据")
    print(f"开始时间: {start_time}")
    print("=" * 50)
    print()

    gse_list = []
    if args.list:
        with open(args.list) as f:
            gse_list = [l.strip() for l in f if l.strip().startswith("GSE")]
    elif args.gse:
        gse_list = [args.gse]
    else:
        print("错误: 必须指定 --gse 或 -l")
        sys.exit(1)

    success = 0
    fail = 0
    for gse in gse_list:
        if process_one_gse(gse):
            success += 1
        else:
            fail += 1

    elapsed = time.time() - t_start
    end_time = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print()
    print("=" * 50)
    print(f"完成: 成功={success} 跳过={fail}")
    print(f"开始时间: {start_time}")
    print(f"结束时间: {end_time}")
    print(f"耗时: {int(elapsed)}s")
    print("=" * 50)


if __name__ == "__main__":
    main()
