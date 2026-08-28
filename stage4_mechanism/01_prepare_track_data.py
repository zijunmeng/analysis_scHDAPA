#!/usr/bin/env python3
"""
将 RBP 结合位点和 miRNA 靶点数据转换为前端 track 所需格式。

产出:
  1. RBP 结合位点 BED (tabix 索引) → IGV.js annotation track
  2. miRNA 靶点 BED (tabix 索引) → IGV.js annotation track
  3. RBP/miRNA 丢失/获得汇总表 (per gene) → 前端表格

用法:
  python 01_prepare_track_data.py --outdir /path/to/output

依赖: bgzip, tabix (htslib)
"""

import argparse
import csv
import os
import subprocess
import sys
import time
from datetime import datetime

# ─── 默认路径 ───

RBP_FILE = "/s1/SHARE/03_scHDAPA/refs/rna/rbp_analysis/RBP_binding_sites_summary_filtered.txt"
MIRNA_FILE = "/s1/SHARE/03_scHDAPA/refs/rna/mirna_analysis/miRNA.mRNA.predict/human_miRNA/miRNA_results_annotated.csv"
DEFAULT_OUTDIR = "/s1/SHARE/03_scHDAPA/refs/rna/mechanism_tracks"


def process_rbp(rbp_file, outdir):
    """RBP 结合位点 → sorted BED → bgzip + tabix"""
    print(">>> 处理 RBP 结合位点...")

    bed_file = os.path.join(outdir, "rbp_binding_sites.bed")
    rows = []

    with open(rbp_file, newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            chrom = row["chr"]
            start = row["start"]
            end = row["end"]
            strand = row["strand"]
            gene = row["gene_symbol"] or "."
            rbp = row["RBP"].split("_")[0]  # 去掉 motif ID 后缀, e.g. AGO2_414 → AGO2
            score = row["score"]
            qval = row["q_value"]

            # BED name: RBP|gene
            name = f"{rbp}|{gene}"
            rows.append((chrom, int(start), int(end), name, score, strand))

    # 排序: chr → start → end
    rows.sort(key=lambda x: (x[0], x[1], x[2]))

    with open(bed_file, 'w') as out:
        for r in rows:
            out.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\n")

    n = len(rows)
    print(f"  写入 {n} 行 → {bed_file}")

    # bgzip + tabix
    _bgzip_tabix(bed_file)
    return n


def process_mirna(mirna_file, outdir):
    """miRNA 靶点 → sorted BED → bgzip + tabix"""
    print(">>> 处理 miRNA 靶点...")

    bed_file = os.path.join(outdir, "mirna_targets.bed")
    rows = []

    with open(mirna_file, newline='') as f:
        reader = csv.DictReader(f)
        for row in reader:
            chrom = row.get("Chr", "")
            if not chrom or not chrom.startswith("chr"):
                continue
            start = row["Target_Start"]
            end = row["Target_End"]
            strand = row.get("Strand", ".")
            gene = row.get("Gene_Symbol", ".") or "."
            mirna = row["miRNA"]
            score = row["Score"]

            # 直接使用 target 区域坐标 (避免偏移计算导致的坐标错误)
            abs_start = int(start)
            abs_end = int(end)

            name = f"{mirna}|{gene}"
            rows.append((chrom, abs_start, abs_end, name, score, strand))

    # 去重 + 排序
    rows = sorted(set(rows), key=lambda x: (x[0], x[1], x[2]))

    with open(bed_file, 'w') as out:
        for r in rows:
            out.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\n")

    n = len(rows)
    print(f"  写入 {n} 行 → {bed_file}")

    _bgzip_tabix(bed_file)
    return n


def build_gene_summary(rbp_file, mirna_file, outdir):
    """
    构建 per-gene 的 RBP/miRNA 汇总表。
    前端用: 用户搜索一个基因 → 显示该基因 3'UTR 上有哪些 RBP 和 miRNA。
    """
    print(">>> 构建 gene-level 汇总表...")

    from collections import defaultdict

    # gene → {rbps: set, mirnas: set, rbp_sites: int, mirna_sites: int}
    gene_data = defaultdict(lambda: {
        "rbps": set(), "mirnas": set(),
        "rbp_sites": 0, "mirna_sites": 0
    })

    # RBP
    with open(rbp_file, newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            gene = row["gene_symbol"]
            if not gene or gene == "NA":
                continue
            rbp = row["RBP"].split("_")[0]
            gene_data[gene]["rbps"].add(rbp)
            gene_data[gene]["rbp_sites"] += 1

    # miRNA
    with open(mirna_file, newline='') as f:
        reader = csv.DictReader(f)
        for row in reader:
            gene = row.get("Gene_Symbol", "")
            if not gene or gene == "NA":
                continue
            # 处理多基因 (分号分隔)
            for g in gene.split(";"):
                g = g.strip()
                if g:
                    mirna = row["miRNA"]
                    gene_data[g]["mirnas"].add(mirna)
                    gene_data[g]["mirna_sites"] += 1

    # 写出 CSV
    out_file = os.path.join(outdir, "gene_rbp_mirna_summary.csv")
    with open(out_file, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow([
            "gene", "n_rbp", "n_mirna", "rbp_sites", "mirna_sites",
            "rbp_list", "mirna_list"
        ])
        for gene in sorted(gene_data.keys()):
            d = gene_data[gene]
            writer.writerow([
                gene,
                len(d["rbps"]),
                len(d["mirnas"]),
                d["rbp_sites"],
                d["mirna_sites"],
                ";".join(sorted(d["rbps"])),
                ";".join(sorted(d["mirnas"])),
            ])

    n = len(gene_data)
    print(f"  {n} 个基因 → {out_file}")
    return n


def _bgzip_tabix(bed_file):
    """bgzip 压缩 + tabix 索引"""
    gz_file = bed_file + ".gz"

    # bgzip
    subprocess.run(["bgzip", "-f", bed_file], check=True)
    print(f"  bgzip → {gz_file}")

    # tabix
    subprocess.run(["tabix", "-p", "bed", gz_file], check=True)
    print(f"  tabix → {gz_file}.tbi")


def main():
    parser = argparse.ArgumentParser(description="准备 RBP/miRNA track 数据")
    parser.add_argument("--rbp-file", default=RBP_FILE)
    parser.add_argument("--mirna-file", default=MIRNA_FILE)
    parser.add_argument("--outdir", default=DEFAULT_OUTDIR)
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    t_start = time.time()
    start_time = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    print("=" * 50)
    print("准备 RBP/miRNA Track 数据")
    print("=" * 50)
    print(f"开始时间:    {start_time}")
    print(f"RBP 输入:    {args.rbp_file}")
    print(f"miRNA 输入:  {args.mirna_file}")
    print(f"输出目录:    {args.outdir}")
    print()

    n_rbp = process_rbp(args.rbp_file, args.outdir)
    print()
    n_mirna = process_mirna(args.mirna_file, args.outdir)
    print()
    n_genes = build_gene_summary(args.rbp_file, args.mirna_file, args.outdir)

    total_elapsed = time.time() - t_start
    end_time = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    h, rem = divmod(int(total_elapsed), 3600)
    m, s = divmod(rem, 60)

    print()
    print("=" * 50)
    print("完成")
    print("=" * 50)
    print(f"开始时间:      {start_time}")
    print(f"结束时间:      {end_time}")
    print(f"运行时长:      {h}h {m}m {s}s")
    print(f"RBP 结合位点:  {n_rbp} 条 → rbp_binding_sites.bed.gz (+.tbi)")
    print(f"miRNA 靶点:    {n_mirna} 条 → mirna_targets.bed.gz (+.tbi)")
    print(f"基因汇总表:    {n_genes} 个基因 → gene_rbp_mirna_summary.csv")


if __name__ == "__main__":
    main()
