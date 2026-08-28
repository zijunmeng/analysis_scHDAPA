# scHDAPA 全流程执行指南

## 总览

每个数据集的处理分为四个阶段：

```
阶段一: 细胞注释 + 前端数据 (R 环境)
  04_run_full_pipeline.sh → 00 → 01 → 02 → 03

阶段二: BAM → BigWig (samtools 环境)
  bam_to_bigwig_v6.py

阶段三: GSM 级别导出 (R 环境)
  gsm_analysis/02_run_gsm_apa_exports.sh

阶段四: RBP/miRNA Track (samtools + R 环境)
  mechanism_tracks/00_run_mechanism_pipeline_v3.sh

阶段二、三、四互不依赖，都只依赖阶段一，可以同时跑。
```

---

## 阶段依赖检查

### 自动检查机制

阶段二、三、四的批量脚本已内置**阶段一完成状态自动检查**：

- **检查标志文件**: `analysis/<GSE>/outputs/database/<GSE>_APAinfo.csv`
- **行为**: 只处理阶段一已完成的数据集，跳过未完成的
- **输出**: 显示跳过和实际处理的数据集列表

### 示例输出

```
⚠️  以下数据集阶段一未完成，跳过阶段二处理:
   - GSE181294
   - GSE210679
   - GSE240922

✅ 阶段一完成的数据集: 10 个
```

### 手动检查阶段一状态

```bash
# 检查单个数据集
ls /s1/SHARE/03_scHDAPA/analysis/GSE106543/outputs/database/GSE106543_APAinfo.csv

# 批量检查列表文件
python3 << 'EOF'
import os

LIST_FILE = "/s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas32_apa_data_s2.txt"
ANALYSIS = "/s1/SHARE/03_scHDAPA/analysis"

with open(LIST_FILE) as f:
    gse_list = [l.strip() for l in f if l.strip().startswith("GSE")]

ok = []; fail = []
for gse in gse_list:
    if os.path.exists(f"{ANALYSIS}/{gse}/outputs/database/{gse}_APAinfo.csv"):
        ok.append(gse)
    else:
        fail.append(gse)

print(f"阶段一完成: {len(ok)}/{len(gse_list)}")
if fail:
    print(f"未完成: {', '.join(fail)}")
EOF
```

---

## 阶段一: 细胞注释 + 前端数据

### R 环境配置

阶段一的 RNA 和 APA 步骤需要 `Rscript`。脚本通过以下优先级自动定位：

1. **环境变量 `RSCRIPT`**（最高优先级）
2. **当前 `PATH` 中的 `Rscript`**（自动检测）

推荐配置方式：

```bash
# 方式 1：激活 conda 环境后直接运行（推荐）
conda activate r442

# 方式 2：通过环境变量指定（适合 nohup 后台运行）
export RSCRIPT=~/anaconda3/envs/r442/bin/Rscript

# 方式 3：单次运行时指定
RSCRIPT=/path/to/Rscript bash /s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh -g GSE106543
```

### 单个数据集 (全流程一键运行)

```bash
# 从零开始 (含数据转移)
RSCRIPT=~/anaconda3/envs/r442/bin/Rscript \
    bash /s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh -g GSE106543

# 数据已转移，只跑分析
RSCRIPT=~/anaconda3/envs/r442/bin/Rscript \
    bash /s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh -g GSE106543 --skip-transfer

# RNA 已完成，只补跑 APA
RSCRIPT=~/anaconda3/envs/r442/bin/Rscript \
    bash /s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh -g GSE106543 --skip-transfer --skip-rna
```

### 内部步骤

| Step | 脚本 | 功能 | 环境 |
|------|------|------|------|
| 00 | `00_init_gse_directory.sh` | 创建目录结构 | bash |
| 01 | `01_h5_transfer.sh` | 从 NAS 同步 h5/rda 数据 | bash |
| 02 | `02_run_rna_pipeline.sh` | RNA: QC → 去双细胞 → 去环境RNA → 聚类 → LLM注释 | R |
| 03 | `03_run_apa_pipeline.sh` | APA: 合并 → movAPA → 可视化 → CSV导出 | R |

### 批量运行

后台运行时需通过 `env RSCRIPT=...` 指定 Rscript 路径（nohup 不会继承 conda 环境）：

```bash
# apa_data_s3 数据集 (默认源路径)
nohup env RSCRIPT=~/anaconda3/envs/r442/bin/Rscript \
    bash /s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s3.txt \
    > /s1/SHARE/03_scHDAPA/scripts/logs/full_pipeline_nas23_s3_batch.log 2>&1 &

# apa_data_s2 数据集 (需指定 -s 源路径)
nohup env RSCRIPT=~/anaconda3/envs/r442/bin/Rscript \
    bash /s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s2.txt \
    -s /nas23/lab/Mingki/apa_data_s2 \
    > /s1/SHARE/03_scHDAPA/scripts/logs/full_pipeline_nas23_s2_batch.log 2>&1 &

# apa_data_s97 数据集 (需指定 -s 源路径)
nohup env RSCRIPT=~/anaconda3/envs/r442/bin/Rscript \
    bash /s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s97.txt \
    -s /nas23/lab/Mingki/apa_data_s97 \
    > /s1/SHARE/03_scHDAPA/scripts/logs/full_pipeline_nas23_s97_batch.log 2>&1 &

# apa_data_s972 数据集
nohup env RSCRIPT=~/anaconda3/envs/r442/bin/Rscript \
    bash /s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s972.txt \
    -s /nas23/lab/Mingki/apa_data_s972 \
    > /s1/SHARE/03_scHDAPA/scripts/logs/full_pipeline_nas23_s972_batch.log 2>&1 &

# apa_data_s98 数据集
nohup env RSCRIPT=~/anaconda3/envs/r442/bin/Rscript \
    bash /s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s98.txt \
    -s /nas23/lab/Mingki/apa_data_s98 \
    > /s1/SHARE/03_scHDAPA/scripts/logs/full_pipeline_nas23_s98_batch.log 2>&1 &

# apa_data_s982 数据集
nohup env RSCRIPT=~/anaconda3/envs/r442/bin/Rscript \
    bash /s1/SHARE/03_scHDAPA/scripts/04_run_full_pipeline.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s982.txt \
    -s /nas23/lab/Mingki/apa_data_s982 \
    > /s1/SHARE/03_scHDAPA/scripts/logs/full_pipeline_nas23_s982_batch.log 2>&1 &

# 实时查看进度
tail -f /s1/SHARE/03_scHDAPA/scripts/logs/full_pipeline_s97_batch.log
```

> **注意**: `~/anaconda3/envs/r442/bin/Rscript` 是示例路径，请根据当前服务器的实际 Rscript 位置替换（用 `which Rscript` 查看）。

### 阶段一产出

| 文件 | 路径 | 用途 |
|------|------|------|
| Seurat 对象 | `outputs/rna/seu_annotated_AI_*.qs` | 细胞注释结果 |
| APAinfo.csv | `outputs/database/*_APAinfo.csv` | 阶段二的输入 (barcode→celltype 映射) |
| 前端 CSV | `outputs/database/*.csv` | 网站热图/散点图/富集分析等 |
| 图片 | `figures/apa/*.pdf` | 可视化 |

---

## 阶段二: BAM → BigWig

**前置条件**: 阶段一已完成 (APAinfo.csv 已生成)

> **自动检查**: 批量运行时脚本会自动检查阶段一完成状态，跳过未完成阶段一的数据集。

### 单个数据集

```bash
conda activate samtools

# 默认 BAM 源路径 (apa_data_s3)
python3 /s1/SHARE/03_scHDAPA/scripts/bam_to_bigwig/bam_to_bigwig_v6.py \
    --gse GSE106543 \
    --parallel 10 \
    --parallel-bw 8 \
    --threads 4 \
    --cache-dir /s2/mengzijun/01_project/12_tmp_bam_cache

# 指定 BAM 源路径 (apa_data_s2)
python3 /s1/SHARE/03_scHDAPA/scripts/bam_to_bigwig/bam_to_bigwig_v6.py \
    --gse GSE128066 \
    --bam-src /nas23/lab/Mingki/apa_data_s2 \
    --parallel 10 \
    --parallel-bw 8 \
    --threads 4 \
    --cache-dir /s2/mengzijun/01_project/12_tmp_bam_cache
```

### 批量运行 (单台服务器)

> **重要**: 
> 1. `--bam-src` 必须与数据集的实际 BAM 存储路径匹配，否则会因找不到 BAM 目录而全部失败。
> 2. **脚本会自动检查阶段一完成状态**，只处理阶段一已完成的数据集，跳过未完成的。

```bash
conda activate samtools

# nas23 apa_data_s3 数据集 (默认 BAM 源路径，可省略 --bam-src)
nohup bash /s1/SHARE/03_scHDAPA/scripts/bam_to_bigwig/batch_bam_to_bigwig.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s3.txt \
    -c 3 \
    --parallel 10 \
    --parallel-bw 8 \
    --threads 4 \
    --cache-dir /s2/mengzijun/01_project/12_tmp_bam_cache \
    --skip-existing \
    > /s1/SHARE/03_scHDAPA/scripts/logs/batch_bam_to_bigwig_s3.log 2>&1 &

# nas23 apa_data_s2 数据集 (需指定 --bam-src)
nohup bash /s1/SHARE/03_scHDAPA/scripts/bam_to_bigwig/batch_bam_to_bigwig.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s2.txt \
    --bam-src /nas23/lab/Mingki/apa_data_s2 \
    -c 3 \
    --parallel 10 --parallel-bw 8 --threads 4 \
    --cache-dir /s2/mengzijun/01_project/12_tmp_bam_cache \
    --skip-existing \
    > /s1/SHARE/03_scHDAPA/scripts/logs/batch_bam_to_bigwig_s2.log 2>&1 &

# nas23 apa_data_s97 数据集
nohup bash /s1/SHARE/03_scHDAPA/scripts/bam_to_bigwig/batch_bam_to_bigwig.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s97.txt \
    --bam-src /nas23/lab/Mingki/apa_data_s97 \
    -c 3 \
    --parallel 10 --parallel-bw 8 --threads 4 \
    --cache-dir /s2/mengzijun/01_project/12_tmp_bam_cache \
    --skip-existing \
    > /s1/SHARE/03_scHDAPA/scripts/logs/batch_bam_to_bigwig_s97.log 2>&1 &

# nas32 apa_data_s2 数据集
nohup bash /s1/SHARE/03_scHDAPA/scripts/bam_to_bigwig/batch_bam_to_bigwig.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas32_apa_data_s2.txt \
    --bam-src /nas32/lab/Mingki/apadata/apa_data_s2 \
    -c 3 \
    --parallel 10 --parallel-bw 8 --threads 4 \
    --cache-dir /s2/mengzijun/01_project/12_tmp_bam_cache \
    --skip-existing \
    > /s1/SHARE/03_scHDAPA/scripts/logs/batch_bam_to_bigwig_nas32_s2.log 2>&1 &

# 实时查看进度
tail -f /s1/SHARE/03_scHDAPA/scripts/logs/batch_bam_to_bigwig_s2.log
```

### 多台服务器并行

```bash
# 分割列表
split -n l/3 gse_all.txt gse_part_

# 每台服务器各跑一份
# 服务器 1
nohup bash batch_bam_to_bigwig.sh -l gse_part_aa -c 3 --skip-existing > batch_s1.log 2>&1 &
# 服务器 2
nohup bash batch_bam_to_bigwig.sh -l gse_part_ab -c 3 --skip-existing > batch_s2.log 2>&1 &
# 服务器 3
nohup bash batch_bam_to_bigwig.sh -l gse_part_ac -c 3 --skip-existing > batch_s3.log 2>&1 &
```

### 参数说明

| 参数 | 说明 | 推荐值 |
|------|------|--------|
| `--parallel` | Step2: 同一 GSM 并行提取的 cell type 数 | 8-10 |
| `--parallel-bw` | Step3: 并行 merge+sort+bamCoverage 数 | 5-8 |
| `--threads` | 每个 sort/bamCoverage 的线程数 | 4 |
| `-c` (batch) | 同时处理的数据集数 | 2-3 |
| `--cache-dir` | 本地缓存目录 (避免反复读 NAS) | 本地磁盘路径 |

### 资源规划 (64 核机器)

| 场景 | 参数 | 峰值核数 |
|------|------|---------|
| 单数据集全速 | `--parallel 10 --parallel-bw 8 --threads 4` | ~42 核 |
| 2 数据集并行 | `-c 2 --parallel 8 --parallel-bw 5 --threads 4` | ~50 核 |
| 3 数据集并行 | `-c 3 --parallel 6 --parallel-bw 4 --threads 3` | ~48 核 |

### 阶段二产出

```
analysis/<GSE>/outputs/apa/coverage_bw/
├── child/          # 细粒度: GSE_Condition_CellType.bw
├── parent/         # 粗粒度: GSE_Condition_ParentType.bw
├── barcode_lists/  # barcode 列表 (中间文件)
└── slug_map.json   # slug ↔ 原始名映射 (前端用)
```

---

## 阶段三: GSM 级别导出

**前置条件**: 阶段一已完成 (Seurat 对象 + APAinfo.csv + APA 对象)

> **自动检查**: 批量运行时脚本会自动检查阶段一完成状态，跳过未完成阶段一的数据集。

为 Experiment 页面生成 GSM 级别的 Deep Research 图数据（单分组模式）。

### 产出 (每个 GSM 14 个 CSV)

celltype_composition, qc_summary, pdui_stats, rna_dotplot, pac_stats,
pas_distribution, gpi_distribution, pas_heatmap, celltype_correlation,
apa_glm, go_enrichment, rbp_expression, sequence_profile, sequence_logo

### 单个数据集

```bash
bash /s1/SHARE/03_scHDAPA/scripts/gsm_analysis/02_run_gsm_apa_exports.sh -g GSE130888

# 只处理指定 GSM
bash /s1/SHARE/03_scHDAPA/scripts/gsm_analysis/02_run_gsm_apa_exports.sh -g GSE130888 --gsm GSM3755687
```

### 批量运行

```bash
nohup bash /s1/SHARE/03_scHDAPA/scripts/gsm_analysis/02_run_gsm_apa_exports.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s3.txt \
    > /s1/SHARE/03_scHDAPA/scripts/logs/gsm_exports_nas23_s3.log 2>&1 &
```

### 阶段三产出

```
analysis/<GSE>/outputs/database/gsm/
├── GSM3755687/
│   ├── GSM3755687_celltype_composition.csv
│   ├── GSM3755687_pac_stats.csv
│   ├── GSM3755687_pas_distribution.csv
│   ├── GSM3755687_gpi_distribution.csv
│   ├── GSM3755687_pas_heatmap.csv
│   ├── GSM3755687_apa_glm.csv
│   ├── GSM3755687_celltype_correlation.csv
│   ├── GSM3755687_go_enrichment.csv
│   ├── GSM3755687_rbp_expression.csv
│   ├── GSM3755687_rna_dotplot.csv
│   ├── GSM3755687_sequence_profile.csv
│   ├── GSM3755687_sequence_logo.csv
│   ├── GSM3755687_pdui_stats.csv
│   └── GSM3755687_qc_summary.csv
├── GSM3755688/
│   └── ...
```

### 时间估算

| 规模 | 耗时 |
|------|------|
| 单个 GSM | ~12 分钟 |
| 单个数据集 (13 GSM) | ~1.5 小时 |

---

## 阶段四: RBP/miRNA Track

**前置条件**: 阶段一已完成 (APA PD 对象)

> **自动检查**: 批量运行时脚本会自动检查阶段一完成状态，跳过未完成阶段一的数据集。

预测 RBP 结合位点和 miRNA 靶点，生成 IGV.js 可加载的 BED+tabix track。

### 流程

```
APA PD 对象 → 提取 P/D 3'UTR → bedtools getfasta
  → FIMO 扫描 RBP motif (并行)  ─┐
  → miRanda 预测 miRNA (并行)   ─┤→ R 注释基因 → BED + tabix
```

### 单个数据集

```bash
conda activate samtools

bash /s1/SHARE/03_scHDAPA/scripts/mechanism_tracks/00_run_mechanism_pipeline_v3.sh \
    -g GSE106543 -j 10
```

### 批量运行

```bash
conda activate samtools

# 3 个数据集并发，每个内部 FIMO+miRanda 并行 10
nohup bash /s1/SHARE/03_scHDAPA/scripts/mechanism_tracks/00_run_mechanism_pipeline_v3.sh \
    -l /s1/SHARE/03_scHDAPA/scripts/gse_id_dir/gse_list_nas23_apa_data_s3.txt \
    -c 3 -j 10 --skip-existing \
    > /s1/SHARE/03_scHDAPA/scripts/logs/mechanism_nas23_s3_batch.log 2>&1 &
```

### 参数说明

| 参数 | 说明 | 推荐值 |
|------|------|--------|
| `-j, --jobs` | FIMO/miRanda 并行进程数 | 10 |
| `-c, --concurrent` | 同时处理的数据集数 | 3 |
| `--skip-existing` | 跳过已有结果 | 推荐 |

### 阶段四产出

```
analysis/<GSE>/outputs/apa/mechanism/
├── rbp_binding_sites.bed.gz      # RBP 结合位点 (IGV.js track)
├── rbp_binding_sites.bed.gz.tbi  # tabix 索引
├── mirna_targets.bed.gz          # miRNA 靶点 (IGV.js track)
├── mirna_targets.bed.gz.tbi      # tabix 索引
├── gene_rbp_mirna_summary.csv    # 基因级别 RBP/miRNA 汇总
├── {GSE}_rbp_filtered.txt        # RBP 注释结果
├── {GSE}_mirna_targets.csv       # miRNA 注释结果
└── {GSE}_3utr_pd.fa              # 3'UTR 序列 (中间文件)
```

### 导出到前端数据库

```bash
# 单个数据集
bash /s1/SHARE/03_scHDAPA/scripts/mechanism_tracks/02_export_to_db.sh -g GSE106543

# 批量
bash /s1/SHARE/03_scHDAPA/scripts/mechanism_tracks/02_export_to_db.sh -l gse_list.txt
```

### 时间估算

| 规模 | 耗时 |
|------|------|
| 单个数据集 | ~28 分钟 |
| 批量 (-c 3) | ~28min × N/3 |

---

## 导出到前端数据库

阶段一~四完成后，将结果导出到前端数据库目录：

```bash
DB_ROOT="/s1/SHARE/mengzijun/01_project/20_scapadb-project/data_warehouse/raw_csv/summary"

# 1. 导出前端 CSV (阶段一产出)
python3 -c "
import os, shutil, glob
for d in sorted(os.listdir('/s1/SHARE/03_scHDAPA/analysis')):
    if not d.startswith('GSE'): continue
    src = f'/s1/SHARE/03_scHDAPA/analysis/{d}/outputs/database'
    csvs = glob.glob(f'{src}/{d}_*.csv')
    if len(csvs) < 5: continue
    dst = f'${DB_ROOT}/{d}'
    os.makedirs(dst, exist_ok=True)
    for f in csvs + glob.glob(f'{src}/{d}_*.pdf'):
        shutil.copy2(f, dst)
"

# 2. 导出 BigWig (阶段二产出)
bash /s1/SHARE/03_scHDAPA/scripts/bam_to_bigwig/export_bw_to_db.sh -l gse_list.txt

# 3. 导出 RBP/miRNA track (阶段四产出)
bash /s1/SHARE/03_scHDAPA/scripts/mechanism_tracks/02_export_to_db.sh -l gse_list.txt
```

---

## 时间估算 (290 个数据集)

| 阶段 | 单数据集 | 3 并发 × 3 台服务器 |
|------|---------|-------------------|
| 阶段一 (RNA+APA) | ~1-3h | ~2-3 周 |
| 阶段二 (BAM→BigWig) | ~2-6h | ~10 天 |
| 阶段三 (GSM导出) | ~1.5h | ~5 天 |
| 阶段四 (RBP/miRNA) | ~28min | ~2 天 |

阶段二、三、四可以在阶段一完成后同时启动，流水线执行。


---

## 查看分析进度

### 查看某个列表文件的四阶段完成情况

```bash
python3 << 'EOF'
import os, glob

# ← 修改这里的文件路径
LIST_FILE = "scripts/gse_id_dir/gse_list_nas23_apa_data_s97.txt"

with open(LIST_FILE) as f:
    gse_list = [l.strip() for l in f if l.strip().startswith("GSE")]

analysis = "/s1/SHARE/03_scHDAPA/analysis"
s1_ok = s2_ok = s3_ok = s4_ok = 0
s1_fail = []

for gse in gse_list:
    if os.path.exists(f"{analysis}/{gse}/outputs/database/{gse}_APAinfo.csv"): s1_ok += 1
    else: s1_fail.append(gse)
    if glob.glob(f"{analysis}/{gse}/outputs/apa/coverage_bw/child/*.bw"): s2_ok += 1
    gsm_dirs = glob.glob(f"{analysis}/{gse}/outputs/database/gsm/GSM*/")
    if sum(1 for d in gsm_dirs if len(glob.glob(d + "*.csv")) >= 10) > 0: s3_ok += 1
    rbp = os.path.exists(f"{analysis}/{gse}/outputs/apa/mechanism/rbp_binding_sites.bed.gz")
    mirna = os.path.exists(f"{analysis}/{gse}/outputs/apa/mechanism/mirna_targets.bed.gz")
    empty = os.path.exists(f"{analysis}/{gse}/outputs/apa/mechanism/.empty_mechanism_result")
    if (rbp and mirna) or empty: s4_ok += 1

total = len(gse_list)
print(f"列表: {LIST_FILE} ({total} 个数据集)")
print(f"阶段一 (细胞注释+CSV): {s1_ok}/{total}")
print(f"阶段二 (BAM→BigWig):   {s2_ok}/{total}")
print(f"阶段三 (GSM导出):      {s3_ok}/{total}")
print(f"阶段四 (RBP/miRNA):    {s4_ok}/{total}")
if s1_fail:
    print(f"\n阶段一未完成: {', '.join(s1_fail)}")
EOF
```

### 查看所有列表文件的汇总进度

```bash
python3 << 'EOF'
import os, glob

analysis = "/s1/SHARE/03_scHDAPA/analysis"
gse_dir = "scripts/gse_id_dir"

files = sorted([f for f in os.listdir(gse_dir) if f.startswith("gse_list_nas") and f.endswith(".txt")])

print(f"{'列表文件':50s} {'总数':5s} {'S1':5s} {'S2':5s} {'S3':5s} {'S4':5s}")
print("-" * 75)

for fname in files:
    with open(os.path.join(gse_dir, fname)) as f:
        gse_list = [l.strip() for l in f if l.strip().startswith("GSE")]
    total = len(gse_list)
    s1 = s2 = s3 = s4 = 0
    for gse in gse_list:
        if os.path.exists(f"{analysis}/{gse}/outputs/database/{gse}_APAinfo.csv"): s1 += 1
        if glob.glob(f"{analysis}/{gse}/outputs/apa/coverage_bw/child/*.bw"): s2 += 1
        gsm_dirs = glob.glob(f"{analysis}/{gse}/outputs/database/gsm/GSM*/")
        if sum(1 for d in gsm_dirs if len(glob.glob(d + "*.csv")) >= 10) > 0: s3 += 1
        rbp = os.path.exists(f"{analysis}/{gse}/outputs/apa/mechanism/rbp_binding_sites.bed.gz")
        mirna = os.path.exists(f"{analysis}/{gse}/outputs/apa/mechanism/mirna_targets.bed.gz")
        empty = os.path.exists(f"{analysis}/{gse}/outputs/apa/mechanism/.empty_mechanism_result")
        if (rbp and mirna) or empty: s4 += 1
    print(f"{fname:50s} {total:5d} {s1:5d} {s2:5d} {s3:5d} {s4:5d}")
EOF
```

### 查看阶段一批量运行的实时进度

```bash
# 替换 log 文件路径
python3 -c "
import re
LOG = 'scripts/logs/full_pipeline_nas23_s97_batch.log'  # ← 修改这里
with open(LOG) as f:
    text = f.read()
datasets = re.findall(r'\[(\d+)/\d+\] (GSE\d+)', text)
completed = text.count('Full Pipeline Completed:')
failed = text.count('失败，继续')
last = datasets[-1] if datasets else ('?','?')
print(f'已开始: {last[0]}/{len(datasets)} | 已完成: {completed} | 失败: {failed} | 当前: {last[1]}')
"
```
