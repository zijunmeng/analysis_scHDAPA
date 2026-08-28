# RBP/miRNA Mechanism Track 数据准备

将 RBP 结合位点和 miRNA 靶点预测结果转换为前端 IGV.js 可加载的 track 格式。

## 数据来源

- RBP: `refs/rna/rbp_analysis/RBP_binding_sites_summary_filtered.txt` (FIMO + ATtRACT)
- miRNA: `refs/rna/mirna_analysis/miRNA.mRNA.predict/human_miRNA/miRNA_results_annotated.csv` (miRanda)

这些数据基于基因组序列预测，**全局通用**，和数据集无关，只需生成一次。

## 产出文件

| 文件 | 格式 | 用途 |
|------|------|------|
| `rbp_binding_sites.bed.gz` + `.tbi` | BED + tabix | IGV.js RBP 注释 track |
| `mirna_targets.bed.gz` + `.tbi` | BED + tabix | IGV.js miRNA 注释 track |
| `gene_rbp_mirna_summary.csv` | CSV | 前端基因搜索表格 (每个基因有哪些 RBP/miRNA) |

## 用法

```bash
# Step 1: 生成 track 数据
conda activate samtools  # 需要 bgzip + tabix
python scripts/mechanism_tracks/01_prepare_track_data.py

# Step 2: 导出到前端数据库目录
bash scripts/mechanism_tracks/02_export_to_db.sh
```

## R 环境配置

`00_run_mechanism_pipeline.sh` 需要 `Rscript`。脚本通过以下优先级自动定位：

1. **环境变量 `RSCRIPT`**（最高优先级）
2. **当前 `PATH` 中的 `Rscript`**（自动检测）

```bash
# 方式 1：激活 conda 环境后直接运行
conda activate r442
bash 00_run_mechanism_pipeline.sh -g GSE106543

# 方式 2：通过环境变量指定
RSCRIPT=/path/to/Rscript bash 00_run_mechanism_pipeline.sh -g GSE106543
```

## BED 格式说明

RBP BED (name 列格式: `RBP名|基因名`):
```
chr1    108560690    108560698    AGO2|EEIG2    17.56    +
```

miRNA BED (name 列格式: `miRNA名|基因名`):
```
chr1    100132335    100132357    hsa-let-7a-5p|SASS6    142    -
```

## 前端集成

IGV.js 加载 tabix 索引的 BED:
```javascript
{
    name: "RBP Binding Sites",
    type: "annotation",
    format: "bed",
    url: "/data/refs_mechanism_tracks/rbp_binding_sites.bed.gz",
    indexURL: "/data/refs_mechanism_tracks/rbp_binding_sites.bed.gz.tbi",
    displayMode: "EXPANDED",
    color: "#FF6B35"
}
```
