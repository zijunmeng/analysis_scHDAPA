# 03_run_apa_pipeline.sh 使用说明

对指定 GSE 数据集执行完整 APA 分析流程（Step 1-6），并导出前端所需的全部 CSV 文件。

## 前置条件

1. RNA pipeline 已完成（`seu_annotated_AI_<GSE_ID>.qs` 已生成）
2. rda 数据已同步到 `raw_data/<GSE_ID>/`（通过 `01_h5_transfer.sh --rda-only`）
3. R 脚本（01-06）已复制到 `analysis/<GSE_ID>/scripts/apa/`

## R 环境配置

脚本通过以下优先级自动定位 `Rscript`：

1. **环境变量 `RSCRIPT`**（最高优先级）
2. **当前 `PATH` 中的 `Rscript`**（自动检测）

如果两者都找不到，脚本会报错退出。推荐以下任一方式配置：

```bash
# 方式 1：激活 conda 环境后直接运行（推荐）
conda activate r442
bash /s1/SHARE/03_scHDAPA/scripts/03_run_apa_pipeline.sh -g GSE106543

# 方式 2：通过环境变量指定
export RSCRIPT=~/anaconda3/envs/r442/bin/Rscript
bash /s1/SHARE/03_scHDAPA/scripts/03_run_apa_pipeline.sh -g GSE106543

# 方式 3：单次运行时指定
RSCRIPT=/path/to/Rscript bash /s1/SHARE/03_scHDAPA/scripts/03_run_apa_pipeline.sh -g GSE106543
```

## 用法

```bash
# 单个数据集
bash /s1/SHARE/03_scHDAPA/scripts/03_run_apa_pipeline.sh -g GSE106543

# 强制全部重跑（忽略已有输出）
bash /s1/SHARE/03_scHDAPA/scripts/03_run_apa_pipeline.sh -g GSE106543 -f

# 跳过可视化（Step 3），只跑分析和 CSV 导出
bash /s1/SHARE/03_scHDAPA/scripts/03_run_apa_pipeline.sh -g GSE106543 --skip-bindplots

# 从列表文件批量执行
bash /s1/SHARE/03_scHDAPA/scripts/03_run_apa_pipeline.sh -l gse_list.txt

# 批量 + 强制重跑
bash /s1/SHARE/03_scHDAPA/scripts/03_run_apa_pipeline.sh -l gse_list.txt -f
```

## 参数

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-g, --gse` | GSE 编号 | — |
| `-l, --list` | GSE 列表文件（每行一个 GSE 编号） | — |
| `-f, --force` | 强制全部重跑，忽略已有输出 | 断点续跑 |
| `--skip-bindplots` | 跳过 Step 3（APA 可视化） | false |
| `-h, --help` | 显示帮助 | — |

## Pipeline 步骤

| Step | 脚本 | 功能 | checkpoint 文件 |
|------|------|------|-----------------|
| 1 | `01_merge.R` | 合并各样本 PACds | `merged_PACds_<GSE_ID>_<N>samples.qs` |
| 2 | `02_movAPA.R` | movAPA 分析（QC/IP/注释/DEPAC/RUD） | `AllCellType_smartRUD_PolyA_Counts_<GSE_ID>.qs` |
| 3 | `03_apa_bindplots.R` | APA 可视化 + CSV 导出 | `<GSE_ID>_movStat_overview.pdf` |
| 4 | `04_export_cell_type_specificity.R` | 导出 pac_stats / pas_distribution / global_scatter / go_enrichment | `<GSE_ID>_pac_stats.csv` |
| 5 | `05_export_APAinfo.R` | 导出 APAinfo | `<GSE_ID>_APAinfo.csv` |
| 6 | `06_export_correlation.R` | 导出 celltype_correlation | `<GSE_ID>_celltype_correlation.csv` |

所有 checkpoint 文件均保存在 `analysis/<GSE_ID>/outputs/apa/` 或 `outputs/database/`。

## 断点续跑

默认模式下，checkpoint 文件已存在的步骤自动跳过。删除对应文件即可重跑某一步：

```bash
# 只重跑 Step 3（可视化）
rm -f /s1/SHARE/03_scHDAPA/analysis/GSE106543/figures/apa/GSE106543_movStat_overview.pdf
bash /s1/SHARE/03_scHDAPA/scripts/03_run_apa_pipeline.sh -g GSE106543

# 重跑 Step 4-6（CSV 导出）
rm -f /s1/SHARE/03_scHDAPA/analysis/GSE106543/outputs/database/GSE106543_pac_stats.csv
rm -f /s1/SHARE/03_scHDAPA/analysis/GSE106543/outputs/database/GSE106543_APAinfo.csv
rm -f /s1/SHARE/03_scHDAPA/analysis/GSE106543/outputs/database/GSE106543_celltype_correlation.csv
bash /s1/SHARE/03_scHDAPA/scripts/03_run_apa_pipeline.sh -g GSE106543
```

## 输出目录

| 类型 | 路径 |
|------|------|
| APA 中间数据 (.qs) | `analysis/<GSE_ID>/outputs/apa/` |
| 前端 CSV 文件 | `analysis/<GSE_ID>/outputs/database/` |
| 图片文件 (.pdf) | `analysis/<GSE_ID>/figures/apa/` |
| 运行日志 | `analysis/<GSE_ID>/logs/` |

## 导出的 CSV 文件

| 文件 | 来源 Step | 说明 |
|------|-----------|------|
| `<GSE_ID>_pac_stats.csv` | Step 4 | 各细胞类型 PAC 区域分布（child + parent） |
| `<GSE_ID>_pas_distribution.csv` | Step 4 | PAS 数量分布（1/2/3/4+ PAS，child + parent） |
| `<GSE_ID>_global_scatter.csv` | Step 4 | dPAS vs pPAS 散点图（按 disease state 比较） |
| `<GSE_ID>_go_enrichment.csv` | Step 4 | GO/KEGG/Reactome 富集（按 disease state 比较） |
| `<GSE_ID>_gpi_distribution.csv` | Step 2 | GPI 累积分布（child + parent） |
| `<GSE_ID>_pas_heatmap.csv` | Step 2 | Proximal/Distal PAS 热图（child + parent） |
| `<GSE_ID>_rbp_expression.csv` | Step 3 | RBP 表达量（child + parent） |
| `<GSE_ID>_sequence_profile.csv` | Step 3 | polyA 位点周围核苷酸频率（-50 到 +50） |
| `<GSE_ID>_sequence_logo.csv` | Step 3 | PAS motif bits 值（AAUAAA 等） |
| `<GSE_ID>_sequence_logo.pdf` | Step 3 | PAS motif logo 图 |
| `<GSE_ID>_APAinfo.csv` | Step 5 | APA 位点基本信息 |
| `<GSE_ID>_celltype_correlation.csv` | Step 6 | 细胞类型间 APA 相关性（child + parent） |

## 批量执行说明

- 某个数据集失败不会中断整个流程，继续执行下一个
- 执行结束后汇总成功/失败数量和总耗时
- 列表文件中非 `GSE` 开头的行（空行、注释等）自动跳过
