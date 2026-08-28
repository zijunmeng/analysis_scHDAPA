# 02_run_rna_pipeline.sh 使用说明

对指定 GSE 数据集执行 RNA 分析全流程（Step 1-5）。

## 前置条件

1. 目录结构已创建（`00_init_gse_directory.sh`）
2. 原始 h5 + rda 数据已同步到 `raw_data/<GSE_ID>/`（见下方数据同步步骤）
3. R 脚本（01-05）已复制到 `analysis/<GSE_ID>/scripts/rna/`

## R 环境配置

脚本通过以下优先级自动定位 `Rscript`：

1. **环境变量 `RSCRIPT`**（最高优先级）
2. **当前 `PATH` 中的 `Rscript`**（自动检测）

如果两者都找不到，脚本会报错退出。推荐以下任一方式配置：

```bash
# 方式 1：激活 conda 环境后直接运行（推荐）
conda activate r442
bash /s1/SHARE/03_scHDAPA/scripts/02_run_rna_pipeline.sh -g GSE130157

# 方式 2：通过环境变量指定
export RSCRIPT=~/anaconda3/envs/r442/bin/Rscript
bash /s1/SHARE/03_scHDAPA/scripts/02_run_rna_pipeline.sh -g GSE130157

# 方式 3：单次运行时指定
RSCRIPT=/path/to/Rscript bash /s1/SHARE/03_scHDAPA/scripts/02_run_rna_pipeline.sh -g GSE130157
```

## 数据同步（前置步骤）

运行 RNA pipeline 前，需先将原始数据从存储服务器同步到项目目录：

```bash
# 同步 h5 文件（RNA 数据）
bash /s1/SHARE/03_scHDAPA/analysis/<GSE_ID>/scripts/rna/01_h5_transfer.sh \
    -g <GSE_ID> --h5-only

# 同步 rda 文件（APA 数据，供后续 APA pipeline 使用）
bash /s1/SHARE/03_scHDAPA/analysis/<GSE_ID>/scripts/rna/01_h5_transfer.sh \
    -g <GSE_ID> --rda-only

# 同时同步 h5 + rda
bash /s1/SHARE/03_scHDAPA/analysis/<GSE_ID>/scripts/rna/01_h5_transfer.sh \
    -g <GSE_ID>
```

源路径默认为 `/nas23/lab/Mingki/apa_data_s3`，目标路径默认为 `raw_data/<GSE_ID>/`。详见 `01_H5_TRANSFER.md`。

## 用法

```bash
# 单个数据集
bash /s1/SHARE/03_scHDAPA/scripts/02_run_rna_pipeline.sh -g GSE130157

# 强制全部重跑（忽略已有输出）
bash /s1/SHARE/03_scHDAPA/scripts/02_run_rna_pipeline.sh -g GSE130157 -f

# 从列表文件批量执行
bash /s1/SHARE/03_scHDAPA/scripts/02_run_rna_pipeline.sh -l gse_list.txt

# 批量 + 强制重跑
bash /s1/SHARE/03_scHDAPA/scripts/02_run_rna_pipeline.sh -l gse_list.txt -f
```

## 参数

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-g, --gse` | GSE 编号 | — |
| `-l, --list` | GSE 列表文件（每行一个 GSE 编号） | — |
| `-f, --force` | 强制全部重跑，忽略已有输出 | 断点续跑 |
| `-h, --help` | 显示帮助 | — |

## Pipeline 步骤

| Step | 脚本 | 功能 | checkpoint 文件 |
|------|------|------|-----------------|
| 1 | `01_rna_loading_qc.R` | 数据加载 & 基础 QC | `seu_after_basic_filtering.qs` |
| 2 | `02_rna_doublets_detecting.R` | Doublet 检测 | `seu_after_rm_db.qs` |
| 3 | `03_rna_ambient_RNA_removal.R` | 环境 RNA 去除 | `seu_after_decontx.qs` |
| 4 | `04_rna_clustering.R` | 聚类 & Harmony 整合 | `seu_clustered.qs` |
| 5 | `05_rna_annotation_llm.R` | GLM-5 LLM 细胞注释 | `seu_annotated_AI_<GSE_ID>.qs` |

所有 checkpoint 文件均保存在 `analysis/<GSE_ID>/outputs/rna/`。

## 断点续跑

默认模式下，checkpoint 文件已存在的步骤自动跳过。删除对应文件即可重跑某一步：

```bash
# 只重跑 Step 5（LLM 注释）
rm -f /s1/SHARE/03_scHDAPA/analysis/GSE130157/outputs/rna/seu_annotated_AI_GSE130157.qs
bash /s1/SHARE/03_scHDAPA/scripts/02_run_rna_pipeline.sh -g GSE130157
```

## 输出目录

| 类型 | 路径 |
|------|------|
| 数据文件 (.qs) | `analysis/<GSE_ID>/outputs/rna/` |
| 图片文件 (.pdf) | `analysis/<GSE_ID>/figures/rna/` |
| 运行日志 | `analysis/<GSE_ID>/logs/` |

## 批量执行说明

- 某个数据集失败不会中断整个流程，继续执行下一个
- 执行结束后汇总成功/失败数量和总耗时
- 列表文件中非 `GSE` 开头的行（空行、注释等）自动跳过
- `SAMPLES` 参数自动从 `raw_data/<GSE_ID>/` 扫描，无需手动指定
