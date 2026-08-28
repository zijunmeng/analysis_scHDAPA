# 00_init_gse_directory.sh 使用说明

根据 GSE 编号，在 `analysis/` 下创建标准目录层级结构。

## 用法

```bash
# 单个数据集
bash /s1/SHARE/03_scHDAPA/scripts/00_init_gse_directory.sh -g GSE130157

# 强制重建（重新创建已存在的目录）
bash /s1/SHARE/03_scHDAPA/scripts/00_init_gse_directory.sh -g GSE130157 -f

# 从列表文件批量创建
bash /s1/SHARE/03_scHDAPA/scripts/00_init_gse_directory.sh \
    -l /s1/SHARE/03_scHDAPA/summary/metadata/inputs/metadata_gds_number_download.txt
```

## 参数

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-g, --gse` | GSE 编号 | — |
| `-l, --list` | GSE 列表文件（每行一个 GSE 编号） | — |
| `-b, --base` | 基础目录路径 | `/s1/SHARE/03_scHDAPA/analysis` |
| `-f, --force` | 强制重建，重新创建已存在的目录 | false |
| `-h, --help` | 显示帮助 | — |

## 创建的目录结构

```
analysis/<GSE_ID>/
├── figures/
│   ├── apa/
│   └── rna/
├── interim/
│   ├── apa/
│   └── rna/
├── logs/
├── outputs/
│   ├── apa/
│   ├── database/
│   └── rna/
├── scripts/
│   ├── apa/
│   └── rna/
└── test/
    ├── data/
    ├── figures/
    │   ├── apa/
    │   └── rna/
    ├── outputs/
    │   ├── apa/
    │   └── rna/
    └── scripts/
        ├── apa/
        └── rna/
```

## 注意事项

- 已存在的目录默认跳过，不会覆盖；使用 `-f` 可强制重建
- 只创建空目录结构，不复制脚本或数据
- 列表文件中非 `GSE` 开头的行（空行、注释等）会自动跳过
- 批量模式会输出每个数据集的进度、成功/失败统计和总耗时
