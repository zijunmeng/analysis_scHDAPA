# 01_h5_transfer.sh 使用说明

将原始 `.h5` 和 `.rda` 文件从存储服务器同步到项目 `raw_data` 目录。

## 用法

```bash
# 单个数据集 (同时转移 h5 + rda)
bash /s1/SHARE/03_scHDAPA/scripts/01_h5_transfer.sh -g GSE106543

# 只转移 h5
bash /s1/SHARE/03_scHDAPA/scripts/01_h5_transfer.sh -g GSE106543 --h5-only

# 只转移 rda
bash /s1/SHARE/03_scHDAPA/scripts/01_h5_transfer.sh -g GSE106543 --rda-only

# 指定源路径
bash /s1/SHARE/03_scHDAPA/scripts/01_h5_transfer.sh -g GSE130157 -s /nas23/lab/Mingki/apa_data_s2

# 从列表文件批量转移
bash /s1/SHARE/03_scHDAPA/scripts/01_h5_transfer.sh \
    -l /s1/SHARE/03_scHDAPA/summary/metadata/inputs/metadata_gds_number_download.txt

# 批量 + 只转移 rda + 指定源路径
bash /s1/SHARE/03_scHDAPA/scripts/01_h5_transfer.sh -l gse_list.txt --rda-only -s /nas23/lab/Mingki/apa_data_s2
```

## 参数

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `-g, --gse` | GSE 编号 | — |
| `-l, --list` | GSE 列表文件（每行一个 GSE 编号） | — |
| `-s, --source` | 源根目录 | `/nas23/lab/Mingki/apa_data_s3` |
| `-t, --target` | 目标根目录 | `/s1/SHARE/03_scHDAPA/raw_data` |
| `-m, --move` | 使用移动代替复制 | 默认复制 |
| `--h5-only` | 只转移 h5 文件 | — |
| `--rda-only` | 只转移 rda 文件 | — |
| `-h, --help` | 显示帮助 | — |

## 转移路径

```
H5:  <源>/<GSE>/Final_res/<GSM>/<GSM>_filtered_feature_bc_matrix.h5
     → raw_data/<GSE>/<GSM>/<GSM>_filtered_feature_bc_matrix.h5

RDA: <源>/<GSE>/Final_res/<GSM>/APA.notails.onestep/scAPAtrapData.rda
     → raw_data/<GSE>/<GSM>/APA.notails.onestep/scAPAtrapData.rda
```

## 注意事项

- 默认同时转移 h5 和 rda，用 `--h5-only` 或 `--rda-only` 限制
- 列表文件中非 `GSE` 开头的行会自动跳过
- `-s`、`--h5-only` 等参数在批量模式下会自动透传给每个数据集
- 批量模式会输出每个数据集的进度、成功/失败统计和总耗时
