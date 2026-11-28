#!/usr/bin/env Rscript

# =============================================================================
# 从 scAPAtrap Atlas 创建 annodb.bed 文件（使用 tidyr）
# =============================================================================

# ==============================================================================
# 0. 预处理：设置库路径
# ==============================================================================
.libPaths(c('/s2/public/mengzijun/envs/R433', .libPaths()))
cat("[Boot] Current .libPaths():\n")
print(.libPaths())

# 加载必需的包
suppressPackageStartupMessages({
  library(tidyr)
  library(dplyr)
})

# 输入文件路径
atlas_file <- "/s1/SHARE/03_scHDAPA/refs/apa/atlas.clusters.3.0.GRCh38.GENCODE_42.bed"

# 输出文件路径
output_file <- "/s1/SHARE/03_scHDAPA/refs/apa/annodb.bed"

cat("\n=============================================================================\n")
cat("从 scAPAtrap Atlas 创建 annodb.bed\n")
cat("=============================================================================\n\n")

# 检查输入文件是否存在
if(!file.exists(atlas_file)){
  stop(sprintf("错误：Atlas 文件不存在: %s", atlas_file))
}

cat(sprintf(">>> 读取 Atlas 文件: %s\n", atlas_file))
cat(">>> 文件较大，读取可能需要几分钟...\n")

# 读取 Atlas 文件
annodb <- read.table(atlas_file, sep="\t", header = FALSE)

cat(sprintf(">>> Atlas 文件维度: %d 行 x %d 列\n", nrow(annodb), ncol(annodb)))
cat(">>> 前几行预览:\n")
print(head(annodb))

# 分离第4列 (格式: chr:coord:strand)
cat("\n>>> 分离坐标信息 (V4 列: chr:coord:strand)...\n")
new_df <- annodb %>%
  separate(V4, into = c("chr", "coord", "strand"), sep = ":")

# 提取需要的列 (chr, coord, strand)
# 注意：分离后的列是第4,5,6列
annodb_final <- new_df[, c(4, 5, 6)]

cat(sprintf(">>> 提取后维度: %d 行 x %d 列\n", nrow(annodb_final), ncol(annodb_final)))
cat(">>> 前几行预览:\n")
print(head(annodb_final))

# 统计信息
cat("\n>>> 统计信息:\n")
cat(sprintf("  总位点数: %d\n", nrow(annodb_final)))
cat(sprintf("  染色体数: %d\n", length(unique(annodb_final[,1]))))
cat(sprintf("  正链位点: %d\n", sum(annodb_final[,3] == "+")))
cat(sprintf("  负链位点: %d\n", sum(annodb_final[,3] == "-")))

# 保存为 annodb.bed
cat(sprintf("\n>>> 保存到: %s\n", output_file))

# 确保输出目录存在
output_dir <- dirname(output_file)
if(!dir.exists(output_dir)){
  dir.create(output_dir, recursive = TRUE)
  cat(sprintf(">>> 创建输出目录: %s\n", output_dir))
}

write.table(annodb_final,
            output_file,
            sep = "\t",
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)

cat("\n=============================================================================\n")
cat("✓ 完成！\n")
cat("=============================================================================\n")
cat(sprintf("输出文件: %s\n", output_file))
cat(sprintf("文件大小: %.2f MB\n", file.size(output_file) / 1024 / 1024))
cat("\n验证命令:\n")
cat(sprintf("  head %s\n", output_file))
cat(sprintf("  wc -l %s\n", output_file))
cat("\n")
