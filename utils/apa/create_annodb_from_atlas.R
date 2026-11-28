#!/usr/bin/env Rscript

# =============================================================================
# 从 scAPAtrap Atlas 创建 annodb.bed 文件
# =============================================================================

# 输入文件路径
atlas_file <- "/s1/SHARE/03_scHDAPA/refs/apa/atlas.clusters.3.0.GRCh38.GENCODE_42.bed"

# 输出文件路径
output_file <- "/s1/SHARE/03_scHDAPA/refs/apa/annodb.bed"

cat("=============================================================================\n")
cat("从 scAPAtrap Atlas 创建 annodb.bed\n")
cat("=============================================================================\n\n")

# 检查输入文件是否存在
if(!file.exists(atlas_file)){
  stop(sprintf("错误：Atlas 文件不存在: %s", atlas_file))
}

cat(sprintf(">>> 读取 Atlas 文件: %s\n", atlas_file))

# 读取 Atlas 文件
annodb <- read.table(atlas_file, sep="\t", header = FALSE)

cat(sprintf(">>> Atlas 文件维度: %d 行 x %d 列\n", nrow(annodb), ncol(annodb)))
cat(">>> 前几行预览:\n")
print(head(annodb))

# 分离第4列 (格式: chr:coord:strand)
cat("\n>>> 分离坐标信息 (V4 列: chr:coord:strand)...\n")

# 使用 strsplit 分离
v4_split <- strsplit(as.character(annodb$V4), ":")

# 提取 chr, coord, strand
chr <- sapply(v4_split, function(x) x[1])
coord <- sapply(v4_split, function(x) x[2])
strand <- sapply(v4_split, function(x) x[3])

# 创建最终的数据框
annodb_final <- data.frame(
  chr = chr,
  coord = coord,
  strand = strand,
  stringsAsFactors = FALSE
)

cat(sprintf(">>> 提取后维度: %d 行 x %d 列\n", nrow(annodb_final), ncol(annodb_final)))
cat(">>> 前几行预览:\n")
print(head(annodb_final))

# 统计信息
cat("\n>>> 统计信息:\n")
cat(sprintf("  总位点数: %d\n", nrow(annodb_final)))
cat(sprintf("  染色体数: %d\n", length(unique(annodb_final$chr))))
cat(sprintf("  正链位点: %d\n", sum(annodb_final$strand == "+")))
cat(sprintf("  负链位点: %d\n", sum(annodb_final$strand == "-")))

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
