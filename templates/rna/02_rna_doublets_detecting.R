#! /opt/R/4.3.3/bin/Rscript
# 02_rna_doublets_detecting.R

# ==============================================================================
# 参数解析 (在加载任何重型包之前)
# ==============================================================================

# ==============================================================================
# 0. 预处理：在加载任何包之前，优先设置 lib_path
# ==============================================================================
# 获取所有命令行参数
raw_args <- commandArgs(trailingOnly = TRUE)

# 手动查找 --lib_path 参数，以便在加载 optparse 之前就能设置路径
if ("--lib_path" %in% raw_args) {
  idx <- which(raw_args == "--lib_path") + 1
  if (idx <= length(raw_args)) {
    custom_lib <- raw_args[idx]
    .libPaths(c(custom_lib, .libPaths()))
    cat(sprintf("[Boot] Added custom lib path: %s\n", custom_lib))
  }
}

# 打印当前的库路径供调试
cat("[Boot] Current .libPaths():\n")
print(.libPaths())

# 1. 设置库路径
suppressPackageStartupMessages(library(optparse))

option_list <- list(
  # 新增核心参数
  make_option(c("--lib_path"), type = "character", default = NULL, help = "Custom R library path"),
  make_option(c("--work_dir"), type = "character", default = NULL, help = "Working directory"),
  
  # 业务参数
  make_option(c("-i", "--input_file"), type = "character", help = "Path to input qs file"),
  make_option(c("-o", "--out_dir"), type = "character", default = "../outs", help = "Output directory"),
  make_option(c("-p", "--plot_dir"), type = "character", default = "../plots", help = "Plot directory"),
  make_option(c("--utils_path"), type = "character", default = "../utils/utils.R", help = "Path to utils.R")
)

opt <- parse_args(OptionParser(option_list = option_list))

# 2. 设置工作目录
if (!is.null(opt$work_dir)) setwd(opt$work_dir)

# 加载业务包
suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(glue)
  library(scDblFinder)
  library(SingleCellExperiment)
  library(BiocParallel)
  library(ggplot2)
})

if (is.null(opt$input_file)) stop("Input file is required.")
if (file.exists(opt$utils_path)) source(opt$utils_path) else stop("Utils not found.")

# ==============================================================================
# Doublet Detection
# ==============================================================================
cat(glue("\n[Step 2] Loading input: {opt$input_file}...\n"))
seu <- qread(opt$input_file)

cat("\n[Step 2] Running scDblFinder...\n")
seu_after_rm_db <- remove_doublets_scDblFinder(
  seu = seu,
  outs_dir = opt$out_dir,
  plot_dir = opt$plot_dir
)

out_file <- glue("{opt$out_dir}/seu_after_rm_db.qs")
qsave(seu_after_rm_db, file = out_file)
cat(glue("\n[Step 2 Done] Data saved to {out_file}\n"))