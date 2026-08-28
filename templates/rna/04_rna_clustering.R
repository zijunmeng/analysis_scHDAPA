#! /usr/bin/Rscript
# 04_rna_clustering.R

# ==============================================================================
# 0. 预处理：在加载任何包之前，优先设置 lib_path
# ==============================================================================
raw_args <- commandArgs(trailingOnly = TRUE)
if ("--lib_path" %in% raw_args) {
  idx <- which(raw_args == "--lib_path") + 1
  if (idx <= length(raw_args)) {
    custom_lib <- raw_args[idx]
    .libPaths(c(custom_lib, .libPaths()))
    cat(sprintf("[Boot] Added custom lib path: %s\n", custom_lib))
  }
}

# ==============================================================================
# 1. 加载参数解析包
# ==============================================================================
if (!requireNamespace("optparse", quietly = TRUE)) {
  stop("Error: 'optparse' package is missing. Please install it in your library path.")
}
library(optparse)

# ==============================================================================
# 2. 定义参数
# ==============================================================================
option_list <- list(
  # 基础参数
  make_option(c("--lib_path"), type = "character", default = NULL, help = "Custom R library path"),
  make_option(c("--work_dir"), type = "character", default = NULL, help = "Working directory"),
  
  # 业务参数
  make_option(c("-i", "--input_file"), type = "character", help = "Path to input qs file (from Step 3)"),
  make_option(c("-o", "--out_dir"), type = "character", default = "../outs", help = "Output directory"),
  make_option(c("-p", "--plot_dir"), type = "character", default = "../plots", help = "Plot directory"),
  make_option(c("--n_features"), type = "numeric", default = 3000, help = "Number of HVGs"),
  make_option(c("--default_res"), type = "numeric", default = 1.0, help = "Default Clustering Resolution"),
  make_option(c("--run_clustree"), type = "logical", default = TRUE, help = "Whether to run Clustree"),
  make_option(c("--utils_path"), type = "character", default = "../utils/utils.R", help = "Path to utils.R")
)

opt <- parse_args(OptionParser(option_list = option_list))

# ==============================================================================
# 3. 设置工作目录与加载业务包
# ==============================================================================
if (!is.null(opt$work_dir)) {
  if (!dir.exists(opt$work_dir)) stop(sprintf("Working directory not found: %s", opt$work_dir))
  setwd(opt$work_dir)
  cat(sprintf("[Info] Working directory set to: %s\n", getwd()))
}

if (file.exists(opt$utils_path)) {
  source(opt$utils_path)
} else {
  stop(sprintf("Utils file not found at: %s", opt$utils_path))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(glue)
  library(harmony)
  library(ggplot2)
  # library(clustree) # utils.R 中可能已经包含
})

if (is.null(opt$input_file)) stop("Input file is required.")

# ==============================================================================
# 4. Clustering Pipeline
# ==============================================================================
cat(glue("\n[Step 4] Loading input: {opt$input_file}...\n"))
seu <- qread(opt$input_file)

cat("\n[Step 4] Running Unsupervised Clustering & Harmony...\n")
# 调用 utils.R 中的 run_unsupervised_clustering_harmony 函数
seu_clustered <- run_unsupervised_clustering_harmony(
  seu = seu, 
  n_features = opt$n_features,
  default_res = opt$default_res,
  run_clustree = opt$run_clustree,
  outs_dir = opt$out_dir,
  plot_dir = opt$plot_dir
)

# 输出结果
out_file <- glue("{opt$out_dir}/seu_clustered.qs")
qsave(seu_clustered, file = out_file)

cat("\n[Step 4 Info] Clustering Results:\n")
print(seu_clustered)

cat(glue("\n[Step 4 Done] Data saved to {out_file}\n"))