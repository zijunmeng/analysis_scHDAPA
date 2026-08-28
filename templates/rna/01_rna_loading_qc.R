#! /usr/bin/Rscript
# 01_rna_loading_qc.R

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

# ==============================================================================
# 1. 加载参数解析包
# ==============================================================================
# 现在可以安全加载 optparse 了
if (!requireNamespace("optparse", quietly = TRUE)) {
  stop("Error: 'optparse' package is missing. Please install it in your library path.")
}
library(optparse)

# ==============================================================================
# 2. 定义参数与解析
# ==============================================================================
option_list <- list(
  # 基础环境参数
  make_option(c("--lib_path"), type = "character", default = NULL, help = "Custom R library path"),
  make_option(c("--work_dir"), type = "character", default = NULL, help = "Working directory"),
  
  # 业务参数
  make_option(c("-d", "--dataset"), type = "character", help = "Dataset ID"),
  make_option(c("-b", "--base_dir"), type = "character", help = "Base directory"),
  make_option(c("-s", "--samples"), type = "character", help = "Sample names"),
  make_option(c("-o", "--out_dir"), type = "character", default = "../outs", help = "Output dir"),
  make_option(c("-p", "--plot_dir"), type = "character", default = "../plots", help = "Plot dir"),
  make_option(c("--nmads"), type = "numeric", default = 3, help = "MAD threshold"),
  make_option(c("--min_features"), type = "numeric", default = 200, help = "Min features"),
  make_option(c("--max_mito"), type = "numeric", default = 25, help = "Max mito pct"),
  make_option(c("--utils_path"), type = "character", default = "../utils/utils.R", help = "Utils path")
)

# 解析参数！
opt <- parse_args(OptionParser(option_list = option_list))

# 调试：确保 opt 真的存在
if (!exists("opt")) {
  stop("Error: Failed to parse arguments. 'opt' object not created.")
}

# ==============================================================================
# 3. 设置工作目录与加载业务包
# ==============================================================================

# 设置工作目录
if (!is.null(opt$work_dir)) {
  if (!dir.exists(opt$work_dir)) {
    stop(sprintf("Working directory does not exist: %s", opt$work_dir))
  }
  setwd(opt$work_dir)
  cat(sprintf("[Info] Working directory set to: %s\n", getwd()))
}

# 加载 Utils
if (file.exists(opt$utils_path)) {
  source(opt$utils_path)
} else {
  # 尝试相对于 work_dir 寻找
  stop(sprintf("Utils file not found at: %s (Current WD: %s)", opt$utils_path, getwd()))
}

# 加载 Seurat 等重型包
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(qs)
  library(glue)
  library(ggplot2)
})

# ==============================================================================
# 4. 业务逻辑开始
# ==============================================================================
# 检查必要参数
if (is.null(opt$dataset) || is.null(opt$base_dir) || is.null(opt$samples)) {
  stop("Missing mandatory arguments: --dataset, --base_dir, or --samples")
}

# ... (后续代码与之前一致) ...

sample_names <- unlist(strsplit(opt$samples, ","))
raw_data_dir <- glue("{opt$base_dir}/{opt$dataset}")

cat(glue("\n[Step 1] Loading Data for {opt$dataset}...\n"))

# Load Data logic...
h5_file_suffix <- "_filtered_feature_bc_matrix.h5"
full_h5_path <- sapply(sample_names, function(sn) {
  glue("{raw_data_dir}/{sn}/{sn}{h5_file_suffix}")
})

# 检查文件
if (!all(file.exists(full_h5_path))) {
  stop(paste("Some H5 files not found:", paste(full_h5_path[!file.exists(full_h5_path)], collapse = ", ")))
}

read_counts_h5_safe <- function(h5_path) {
  tryCatch({
    Read10X_h5(h5_path)
  }, error = function(e1) {
    message(glue("  ⚠️ Read10X_h5 失败，尝试 DropletUtils::read10xCounts: {basename(h5_path)}"))
    message(glue("     原因: {e1$message}"))
    if (!requireNamespace("DropletUtils", quietly = TRUE) ||
        !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop(e1)
    }
    sce <- DropletUtils::read10xCounts(h5_path, col.names = TRUE)
    counts <- SummarizedExperiment::assay(sce, "counts")
    row_data <- as.data.frame(SummarizedExperiment::rowData(sce))
    symbol_col <- intersect(c("Symbol", "symbol", "Name", "name", "ID", "id"), colnames(row_data))
    if (length(symbol_col) > 0) {
      symbols <- row_data[[symbol_col[1]]]
      ok <- !is.na(symbols) & nzchar(symbols)
      rownames(counts)[ok] <- make.unique(as.character(symbols[ok]))
    }
    counts
  })
}

scRNAlist <- setNames(
  lapply(seq_along(full_h5_path), function(ii) {
    counts <- read_counts_h5_safe(full_h5_path[ii])
    
    # --- 通用清理逻辑 ---
    
    # 如果 Read10X_h5 返回 list（多模态），取 Gene Expression
    if (is.list(counts)) {
      if ("Gene Expression" %in% names(counts)) {
        counts <- counts[["Gene Expression"]]
      } else {
        counts <- counts[[1]]
      }
    }
    
    # 确保 counts 是 dgCMatrix（修复 Matrix 版本兼容性问题）
    if (!inherits(counts, "dgCMatrix")) {
      counts <- as(as.matrix(counts), "dgCMatrix")
    }

    # 正则表达式解释：
    # [-_.] : 匹配连接符，如短横线、下划线或点
    # [0-9]+ : 匹配后面跟随的一个或多个数字
    # $ : 确保匹配发生在字符串的末尾
    clean_barcodes <- gsub("[-_.][0-9]+$", "", colnames(counts))
    raw_barcodes <- clean_barcodes
    has_barcode_map <- FALSE
    barcode_map_file <- file.path(raw_data_dir, sample_names[ii], "barcode_map.csv")
    if (file.exists(barcode_map_file)) {
      barcode_map <- read.csv(barcode_map_file, stringsAsFactors = FALSE)
      if (all(c("raw_barcode", "safe_barcode") %in% colnames(barcode_map))) {
        safe_clean <- gsub("[-_.][0-9]+$", "", barcode_map$safe_barcode)
        idx <- match(clean_barcodes, safe_clean)
        if (any(is.na(idx))) {
          missing_n <- sum(is.na(idx))
          warning(glue("{sample_names[ii]}: {missing_n} barcodes not found in barcode_map.csv; raw barcode fallback uses safe barcode"))
        }
        mapped <- barcode_map$raw_barcode[idx]
        raw_barcodes <- ifelse(is.na(mapped) | mapped == "", clean_barcodes, mapped)
        has_barcode_map <- TRUE
        message(glue("  {sample_names[ii]}: loaded barcode_map.csv for original BD barcodes"))
      }
    }
    
    # 拼接 sample#barcode
    colnames(counts) <- paste0(sample_names[ii], "#", clean_barcodes)
    raw_cell_names <- paste0(sample_names[ii], "#", raw_barcodes)
    names(raw_barcodes) <- colnames(counts)
    names(raw_cell_names) <- colnames(counts)
    
    # 手动预过滤（避免 Seurat 内部 as.sparse 兼容性 bug）
    gene_keep <- Matrix::rowSums(counts > 0) >= 3
    counts <- counts[gene_keep, , drop = FALSE]
    cell_keep <- Matrix::colSums(counts > 0) >= opt$min_features
    counts <- counts[, cell_keep, drop = FALSE]
    raw_barcodes <- raw_barcodes[colnames(counts)]
    raw_cell_names <- raw_cell_names[colnames(counts)]
    
    # Seurat v5 can error on single-cell inputs while constructing Assay5 layers.
    if (is.null(ncol(counts)) || ncol(counts) < 2) {
      message(glue("  ⚠️ {sample_names[ii]}: 过滤后有效细胞数 < 2 (min.features={opt$min_features})，跳过"))
      return(NULL)
    }
    
    seu_one <- CreateSeuratObject(counts, project = sample_names[ii], min.cells = 0, min.features = 0)
    if (has_barcode_map) {
      seu_one$raw_barcode <- raw_barcodes[Cells(seu_one)]
      seu_one$raw_Cell <- raw_cell_names[Cells(seu_one)]
    }
    seu_one
  }),
  sample_names
)

# 过滤掉加载失败或无有效细胞的样本 (NULL)
scRNAlist <- Filter(Negate(is.null), scRNAlist)
if (length(scRNAlist) == 0) {
  stop("所有样本过滤后均无有效细胞，无法继续分析")
}
message(glue(">>> 成功加载 {length(scRNAlist)}/{length(sample_names)} 个样本"))

if (length(scRNAlist) > 1) {
  seu <- merge(x = scRNAlist[[1]], y = scRNAlist[-1])
} else {
  seu <- scRNAlist[[1]]
}
seu <- JoinLayers(seu)

# 保存
qsave(seu, file = glue("{opt$out_dir}/seu_{opt$dataset}_raw.qs"))

# QC
cat("\n[Step 1] Calculating QC Metrics & Filtering...\n")
seu <- calculate_qc_metrics(seu, species = "human", save_path = glue("{opt$out_dir}/statical_summary.txt"))

seu_after_basic_filtering <- auto_filter_seurat(
  seu, 
  nmads = opt$nmads,
  min_features = opt$min_features,
  max_mito_hard = opt$max_mito,
  plot_dir = opt$plot_dir
)

out_file <- glue("{opt$out_dir}/seu_after_basic_filtering.qs")
qsave(seu_after_basic_filtering, file = out_file)
cat(glue("\n[Step 1 Done] Data saved to {out_file}\n"))
