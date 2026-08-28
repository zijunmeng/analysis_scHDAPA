#! /usr/bin/Rscript
# 01_merge.R
# APA 数据合并流程：加载各样本 scAPAtrapData.rda，合并为统一的 PACds 对象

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

cat("[Boot] Current .libPaths():\n")
print(.libPaths())

# ==============================================================================
# 1. 加载参数解析包
# ==============================================================================
if (!requireNamespace("optparse", quietly = TRUE)) {
  stop("Error: 'optparse' package is missing.")
}
library(optparse)

# ==============================================================================
# 2. 定义参数
# ==============================================================================
option_list <- list(
  make_option(c("--lib_path"), type = "character", default = NULL,
              help = "Custom R library path"),
  make_option(c("--work_dir"), type = "character", default = NULL,
              help = "Working directory"),
  make_option(c("-d", "--dataset"), type = "character",
              help = "Dataset ID (e.g. GSE106543)"),
  make_option(c("-b", "--base_dir"), type = "character",
              default = "/s1/SHARE/03_scHDAPA/raw_data",
              help = "Raw data base directory [default: %default]"),
  make_option(c("-o", "--out_dir"), type = "character",
              default = "../../outputs/apa",
              help = "Output directory [default: %default]"),
  make_option(c("--rda_subpath"), type = "character",
              default = "APA.notails.onestep/scAPAtrapData.rda",
              help = "Relative path to rda file within each GSM folder [default: %default]"),
  make_option(c("--merge_dist"), type = "integer", default = 24L,
              help = "Merge distance for mergePACds (bp) [default: %default]"),
  make_option(c("--merge_by"), type = "character", default = "coord",
              help = "Merge method for mergePACds [default: %default]"),
  make_option(c("--prefilter_cells"), type = "character",
              default = Sys.getenv("APA_PREFILTER_CELL_FILE", ""),
              help = "Optional one-cell-per-line file used to prefilter APA cells before mergePACds"),
  make_option(c("--prefilter_seurat"), type = "character",
              default = Sys.getenv("APA_PREFILTER_SEURAT_FILE", ""),
              help = "Optional Seurat qs file used to derive keep cells before mergePACds"),
  make_option(c("--prefilter_from_seurat"), action = "store_true", default = FALSE,
              help = "Enable Seurat-cell prefilter before mergePACds")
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

suppressPackageStartupMessages({
  library(ggplot2)
  library(reshape2)
  library(ggsci)
  library(movAPA)
  library(umap)
  library(glue)
  library(Matrix)
  library(qs)
})

# ==============================================================================
# 4. 检查必要参数
# ==============================================================================
if (is.null(opt$dataset)) {
  stop("Missing mandatory argument: --dataset")
}

dataset_number <- opt$dataset
apa_dir        <- opt$base_dir
out_dir        <- opt$out_dir
rda_subpath    <- opt$rda_subpath

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ==============================================================================
# 4b. 可选: merge 前按 Seurat 分析细胞预过滤 APA 矩阵
# ==============================================================================
is_truthy <- function(x) {
  tolower(as.character(x)) %in% c("1", "true", "yes", "y", "on")
}

prefilter_enabled <- isTRUE(opt$prefilter_from_seurat) ||
  is_truthy(Sys.getenv("APA_PREFILTER_SEURAT", "0"))
prefilter_cell_file <- opt$prefilter_cells

if ((is.null(prefilter_cell_file) || prefilter_cell_file == "") &&
    nzchar(Sys.getenv("APA_PREFILTER_CELL_DIR", ""))) {
  cell_dir <- Sys.getenv("APA_PREFILTER_CELL_DIR", "")
  candidates <- c(
    file.path(cell_dir, paste0(dataset_number, "_keep_cells.txt")),
    file.path(cell_dir, paste0("keep_cells_", dataset_number, ".txt"))
  )
  hit <- candidates[file.exists(candidates)][1]
  if (!is.na(hit)) prefilter_cell_file <- hit
}

keep_cells <- NULL
if (prefilter_enabled && nzchar(prefilter_cell_file) && file.exists(prefilter_cell_file)) {
  keep_cells <- unique(readLines(prefilter_cell_file, warn = FALSE))
  keep_cells <- keep_cells[nzchar(keep_cells)]
  cat(glue(">>> APA prefilter enabled: loaded {length(keep_cells)} cells from {prefilter_cell_file}\n"))
} else if (prefilter_enabled) {
  seurat_file <- opt$prefilter_seurat
  if (!nzchar(seurat_file)) {
    seurat_file <- file.path(dirname(out_dir), "rna", paste0("seu_annotated_AI_", dataset_number, ".qs"))
  }
  if (!file.exists(seurat_file)) {
    stop(glue("APA prefilter requested but Seurat file not found: {seurat_file}"))
  }
  suppressPackageStartupMessages(library(Seurat))
  cat(glue(">>> APA prefilter enabled: loading Seurat cells from {seurat_file}\n"))
  seu_keep <- qread(seurat_file)
  keep_cells <- colnames(seu_keep)
  rm(seu_keep)
  gc()
  cat(glue(">>> APA prefilter enabled: loaded {length(keep_cells)} cells from Seurat object\n"))
}

if (!is.null(keep_cells) && length(keep_cells) == 0) {
  stop("APA prefilter requested but keep cell set is empty")
}

# ==============================================================================
# 5. 扫描样本并构建 rda 文件路径
# ==============================================================================
sample_dirs <- list.files(glue("{apa_dir}/{dataset_number}"), pattern = "^GSM", full.names = FALSE)
if (length(sample_dirs) == 0) {
  stop(glue("Error: No GSM sample directories found in {apa_dir}/{dataset_number}"))
}

sample_rda_paths <- setNames(
  glue("{apa_dir}/{dataset_number}/{sample_dirs}/{rda_subpath}"),
  sample_dirs
)

cat(glue(">>> 找到 {length(sample_rda_paths)} 个样本\n"))

# ==============================================================================
# 6. 循环加载并创建 PACdataset
# ==============================================================================
PACdsList <- list()

for (i in seq_along(sample_rda_paths)) {
  sample_name <- names(sample_rda_paths)[i]
  file_path   <- sample_rda_paths[i]

  cat(rep("-", 30), "\n")
  cat(glue("Processing [{i}/{length(sample_rda_paths)}]: {sample_name}\n"))

  if (!file.exists(file_path)) {
    cat(glue("  ✗ File not found: {file_path}\n"))
    next
  }

  tryCatch({
    load(file_path)
    peaks <- scAPAtrapData

    # 修改 Barcode 格式: GSMxxxx#Barcode
    # BD/STARsolo barcodes can contain underscores. Seurat may parse underscores
    # as identity separators, so bd_mtx_to_h5.R writes barcode_map.csv with a
    # safe barcode for analysis and the original barcode for downstream BAM CB
    # tag matching.
    raw_barcodes <- colnames(peaks$peaks.count)
    safe_barcodes <- raw_barcodes
    barcode_map_file <- file.path(dirname(dirname(file_path)), "barcode_map.csv")
    if (file.exists(barcode_map_file)) {
      barcode_map <- read.csv(barcode_map_file, stringsAsFactors = FALSE)
      if (all(c("raw_barcode", "safe_barcode") %in% colnames(barcode_map))) {
        idx <- match(raw_barcodes, barcode_map$raw_barcode)
        if (any(is.na(idx))) {
          warning(glue("{sample_name}: {sum(is.na(idx))} APA barcodes not found in barcode_map.csv; using raw barcode fallback"))
        }
        mapped <- barcode_map$safe_barcode[idx]
        safe_barcodes <- ifelse(is.na(mapped) | mapped == "", raw_barcodes, mapped)
        cat(glue("  barcode_map.csv loaded: {sum(!is.na(idx))}/{length(raw_barcodes)} barcodes mapped\n"))
      }
    }
    cell_ids <- paste0(sample_name, "#", safe_barcodes)

    if (!is.null(keep_cells)) {
      keep_idx <- cell_ids %in% keep_cells
      cat(glue("  APA prefilter cells: keep {sum(keep_idx)}/{length(keep_idx)} cells\n"))

      if (!any(keep_idx)) {
        cat("  ⚠ No Seurat-overlapping cells remain after prefilter; sample skipped\n")
      } else {
        peaks$peaks.count <- peaks$peaks.count[, keep_idx, drop = FALSE]
        raw_barcodes <- raw_barcodes[keep_idx]
        safe_barcodes <- safe_barcodes[keep_idx]
        cell_ids <- cell_ids[keep_idx]

        peak_keep <- Matrix::rowSums(peaks$peaks.count != 0) > 0
        cat(glue("  APA prefilter PACs: keep {sum(peak_keep)}/{length(peak_keep)} PAC rows with non-zero counts\n"))
        peaks$peaks.count <- peaks$peaks.count[peak_keep, , drop = FALSE]
        peaks$peaks.meta <- peaks$peaks.meta[peak_keep, , drop = FALSE]

        if (nrow(peaks$peaks.count) == 0) {
          cat("  ⚠ No PAC rows remain after prefilter; sample skipped\n")
        } else {
          colnames(peaks$peaks.count) <- cell_ids

          cat(glue("  Peaks: {nrow(peaks$peaks.count)} | Cells: {ncol(peaks$peaks.count)}\n"))

          PACds_temp <- createPACdataset(counts = peaks$peaks.count,
                                          anno = peaks$peaks.meta)
          if (file.exists(barcode_map_file)) {
            PACds_temp@colData$raw_barcode <- raw_barcodes
            PACds_temp@colData$raw_Cell <- paste0(sample_name, "#", raw_barcodes)
          }
          PACdsList[[sample_name]] <- PACds_temp
          cat(glue("  ✓ Successfully created PACds for {sample_name}\n"))
        }
      }
    } else {
      colnames(peaks$peaks.count) <- cell_ids

      cat(glue("  Peaks: {nrow(peaks$peaks.count)} | Cells: {ncol(peaks$peaks.count)}\n"))

      PACds_temp <- createPACdataset(counts = peaks$peaks.count,
                                      anno = peaks$peaks.meta)
      if (file.exists(barcode_map_file)) {
        PACds_temp@colData$raw_barcode <- raw_barcodes
        PACds_temp@colData$raw_Cell <- paste0(sample_name, "#", raw_barcodes)
      }
      PACdsList[[sample_name]] <- PACds_temp
      cat(glue("  ✓ Successfully created PACds for {sample_name}\n"))
    }

  }, error = function(e) {
    cat(glue("  ✗ Error processing {sample_name}: {e$message}\n"))
  })

  if (exists("scAPAtrapData")) rm(scAPAtrapData)
  if (exists("peaks")) rm(peaks)
  if (exists("PACds_temp")) rm(PACds_temp)
  gc()
}

# ==============================================================================
# 7. 合并 PACdataset
# ==============================================================================
if (length(PACdsList) > 1) {
  cat("\n", rep("=", 50), "\n")
  cat(glue("Merging {length(PACdsList)} PACds objects for {dataset_number}...\n"))
  cat(rep("=", 50), "\n")

  start_time <- Sys.time()
  pacds.merge <- mergePACds(PACdsList, d = opt$merge_dist, by = opt$merge_by)
  end_time <- Sys.time()
  cat(glue("Merging completed in {round(difftime(end_time, start_time, units='secs'), 2)} seconds\n"))

} else if (length(PACdsList) == 1) {
  cat("\nOnly one PACds created. Saving directly without merging.\n")
  pacds.merge <- PACdsList[[1]]
} else {
  stop("No valid PACds objects were created. Check data source.")
}

# ==============================================================================
# 8. 输出统计摘要
# ==============================================================================
cat("\nMERGE SUMMARY:\n")
total_cells_before <- sum(sapply(PACdsList, function(x) ncol(x@counts)))
total_peaks_before <- sum(sapply(PACdsList, function(x) nrow(x@counts)))
n_cells_after  <- ncol(pacds.merge@counts)
n_peaks_after  <- nrow(pacds.merge@counts)

cat(glue("  Samples merged:  {length(PACdsList)}\n"))
cat(glue("  Total Cells:     {n_cells_after}\n"))
cat(glue("  Peaks Before:    {total_peaks_before} (sum of samples)\n"))
cat(glue("  Peaks After:     {n_peaks_after} (merged sites)\n"))

# ==============================================================================
# 9. 保存结果
# ==============================================================================
output_filename <- glue("{out_dir}/merged_PACds_{dataset_number}_{length(PACdsList)}samples.qs")
cat(glue("\nSaving merged PACds to: {output_filename}\n"))
qsave(pacds.merge, output_filename)

print(pacds.merge)
message(">>> 01_merge 完成！")
