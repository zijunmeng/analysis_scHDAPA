#!/usr/bin/env Rscript

# =============================================================================
# 06_export_correlation.R
# 导出细胞类型相关性矩阵 (child + parent 两个粒度，APA + RNA 两种模态)
#
# 输出文件:
#   {GSEID}_celltype_correlation.csv
#     列: study_id, modality, granularity, cell_type_1, cell_type_2, correlation
#     modality: "APA" | "RNA"
#     granularity: "child" (AI_CellType) | "parent" (AI_Parent)
#
# 用法:
#   Rscript 06_export_correlation.R --dataset GSE106543
# =============================================================================

# --- lib path ---
raw_args <- commandArgs(trailingOnly = TRUE)
if ("--lib_path" %in% raw_args) {
  idx <- which(raw_args == "--lib_path") + 1
  if (idx <= length(raw_args)) .libPaths(c(raw_args[idx], .libPaths()))
}
.libPaths(c("/s1/SHARE/01_software/R_442_SeuratV5/library", .libPaths()))

suppressPackageStartupMessages({
  library(optparse)
  library(qs)
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(glue)
})

# --- args ---
option_list <- list(
  make_option(c("--lib_path"),       type = "character", default = NULL),
  make_option(c("-d", "--dataset"),  type = "character", default = "GSE106543"),
  make_option(c("-w", "--workdir"),  type = "character",
              default = "/s1/SHARE/03_scHDAPA/analysis"),
  make_option(c("--output_dir"),     type = "character", default = ""),
  make_option(c("--child_column"),   type = "character", default = "AI_CellType",
              help = "细粒度细胞类型列名 [default: %default]"),
  make_option(c("--parent_column"),  type = "character", default = "AI_Parent",
              help = "粗粒度细胞类型列名 [default: %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

dataset  <- opt$dataset
base_dir <- glue("{opt$workdir}/{dataset}")
out_dir  <- if (opt$output_dir == "") glue("{base_dir}/outputs/database") else opt$output_dir
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cat(glue("\n>>> [{dataset}] 导出 celltype_correlation CSV\n\n"))

# =============================================================================
# 1. 加载 Seurat 对象
# =============================================================================
seu_file <- glue("{base_dir}/outputs/apa/AllCellType_smartRUD_PolyA_Counts_{dataset}.qs")
if (!file.exists(seu_file)) stop(glue("文件不存在: {seu_file}"))
message(">>> 加载 Seurat 对象...")
seu <- qread(seu_file)

load_pd_mat <- function() {
  pd_file <- glue("{base_dir}/outputs/apa/AllCellType_scAPAtrapds3UTR_PD_{dataset}.qs")
  if (!file.exists(pd_file)) return(NULL)
  qread(pd_file)
}

build_celltype_pdui_matrix <- function(pd_obj, meta, group_col) {
  if (is.null(pd_obj) || !group_col %in% colnames(meta)) return(NULL)
  anno <- as.data.frame(pd_obj@anno)
  if (!all(c("pdWhich", "GeneSymbol") %in% colnames(anno))) return(NULL)
  cells_all <- intersect(colnames(pd_obj@counts), rownames(meta))
  if (length(cells_all) == 0) return(NULL)
  p_idx <- rownames(anno)[anno$pdWhich == "P"]
  d_idx <- rownames(anno)[anno$pdWhich == "D"]
  if (length(p_idx) == 0 || length(d_idx) == 0) return(NULL)
  p_genes <- split(p_idx, anno[p_idx, "GeneSymbol"])
  d_genes <- split(d_idx, anno[d_idx, "GeneSymbol"])
  genes <- intersect(names(p_genes), names(d_genes))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (length(genes) == 0) return(NULL)

  ct_levels <- sort(unique(na.omit(as.character(meta[[group_col]]))))
  expr_by_ct <- matrix(NA_real_, nrow = length(genes), ncol = length(ct_levels),
                       dimnames = list(genes, ct_levels))

  for (ct in ct_levels) {
    ct_cells <- intersect(rownames(meta)[as.character(meta[[group_col]]) == ct], cells_all)
    if (length(ct_cells) == 0) next
    vals <- vapply(genes, function(g) {
      p_rows <- p_genes[[g]]
      d_rows <- d_genes[[g]]
      if (length(p_rows) == 0 || length(d_rows) == 0) return(NA_real_)
      p_counts <- if (length(p_rows) == 1) pd_obj@counts[p_rows, ct_cells] else Matrix::colSums(pd_obj@counts[p_rows, ct_cells, drop = FALSE])
      d_counts <- if (length(d_rows) == 1) pd_obj@counts[d_rows, ct_cells] else Matrix::colSums(pd_obj@counts[d_rows, ct_cells, drop = FALSE])
      denom <- p_counts + d_counts
      ok <- denom > 0
      if (!any(ok)) return(NA_real_)
      mean(d_counts[ok] / denom[ok], na.rm = TRUE)
    }, numeric(1))
    expr_by_ct[, ct] <- vals[genes]
  }
  expr_by_ct
}

matrix_to_correlation_df <- function(expr_by_ct, granularity_label, modality_label) {
  if (is.null(expr_by_ct) || nrow(expr_by_ct) == 0 || ncol(expr_by_ct) < 2) return(NULL)
  cor_mat <- cor(expr_by_ct, use = "pairwise.complete.obs")
  as.data.frame(cor_mat) %>%
    rownames_to_column("cell_type_1") %>%
    pivot_longer(-cell_type_1, names_to = "cell_type_2", values_to = "correlation") %>%
    mutate(study_id = dataset, modality = modality_label, granularity = granularity_label) %>%
    select(study_id, modality, granularity, cell_type_1, cell_type_2, correlation)
}

# =============================================================================
# 2. 获取 PDUI 数据
# =============================================================================
message(">>> 获取 PDUI assay 数据...")
pdui_data <- NULL
if ("scAPAtrap_PDUI" %in% names(seu@assays)) {
  pdui_data <- tryCatch(
    LayerData(seu, assay = "scAPAtrap_PDUI", layer = "data"),
    error = function(e) seu[["scAPAtrap_PDUI"]]@data
  )
}
pd_obj <- NULL
if (is.null(pdui_data)) {
  message(">>> Seurat 中未发现 PDUI assay，改用 PD 对象直接计算 celltype correlation")
  pd_obj <- load_pd_mat()
  if (is.null(pd_obj)) stop("无法获取 PDUI 数据：Seurat assay 和 PD 对象均不存在")
}

# =============================================================================
# 3. 核心函数：按指定列聚合 PDUI 并计算相关性矩阵
# =============================================================================
calc_correlation <- function(expr_mat, meta, group_col, granularity_label, modality_label) {
  cell_types <- unique(meta[[group_col]])
  cell_types <- sort(cell_types[!is.na(cell_types)])

  cat(glue("  [{modality_label}/{granularity_label}] 细胞类型 ({length(cell_types)}): {paste(cell_types, collapse=', ')}\n"))

  expr_by_ct <- sapply(cell_types, function(ct) {
    cells <- intersect(colnames(seu)[meta[[group_col]] == ct], colnames(expr_mat))
    if (length(cells) == 0) return(rep(NA_real_, nrow(expr_mat)))
    rowMeans(as.matrix(expr_mat[, cells, drop = FALSE]), na.rm = TRUE)
  })
  colnames(expr_by_ct) <- cell_types

  cor_mat <- cor(expr_by_ct, use = "pairwise.complete.obs")

  as.data.frame(cor_mat) %>%
    rownames_to_column("cell_type_1") %>%
    pivot_longer(-cell_type_1, names_to = "cell_type_2", values_to = "correlation") %>%
    mutate(study_id = dataset, modality = modality_label, granularity = granularity_label) %>%
    select(study_id, modality, granularity, cell_type_1, cell_type_2, correlation)
}

# =============================================================================
# 4. 计算 APA: child + parent 两个粒度
# =============================================================================
meta <- seu@meta.data

if (!is.null(pdui_data)) {
  # 替换 NA 为 0
  pdui_data[is.na(pdui_data)] <- 0
  message(">>> [APA] 计算 child 粒度相关性...")
  apa_child  <- calc_correlation(pdui_data, meta, opt$child_column,  "child",  "APA")
  message(">>> [APA] 计算 parent 粒度相关性...")
  apa_parent <- calc_correlation(pdui_data, meta, opt$parent_column, "parent", "APA")
} else {
  message(">>> [APA] 使用 PD 对象直接聚合 celltype PDUI")
  apa_child_mat  <- build_celltype_pdui_matrix(pd_obj, meta, opt$child_column)
  apa_parent_mat <- build_celltype_pdui_matrix(pd_obj, meta, opt$parent_column)
  apa_child  <- matrix_to_correlation_df(apa_child_mat,  "child",  "APA")
  apa_parent <- matrix_to_correlation_df(apa_parent_mat, "parent", "APA")
}

# =============================================================================
# 5. 计算 RNA: child + parent 两个粒度
# =============================================================================
rna_seu_file <- glue("{base_dir}/outputs/rna/seu_annotated_AI_{dataset}.qs")
rna_results  <- list()

if (file.exists(rna_seu_file)) {
  message(">>> 加载 RNA Seurat 对象...")
  seu_rna  <- qread(rna_seu_file)
  rna_data <- tryCatch(
    GetAssayData(seu_rna, assay = "RNA", layer = "data"),
    error = function(e) seu_rna[["RNA"]]@data
  )
  rna_data[is.na(rna_data)] <- 0
  meta_rna <- seu_rna@meta.data

  # 只取高变基因加速（top 3000 HVG）
  if (nrow(rna_data) > 3000) {
    hvg <- VariableFeatures(seu_rna)
    if (length(hvg) == 0) hvg <- rownames(rna_data)[1:3000]
    hvg <- intersect(hvg, rownames(rna_data))[1:min(3000, length(hvg))]
    rna_data <- rna_data[hvg, , drop = FALSE]
  }

  message(">>> [RNA] 计算 child 粒度相关性...")
  rna_child  <- calc_correlation(rna_data, meta_rna, opt$child_column,  "child",  "RNA")
  message(">>> [RNA] 计算 parent 粒度相关性...")
  rna_parent <- calc_correlation(rna_data, meta_rna, opt$parent_column, "parent", "RNA")
  rna_results <- list(rna_child, rna_parent)
} else {
  message(glue(">>> 警告: RNA Seurat 对象不存在，跳过 RNA 相关性: {rna_seu_file}"))
}

# =============================================================================
# 6. 合并写出
# =============================================================================
cor_all <- bind_rows(apa_child, apa_parent, !!!rna_results)

out_file <- glue("{out_dir}/{dataset}_celltype_correlation.csv")
write.csv(cor_all, out_file, row.names = FALSE, quote = FALSE)
message(glue("✓ 保存: {out_file} ({nrow(cor_all)} 行)"))
