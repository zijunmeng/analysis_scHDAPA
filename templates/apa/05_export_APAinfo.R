#!/usr/bin/env Rscript

# =============================================================================
# 05_export_APAinfo.R
# 导出 Global_Statistics APAinfo CSV
#
# 输出列:
#   study_id, orig.ident, nCount_RNA, nFeature_RNA, batch, UMAP_1, UMAP_2,
#   Cell, celltype_child (AI_CellType), celltype_parent (AI_Parent),
#   PACount_mean, mean_exp, PDUI, WUL  (per-cell 值，不区分 child/parent)
#   Disease, Tissue, Group
#
# 用法:
#   Rscript 05_export_APAinfo.R --dataset GSE106543
# =============================================================================

# --- lib path ---
raw_args <- commandArgs(trailingOnly = TRUE)
if ("--lib_path" %in% raw_args) {
  idx <- which(raw_args == "--lib_path") + 1
  if (idx <= length(raw_args)) .libPaths(c(raw_args[idx], .libPaths()))
}
.libPaths(c("/s1/SHARE/01_software/R_442_SeuratV5/library", .libPaths()))

# --- packages ---
suppressPackageStartupMessages({
  library(optparse)
  library(qs)
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(glue)
})

# --- args ---
option_list <- list(
  make_option(c("--lib_path"), type = "character", default = NULL),
  make_option(c("-d", "--dataset"), type = "character", default = "GSE106543"),
  make_option(c("-w", "--workdir"), type = "character",
              default = "/s1/SHARE/03_scHDAPA/analysis"),
  make_option(c("--output_dir"), type = "character", default = ""),
  make_option(c("--alias_map"), type = "character", default = "")
)
opt <- parse_args(OptionParser(option_list = option_list))

dataset  <- opt$dataset
base_dir <- glue("{opt$workdir}/{dataset}")
out_dir  <- if (opt$output_dir == "") glue("{base_dir}/outputs/database") else opt$output_dir
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cat(glue("\n>>> [{dataset}] 导出 APAinfo CSV\n\n"))

# =============================================================================
# 1. 加载 Seurat 对象
# =============================================================================
seu_file <- glue("{base_dir}/outputs/apa/AllCellType_smartRUD_PolyA_Counts_{dataset}.qs")
if (!file.exists(seu_file)) stop(glue("文件不存在: {seu_file}"))
message(">>> 加载 Seurat 对象...")
seu <- qread(seu_file)
source("/s1/SHARE/03_scHDAPA/scripts/metadata/apply_alias_map_runtime.R")
seu <- apply_alias_map_to_seurat(seu, dataset, opt$alias_map)
cat(glue("  cells: {ncol(seu)}, genes: {nrow(seu)}\n"))

load_external_mat <- function(file_name) {
  path <- glue("{base_dir}/outputs/apa/{file_name}_{dataset}.qs")
  if (!file.exists(path)) return(NULL)
  qread(path)
}

load_pd_mat <- function() {
  path <- glue("{base_dir}/outputs/apa/AllCellType_scAPAtrapds3UTR_PD_{dataset}.qs")
  if (!file.exists(path)) return(NULL)
  qread(path)
}

calc_per_cell_pdui_from_pd <- function(pd_obj, cells) {
  if (is.null(pd_obj) || !"pdWhich" %in% colnames(pd_obj@anno)) return(NULL)
  cells <- intersect(cells, colnames(pd_obj@counts))
  if (length(cells) == 0) return(NULL)
  anno <- as.data.frame(pd_obj@anno)
  p_idx <- rownames(anno)[anno$pdWhich == "P"]
  d_idx <- rownames(anno)[anno$pdWhich == "D"]
  if (length(p_idx) == 0 || length(d_idx) == 0) return(NULL)
  p_counts <- Matrix::colSums(pd_obj@counts[p_idx, cells, drop = FALSE])
  d_counts <- Matrix::colSums(pd_obj@counts[d_idx, cells, drop = FALSE])
  denom <- p_counts + d_counts
  out <- rep(NA_real_, length(cells))
  names(out) <- cells
  ok <- denom > 0
  out[ok] <- d_counts[ok] / denom[ok]
  out
}

calc_wul_from_pd <- function(pd_obj, cells) {
  if (is.null(pd_obj)) return(NULL)
  cells <- intersect(cells, colnames(pd_obj@counts))
  if (length(cells) == 0) return(NULL)
  anno <- as.data.frame(pd_obj@anno)
  if (!"coord" %in% colnames(anno)) return(NULL)
  pos_vec <- suppressWarnings(as.numeric(anno$coord))
  valid_pos <- !is.na(pos_vec)
  if (!any(valid_pos)) return(NULL)
  mat <- pd_obj@counts[valid_pos, cells, drop = FALSE]
  total_counts <- Matrix::colSums(mat)
  weighted_pos <- as.numeric(Matrix::t(mat) %*% pos_vec[valid_pos])
  out <- rep(NA_real_, length(cells))
  names(out) <- cells
  ok <- total_counts > 0
  out[ok] <- weighted_pos[ok] / total_counts[ok]
  out
}

# =============================================================================
# 2. 提取基础 meta
# =============================================================================
meta <- seu@meta.data
pd_obj_external <- NULL

# UMAP 坐标
umap_emb <- seu@reductions[["umap"]]@cell.embeddings
meta$UMAP_1 <- umap_emb[rownames(meta), 1]
meta$UMAP_2 <- umap_emb[rownames(meta), 2]

# Cell barcode
meta$Cell <- rownames(meta)
if (!"raw_barcode" %in% colnames(meta)) {
  meta$raw_barcode <- NA_character_
}
if (!"raw_Cell" %in% colnames(meta)) {
  meta$raw_Cell <- NA_character_
}

# =============================================================================
# 3. 计算各 assay 的 per-cell 统计
# =============================================================================

# PACount: 每个细胞的 PolyA_Counts 总 UMI (nCount_scAPAtrap_PolyA_Counts)
poly_mat_external <- NULL
if ("scAPAtrap_PolyA_Counts" %in% names(seu@assays) && "nCount_scAPAtrap_PolyA_Counts" %in% colnames(meta)) {
  meta$PACount_per_cell <- meta$nCount_scAPAtrap_PolyA_Counts
} else {
  message(">>> Seurat 中未发现 PolyA assay，尝试读取外部 PolyACounts qs...")
  poly_mat_external <- tryCatch(load_external_mat("AllCellType_PolyACounts"), error = function(e) NULL)
  if (!is.null(poly_mat_external)) {
    common_poly <- intersect(rownames(meta), colnames(poly_mat_external))
    meta$PACount_per_cell <- NA_real_
    meta[common_poly, "PACount_per_cell"] <- Matrix::colSums(poly_mat_external[, common_poly, drop = FALSE])
  } else {
    if (is.null(pd_obj_external)) pd_obj_external <- load_pd_mat()
    if (!is.null(pd_obj_external)) {
      common_pd <- intersect(rownames(meta), colnames(pd_obj_external@counts))
      meta$PACount_per_cell <- NA_real_
      meta[common_pd, "PACount_per_cell"] <- Matrix::colSums(pd_obj_external@counts[, common_pd, drop = FALSE])
    } else {
      meta$PACount_per_cell <- NA_real_
    }
  }
}

# mean_exp: 每个细胞 RNA assay 的平均基因表达 (total counts / n features)
meta$mean_exp_per_cell <- meta$nCount_RNA / meta$nFeature_RNA

# PDUI: 每个细胞在 scAPAtrap_PDUI assay 中所有基因的均值
message(">>> 计算 per-cell PDUI 均值...")
pdui_mat <- NULL
if ("scAPAtrap_PDUI" %in% names(seu@assays)) {
  pdui_mat <- GetAssayData(seu, assay = "scAPAtrap_PDUI", layer = "counts")
}
if (is.null(pdui_mat)) {
  pd_obj_external <- load_pd_mat()
  pdui_vec <- calc_per_cell_pdui_from_pd(pd_obj_external, rownames(meta))
  if (!is.null(pdui_vec)) {
    meta$PDUI_per_cell <- pdui_vec[rownames(meta)]
  } else {
    pdui_mat <- load_external_mat("AllCellType_smartRUD")
  }
}
if (!is.null(pdui_mat)) {
  # 替换 NA 为 0，再取非零行
  pdui_mat[is.na(pdui_mat)] <- 0
  pdui_nonzero <- pdui_mat[rowSums(pdui_mat != 0) > 0, , drop = FALSE]
  common_pdui <- intersect(rownames(meta), colnames(pdui_nonzero))
  meta$PDUI_per_cell <- NA_real_
  meta[common_pdui, "PDUI_per_cell"] <- colMeans(pdui_nonzero[, common_pdui, drop = FALSE], na.rm = TRUE)
} else if (!"PDUI_per_cell" %in% colnames(meta)) {
  message(">>> Seurat 中未发现 PDUI assay，尝试读取外部 smartRUD qs...")
  meta$PDUI_per_cell <- NA_real_
}

# WUL (Weighted UTR Length): 用 PolyA_Counts 加权 PAC 位置
# PAC 行名格式: GENE-+-POSITION-P/D，用 counts 作权重计算加权平均位置
message(">>> 计算 per-cell WUL...")
pac_mat <- if ("scAPAtrap_PolyA_Counts" %in% names(seu@assays)) {
  GetAssayData(seu, assay = "scAPAtrap_PolyA_Counts", layer = "counts")
} else if (!is.null(poly_mat_external)) {
  poly_mat_external
} else {
  tryCatch(load_external_mat("AllCellType_PolyACounts"), error = function(e) NULL)
}
if (is.null(pac_mat)) {
  if (is.null(pd_obj_external)) pd_obj_external <- load_pd_mat()
  wul_vec <- calc_wul_from_pd(pd_obj_external, rownames(meta))
  meta$WUL_per_cell <- if (!is.null(wul_vec)) wul_vec[rownames(meta)] else NA_real_
} else {
  pac_features <- rownames(pac_mat)

  # 从行名解析位置 (格式: GENE-+-POS-P 或 GENE_+_POS_P)
  pos_vec <- suppressWarnings(as.numeric(
    ifelse(grepl("_[-+]_[0-9]+_[PD]$", pac_features),
           sub(".*_[-+]_([0-9]+)_[PD]$", "\\1", pac_features),
           sub(".*-\\+-([0-9]+)-[PD]$", "\\1", pac_features))
  ))
  valid_pos <- !is.na(pos_vec)

  if (sum(valid_pos) > 0) {
    common_wul <- intersect(rownames(meta), colnames(pac_mat))
    meta$WUL_per_cell <- NA_real_
    pac_valid  <- pac_mat[valid_pos, common_wul, drop = FALSE]
    pos_valid  <- pos_vec[valid_pos]
    # 加权平均位置 per cell
    total_counts <- Matrix::colSums(pac_valid)
    weighted_pos <- as.numeric(Matrix::t(pac_valid) %*% pos_valid)
    wul_vec <- ifelse(total_counts > 0, weighted_pos / total_counts, NA_real_)
    names(wul_vec) <- common_wul
    meta[common_wul, "WUL_per_cell"] <- wul_vec
  } else {
    message("  警告: 无法解析 PolyACounts 行名位置，尝试从 PD PACds coord 计算 WUL")
    if (is.null(pd_obj_external)) pd_obj_external <- load_pd_mat()
    wul_vec <- calc_wul_from_pd(pd_obj_external, rownames(meta))
    meta$WUL_per_cell <- if (!is.null(wul_vec)) wul_vec[rownames(meta)] else NA_real_
  }
}

# =============================================================================
# 4. 直接使用 per-cell 值（不再按 celltype 聚合）
# =============================================================================
message(">>> 使用 per-cell 值...")

# =============================================================================
# 5. 组装输出表
# =============================================================================
message(">>> 组装输出表...")

out_df <- data.frame(
  study_id        = dataset,
  orig.ident      = meta$orig.ident,
  nCount_RNA      = meta$nCount_RNA,
  nFeature_RNA    = meta$nFeature_RNA,
  batch           = meta$orig.ident,
  UMAP_1          = meta$UMAP_1,
  UMAP_2          = meta$UMAP_2,
  Cell            = meta$Cell,
  raw_Cell        = meta$raw_Cell,
  raw_barcode     = meta$raw_barcode,
  celltype_child  = meta$AI_CellType,
  celltype_parent = meta$AI_Parent,
  PACount_mean    = meta$PACount_per_cell,
  mean_exp        = meta$mean_exp_per_cell,
  PDUI            = meta$PDUI_per_cell,
  WUL             = meta$WUL_per_cell,
  Disease         = meta$std_Disease_State,
  Tissue          = meta$std_Tissue,
  Group           = meta$orig.ident,
  stringsAsFactors = FALSE
)

# =============================================================================
# 6. 写出
# =============================================================================
out_file <- glue("{out_dir}/{dataset}_APAinfo.csv")
write.csv(out_df, out_file, row.names = FALSE, quote = TRUE)
message(glue("✓ 保存: {out_file} ({nrow(out_df)} 行 x {ncol(out_df)} 列)"))
cat("\n头部预览:\n")
print(head(out_df, 3))
