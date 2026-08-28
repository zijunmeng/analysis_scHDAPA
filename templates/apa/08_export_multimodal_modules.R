#!/usr/bin/env Rscript
# 08_export_multimodal_modules.R
# APA 位点共调控模块分析（类比 TF regulon 模块）
#
# 策略:
#   1. Pseudo-bulk: 按 cell_type x sample 聚合 PDUI 值
#   2. 选高变 APA 位点
#   3. 计算 Spearman 相关性矩阵
#   4. 层次聚类，自动选 h 使模块数在目标范围内
#   5. ComplexHeatmap 绘制模块热图（顶部注释为细胞类型）
#   6. 输出模块归属 CSV
#
# 输出:
#   {GSEID}_apa_modules.csv       — APA 位点 x 模块归属
#   {GSEID}_apa_modules.pdf       — 模块热图

raw_args <- commandArgs(trailingOnly = TRUE)
if ("--lib_path" %in% raw_args) {
  idx <- which(raw_args == "--lib_path") + 1
  if (idx <= length(raw_args)) .libPaths(c(raw_args[idx], .libPaths()))
}

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option(c("--lib_path"),       type = "character", default = NULL),
  make_option(c("-d", "--dataset"),  type = "character", default = "GSE130888"),
  make_option(c("-w", "--workdir"),  type = "character",
              default = "/s1/SHARE/03_scHDAPA/analysis"),
  make_option(c("--output_dir"),     type = "character", default = ""),
  make_option(c("--fig_dir"),        type = "character", default = ""),
  make_option(c("--celltype_col"),   type = "character", default = "AI_Parent"),
  make_option(c("--sample_col"),     type = "character", default = "orig.ident"),
  make_option(c("--pdui_assay"),     type = "character", default = "scAPAtrap_PDUI"),
  make_option(c("--n_apa"),          type = "integer",   default = 500L,
              help = "Top N variable PDUI features"),
  make_option(c("--min_cells_pb"),   type = "integer",   default = 5L,
              help = "Min cells per pseudo-bulk group"),
  make_option(c("--target_modules"), type = "integer",   default = 10L,
              help = "Target number of modules (auto-tune h)")
)

opt <- parse_args(OptionParser(option_list = option_list))

dataset_number <- opt$dataset
if (opt$output_dir == "") opt$output_dir <- sprintf("%s/%s/outputs/database", opt$workdir, dataset_number)
if (opt$fig_dir    == "") opt$fig_dir    <- sprintf("%s/%s/figures/apa",      opt$workdir, dataset_number)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(matrixStats)
  library(dplyr)
  library(glue)
  library(qs)
  library(ComplexHeatmap)
  library(circlize)
  library(ggsci)
  library(dendextend)
})

message(glue("=== APA Module Analysis: {dataset_number} ==="))

# ==============================================================================
# 1. 加载数据
# ==============================================================================
seu_file <- glue("{opt$workdir}/{dataset_number}/outputs/apa/AllCellType_smartRUD_PolyA_Counts_{dataset_number}.qs")
seu <- qread(seu_file)
message(glue(">>> 已加载: {ncol(seu)} cells, {nrow(seu[['scAPAtrap_PDUI']])} APA features"))

# ==============================================================================
# 2. Pseudo-bulk 聚合（按 cell_type x sample）
# ==============================================================================
message(">>> 构建 pseudo-bulk 矩阵...")
meta <- seu@meta.data
meta$pb_group <- paste(meta[[opt$celltype_col]], meta[[opt$sample_col]], sep = "__")
pb_groups <- names(table(meta$pb_group))[table(meta$pb_group) >= opt$min_cells_pb]
message(glue(">>> pseudo-bulk 组数: {length(pb_groups)}"))
if (length(pb_groups) < 3) stop("pseudo-bulk 组数太少（< 3）")

pdui_mat <- GetAssayData(seu, assay = opt$pdui_assay, layer = "counts")

pb_apa <- sapply(pb_groups, function(g) {
  cells <- intersect(rownames(meta)[meta$pb_group == g], colnames(pdui_mat))
  if (length(cells) == 0) return(rep(NA_real_, nrow(pdui_mat)))
  rowMeans(as.matrix(pdui_mat[, cells, drop = FALSE]))
})
rownames(pb_apa) <- rownames(pdui_mat)
message(glue(">>> APA pseudo-bulk: {nrow(pb_apa)} x {ncol(pb_apa)}"))

# ==============================================================================
# 3. 筛选高变 APA 位点
# ==============================================================================
apa_vars <- rowVars(pb_apa, na.rm = TRUE)
# 至少在 30% 的 pseudo-bulk 组里有非零表达
min_pb_expressed <- max(3, round(ncol(pb_apa) * 0.3))
apa_nonzero <- which(rowSums(pb_apa > 0, na.rm = TRUE) >= min_pb_expressed & !is.na(apa_vars))
n_select    <- min(opt$n_apa, length(apa_nonzero))
message(glue(">>> 满足表达条件的 APA 特征: {length(apa_nonzero)}，选取: {n_select}"))
if (n_select < 10) stop(glue("可用 APA 特征太少（{n_select}），请降低 --min_cells_pb"))
top_idx  <- apa_nonzero[order(apa_vars[apa_nonzero], decreasing = TRUE)[1:n_select]]
top_apa  <- rownames(pb_apa)[top_idx]

apa_sub <- pb_apa[top_apa, , drop = FALSE]
apa_sub[is.na(apa_sub)] <- 0

# Z-score 标准化
mu  <- rowMeans(apa_sub)
sds <- rowSds(apa_sub); sds[sds == 0] <- 1
apa_z <- (apa_sub - mu) / sds

# ==============================================================================
# 4. Spearman 相关性矩阵
# ==============================================================================
message(">>> 计算 Spearman 相关性矩阵...")
cor_mat <- cor(t(apa_z), method = "spearman", use = "pairwise.complete.obs")
cor_mat[is.na(cor_mat)] <- 0
diag(cor_mat) <- 1

# ==============================================================================
# 5. 层次聚类 + 自动调 h
# ==============================================================================
message(">>> 层次聚类，自动调整模块数...")
hc <- hclust(as.dist(1 - cor_mat), method = "complete")

# 在 h = 0.1 ~ 0.9 之间搜索，使模块数最接近 target_modules
h_candidates <- seq(0.1, 0.9, by = 0.05)
n_mods_vec   <- sapply(h_candidates, function(h) length(unique(cutree(hc, h = h))))
best_h <- h_candidates[which.min(abs(n_mods_vec - opt$target_modules))]
clusters  <- cutree(hc, h = best_h)
n_modules <- length(unique(clusters))
message(glue(">>> 最优 h = {best_h}，模块数 = {n_modules}"))

row_dend <- as.dendrogram(hc)
module_colors <- pal_d3("category20")(min(n_modules, 20))
row_dend_colored <- color_branches(row_dend, h = best_h, col = module_colors)

# ==============================================================================
# 6. 顶部注释：APA 特征所属模块（按聚类顺序）
# ==============================================================================
# cor_mat 的行列都是 APA 特征，顶部注释对应特征的模块归属
feature_module <- paste0("M", clusters[rownames(cor_mat)])
top_anno <- HeatmapAnnotation(
  Module = feature_module,
  col = list(Module = setNames(
    module_colors[seq_along(unique(feature_module))],
    unique(feature_module)
  )),
  show_annotation_name = FALSE,
  annotation_legend_param = list(Module = list(title = "Module", ncol = 3))
)

# ==============================================================================
# 7. 绘制 ComplexHeatmap
# ==============================================================================
message(">>> 绘制热图...")
if (!dir.exists(opt$fig_dir)) dir.create(opt$fig_dir, recursive = TRUE)

col_range <- c(-0.3, 1)
col_fun   <- colorRamp2(col_range, c("#FCF8DE", "#253177"))

ht <- Heatmap(
  matrix            = cor_mat,
  col               = col_fun,
  name              = "ht1",
  cluster_rows      = row_dend_colored,
  cluster_columns   = row_dend_colored,
  show_column_names = FALSE,
  show_row_names    = FALSE,
  show_heatmap_legend = FALSE,
  top_annotation    = top_anno,
  use_raster        = TRUE,
  raster_quality    = 2
)

lgd <- Legend(col_fun = col_fun, title = "", at = col_range,
              labels = c("low", "high"), direction = "horizontal",
              legend_width = unit(1, "in"), border = FALSE)

out_pdf <- glue("{opt$fig_dir}/{dataset_number}_apa_modules.pdf")
pdf(out_pdf, width = 10, height = 10)
draw(ht, heatmap_legend_list = list(lgd), heatmap_legend_side = "bottom")

decorate_heatmap_body("ht1", {
  tree <- column_dend(ht)
  ind  <- cutree(as.hclust(tree), h = best_h)[order.dendrogram(tree)]
  first_idx <- function(l) which(l)[1]
  last_idx  <- function(l) { x <- which(l); x[length(x)] }
  mods <- names(table(ind))
  x1 <- (sapply(mods, function(x) first_idx(ind == x)) - 1) / length(ind)
  x2 <- sapply(mods, function(x) last_idx(ind == x)) / length(ind)
  grid.rect(x = x1, width = x2 - x1, y = 1 - x1, height = x1 - x2,
            hjust = 0, vjust = 0, default.units = "npc",
            gp = gpar(fill = NA, col = "#FCB800", lwd = 2))
  grid.text(label = paste0("M", mods),
            x = x2 - length(mods) / length(ind),
            y = 1 - x1 - (x2 - x1) / 2,
            default.units = "npc", hjust = 1, vjust = 0.5,
            gp = gpar(fontsize = 9, fontface = "bold"))
})

decorate_column_dend("ht1", {
  tree <- column_dend(ht)
  ind  <- cutree(as.hclust(tree), h = best_h)[order.dendrogram(tree)]
  first_idx <- function(l) which(l)[1]
  last_idx  <- function(l) { x <- which(l); x[length(x)] }
  mods <- names(table(ind))
  x1 <- (sapply(mods, function(x) first_idx(ind == x)) - 1) / length(ind)
  x2 <- sapply(mods, function(x) last_idx(ind == x)) / length(ind)
  grid.rect(x = x1, width = x2 - x1, just = "left", default.units = "npc",
            gp = gpar(fill = module_colors[seq_along(mods)], alpha = 0.5, col = NA))
})

dev.off()
message(glue("✓ 保存热图: {out_pdf}"))

# ==============================================================================
# 8. 输出模块归属 CSV
# ==============================================================================
if (!dir.exists(opt$output_dir)) dir.create(opt$output_dir, recursive = TRUE)

module_df <- data.frame(
  study_id = dataset_number,
  gene     = names(clusters),
  module   = paste0("M", clusters),
  stringsAsFactors = FALSE
)

out_csv <- glue("{opt$output_dir}/{dataset_number}_apa_modules.csv")
write.csv(module_df, out_csv, row.names = FALSE, quote = TRUE)
message(glue("✓ 保存模块归属: {out_csv} ({nrow(module_df)} 行)"))
message("=== 完成 ===")
