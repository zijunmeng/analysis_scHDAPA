#!/usr/bin/env Rscript
# 09_export_rna_dotplot.R
# 从 seu_annotated_AI 对象提取 child + parent 两个粒度的 DotPlot 数据
# 输出统一 schema: study_id, modality, comparison, granularity, pas_type,
#                  cell_type, gene, z_score, pct_expressed

raw_args <- commandArgs(trailingOnly = TRUE)
if ("--lib_path" %in% raw_args) {
  idx <- which(raw_args == "--lib_path") + 1
  if (idx <= length(raw_args)) .libPaths(c(raw_args[idx], .libPaths()))
}

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option(c("--lib_path"),    type = "character", default = NULL),
  make_option(c("-d", "--dataset"), type = "character", default = "GSE106543"),
  make_option(c("-w", "--workdir"), type = "character",
              default = "/s1/SHARE/03_scHDAPA/analysis"),
  make_option(c("--output_dir"),  type = "character", default = ""),
  make_option(c("--top_n_child"), type = "integer", default = 2L),
  make_option(c("--top_n_parent"),type = "integer", default = 5L),
  make_option(c("--utils_path"),  type = "character",
              default = "/s1/SHARE/03_scHDAPA/utils/rna/01_rna_qc_annotation_utils.R")
)

opt <- parse_args(OptionParser(option_list = option_list))
dataset_number <- opt$dataset
if (opt$output_dir == "") {
  opt$output_dir <- sprintf("%s/%s/outputs/database", opt$workdir, dataset_number)
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(glue)
  library(qs)
})

message(glue("=== RNA DotPlot Export: {dataset_number} ==="))

# ==============================================================================
# 1. 加载 Seurat 对象
# ==============================================================================
seu_file <- glue("{opt$workdir}/{dataset_number}/outputs/rna/seu_annotated_AI_{dataset_number}.qs")
if (!file.exists(seu_file)) stop(glue("文件不存在: {seu_file}"))
seu <- qread(seu_file)
message(glue(">>> 已加载: {ncol(seu)} cells"))

noise_genes_pattern <- "^ENSG|^[0-9]|^LOC|^LINC|^AC[0-9]|^AL[0-9]|^AP[0-9]|^MT-|^RPS|^RPL|^HB[AB]"

# ==============================================================================
# 辅助: 计算 DotPlot 数据并转为统一 schema
# ==============================================================================
get_dotplot_df <- function(seu_obj, ct_col, gran_label, top_n) {
  Idents(seu_obj) <- seu_obj@meta.data[[ct_col]]
  ct_levels <- sort(unique(as.character(seu_obj@meta.data[[ct_col]])))
  seu_obj@meta.data[[ct_col]] <- factor(seu_obj@meta.data[[ct_col]], levels = ct_levels)
  Idents(seu_obj) <- seu_obj@meta.data[[ct_col]]

  markers <- tryCatch(
    FindAllMarkers(seu_obj, only.pos = TRUE, min.pct = 0.25,
                   logfc.threshold = 0.25, verbose = FALSE),
    error = function(e) { message(glue("  FindAllMarkers 失败: {e$message}")); NULL }
  )
  if (is.null(markers) || nrow(markers) == 0) return(NULL)

  top_genes <- markers %>%
    dplyr::filter(!grepl(noise_genes_pattern, gene)) %>%
    dplyr::group_by(cluster) %>%
    dplyr::top_n(n = top_n, wt = avg_log2FC) %>%
    dplyr::arrange(factor(cluster, levels = ct_levels)) %>%
    dplyr::pull(gene) %>%
    unique() %>%
    intersect(rownames(seu_obj))

  if (length(top_genes) == 0) return(NULL)

  dp_data <- tryCatch(
    DotPlot(seu_obj, features = top_genes, cluster.idents = FALSE)$data,
    error = function(e) { message(glue("  DotPlot 失败: {e$message}")); NULL }
  )
  if (is.null(dp_data)) return(NULL)

  dp_data %>%
    dplyr::transmute(
      study_id      = dataset_number,
      modality      = "RNA",
      comparison    = "All",
      granularity   = gran_label,
      pas_type      = NA_character_,
      cell_type     = as.character(id),
      gene          = as.character(features.plot),
      z_score       = avg.exp.scaled,
      pct_expressed = pct.exp
    )
}

# ==============================================================================
# 2. child + parent 两个粒度
# ==============================================================================
DefaultAssay(seu) <- "RNA"

message(">>> 计算 child (AI_CellType) dotplot...")
df_child <- get_dotplot_df(seu, "AI_CellType", "child", opt$top_n_child)

message(">>> 计算 parent (AI_Parent) dotplot...")
df_parent <- get_dotplot_df(seu, "AI_Parent", "parent", opt$top_n_parent)

rna_df <- dplyr::bind_rows(df_child, df_parent)
if (nrow(rna_df) == 0) stop("RNA dotplot 数据为空")
message(glue(">>> RNA dotplot: {nrow(rna_df)} 行 (child: {nrow(df_child)}, parent: {nrow(df_parent)})"))

# ==============================================================================
# 3. 保存
# ==============================================================================
if (!dir.exists(opt$output_dir)) dir.create(opt$output_dir, recursive = TRUE)
out_file <- glue("{opt$output_dir}/{dataset_number}_rna_dotplot.csv")
write.csv(rna_df, out_file, row.names = FALSE, quote = TRUE)
message(glue("✓ 保存: {out_file}"))
message("=== 完成 ===")
