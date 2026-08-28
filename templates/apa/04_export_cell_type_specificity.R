#!/usr/bin/env Rscript

# =============================================================================
# 04_export_cell_type_specificity.R
# 导出 Cell Type Specificity Analysis 所需的 4 个 CSV 文件
#
# 输出文件 (符合 csv_templates 格式):
#   1. {GSEID}_pac_stats.csv         — 各细胞类型(AI_Parent) PAC 计数 (3'UTR/5'UTR/CDS)
#   2. {GSEID}_pas_distribution.csv  — PAS 类型分布 (1/2/3/4+ PAS)
#   3. {GSEID}_global_scatter.csv    — dPAS vs pPAS 散点图 (按 std_Disease_State 组别比较)
#   4. {GSEID}_go_enrichment.csv     — 功能富集 GO_BP/KEGG/Reactome (modality=APA, 按组别比较)
#
# 核心逻辑:
#   - cell_type 列统一使用 AI_Parent (大类细胞类型)
#   - comparison 列基于 std_Disease_State (疾病状态间比较, 如 Tumor_vs_Normal)
#   - 若 std_Disease_State 只有一个值, global_scatter 和 go_enrichment 输出空表
#
# 用法:
#   Rscript 04_export_cell_type_specificity.R --dataset GSE106543
#   Rscript 04_export_cell_type_specificity.R --dataset GSE106543 \
#       --disease_column std_Disease_State --celltype_column AI_Parent
# =============================================================================

# ==============================================================================
# 0. 预处理：设置 lib_path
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
# 1. 参数解析
# ==============================================================================
if (!requireNamespace("optparse", quietly = TRUE)) {
  stop("Error: 'optparse' package is missing.")
}
library(optparse)

option_list <- list(
  make_option(c("--lib_path"), type = "character", default = NULL,
              help = "Custom R library path"),
  make_option(c("-d", "--dataset"), type = "character", default = "GSE106543",
              help = "Dataset ID (GSE accession) [default: %default]"),
  make_option(c("-w", "--workdir"), type = "character",
              default = "/s1/SHARE/03_scHDAPA/analysis",
              help = "Analysis root directory [default: %default]"),
  make_option(c("--output_dir"), type = "character", default = "",
              help = "Output directory. Empty = outputs/database [default: outputs/database]"),
  make_option(c("--celltype_column"), type = "character", default = "AI_Parent",
              help = "Cell type column for pac_stats grouping [default: %default]"),
  make_option(c("--disease_column"), type = "character", default = "std_Disease_State",
              help = "Disease/condition column for comparison (e.g. std_Disease_State) [default: %default]"),
  make_option(c("--go_padj"), type = "numeric", default = 0.05,
              help = "GO enrichment adjusted p-value cutoff [default: %default]"),
  make_option(c("--go_top_n"), type = "integer", default = 20,
              help = "Top N GO terms per category [default: %default]"),
  make_option(c("--go_pvalue"), type = "numeric", default = 0.05,
              help = "GO enrichment raw p-value cutoff [default: %default]"),
  make_option(c("--rna_marker_logfc"), type = "numeric", default = 0.25,
              help = "logFC threshold for RNA marker genes [default: %default]"),
  make_option(c("--rna_marker_pct"), type = "numeric", default = 0.10,
              help = "min.pct threshold for RNA marker genes [default: %default]"),
  make_option(c("--scatter_log2fc_thd"), type = "numeric", default = 1.0,
              help = "log2FC threshold for shorter/longer classification [default: %default]"),
  make_option(c("--alias_map"), type = "character", default = "",
              help = "Runtime sample alias map for std disease metadata [default: none]")
)

opt <- parse_args(OptionParser(option_list = option_list))

if (opt$output_dir == "") {
  opt$output_dir <- sprintf("%s/%s/outputs/database", opt$workdir, opt$dataset)
}

# ==============================================================================
# 2. 加载包
# ==============================================================================
message(">>> 加载 R 包...")
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(glue)
  library(qs)
  library(movAPA)
  library(Seurat)
  library(Matrix)
  library(org.Hs.eg.db)
})

has_clusterprofiler <- requireNamespace("clusterProfiler", quietly = TRUE)
if (!has_clusterprofiler) {
  message(">>> 警告: clusterProfiler 未安装，GO 富集将输出空表")
}

# ==============================================================================
# 3. 路径设置
# ==============================================================================
dataset_number <- opt$dataset
base_dir       <- glue("{opt$workdir}/{dataset_number}")
output_dir_apa <- glue("{base_dir}/outputs/apa")
output_dir_rna <- glue("{base_dir}/outputs/rna")
output_dir_db  <- opt$output_dir

if (!dir.exists(output_dir_db)) dir.create(output_dir_db, recursive = TRUE)

cat(paste0("\n", strrep("=", 60), "\n"))
cat(glue("Cell Type Specificity CSV Export - {dataset_number}\n"))
cat(paste0(strrep("=", 60), "\n\n"))

# ==============================================================================
# 4. 加载数据
# ==============================================================================
message(">>> 加载数据...")

# Seurat 对象 (含 APA assay)
seu_file <- glue("{output_dir_apa}/AllCellType_smartRUD_PolyA_Counts_{dataset_number}.qs")
if (!file.exists(seu_file)) stop(glue("Seurat 对象不存在: {seu_file}"))
seu <- qread(seu_file)
source("/s1/SHARE/03_scHDAPA/scripts/metadata/apply_alias_map_runtime.R")
seu <- apply_alias_map_to_seurat(seu, dataset_number, opt$alias_map)

# PACds 对象 (含 P/D 信息)
pacds_pd_file <- glue("{output_dir_apa}/AllCellType_scAPAtrapds3UTR_PD_{dataset_number}.qs")
if (!file.exists(pacds_pd_file)) stop(glue("PACds PD 对象不存在: {pacds_pd_file}"))
PACds_PD <- qread(pacds_pd_file)

# PACds 注释后对象 (含 ftr 区域信息)
pacds_anno_file <- glue("{output_dir_apa}/Final_AllCelltype_PACs_After_Annotation_{dataset_number}.qs")
if (file.exists(pacds_anno_file)) {
  PACds_anno <- qread(pacds_anno_file)
} else {
  message(">>> 注释后 PACds 不存在，使用 PD 对象替代")
  PACds_anno <- PACds_PD
}

cat(glue("Seurat: {nrow(seu)} genes x {ncol(seu)} cells\n"))
cat(glue("PACds_PD: {nrow(PACds_PD@counts)} PACs x {ncol(PACds_PD@counts)} cells\n"))
cat(glue("PACds_anno: {nrow(PACds_anno@counts)} PACs x {ncol(PACds_anno@counts)} cells\n\n"))

# ------------------------------------------------------------------------------
# 同步 PACds colData 与 Seurat meta.data，确保有 AI_Parent 和 std_Disease_State
# ------------------------------------------------------------------------------
sync_coldata <- function(pacds, seu, celltype_col, disease_col) {
  common <- intersect(colnames(pacds@counts), colnames(seu))
  if (length(common) == 0) stop("PACds 和 Seurat 无共同细胞!")
  pacds@counts  <- pacds@counts[, common]
  pacds@colData <- seu@meta.data[common, ]
  # 统一设置 celltype 列 (用于 subsetPACds)
  if (celltype_col %in% colnames(pacds@colData)) {
    pacds@colData$celltype <- pacds@colData[[celltype_col]]
  }
  return(pacds)
}

PACds_anno <- sync_coldata(PACds_anno, seu, opt$celltype_column, opt$disease_column)
PACds_PD   <- sync_coldata(PACds_PD,   seu, opt$celltype_column, opt$disease_column)

# 同时准备 child 粒度的 PACds（celltype = AI_CellType）
child_col  <- "AI_CellType"
parent_col <- "AI_Parent"

make_pacds_with_granularity <- function(pacds, seu, ct_col) {
  common <- intersect(colnames(pacds@counts), colnames(seu))
  pacds@counts  <- pacds@counts[, common]
  pacds@colData <- seu@meta.data[common, ]
  pacds@colData$celltype <- pacds@colData[[ct_col]]
  return(pacds)
}

PACds_anno_child  <- make_pacds_with_granularity(PACds_anno, seu, child_col)
PACds_anno_parent <- make_pacds_with_granularity(PACds_anno, seu, parent_col)
PACds_PD_child    <- make_pacds_with_granularity(PACds_PD,   seu, child_col)
PACds_PD_parent   <- make_pacds_with_granularity(PACds_PD,   seu, parent_col)

cell_types <- unique(PACds_anno@colData$celltype)
cat(glue("细胞类型 ({opt$celltype_column}): {paste(cell_types, collapse = ', ')}\n"))

# 检查疾病状态列
disease_col <- opt$disease_column
if (disease_col %in% colnames(seu@meta.data)) {
  disease_states <- unique(seu@meta.data[[disease_col]])
  cat(glue("疾病状态 ({disease_col}): {paste(disease_states, collapse = ', ')}\n"))
  has_disease_comparison <- length(disease_states) >= 2
} else {
  message(glue(">>> 警告: 列 {disease_col} 不存在于 Seurat meta.data"))
  disease_states <- character(0)
  has_disease_comparison <- FALSE
}

if (!has_disease_comparison) {
  message(">>> 注意: 疾病状态只有1个值，global_scatter 和 go_enrichment 将输出空表")
}

# 预先构建 cond_pairs（所有后续步骤共用），格式统一为 c(case, ctrl)，ctrl 永远在右
if (has_disease_comparison) {
  ctrl_pattern    <- "^(normal|control|healthy|ctrl|wt|wild.?type)$"
  ctrl_candidates <- disease_states[grepl(ctrl_pattern, disease_states, ignore.case = TRUE)]
  all_pairs_pre   <- combn(sort(disease_states), 2, simplify = FALSE)
  cond_pairs <- lapply(all_pairs_pre, function(pair) {
    if (pair[2] %in% ctrl_candidates && !pair[1] %in% ctrl_candidates) c(pair[1], pair[2])
    else if (pair[1] %in% ctrl_candidates && !pair[2] %in% ctrl_candidates) c(pair[2], pair[1])
    else c(pair[1], pair[2])
  })
} else {
  cond_pairs <- list()
}
cat("\n")

# ==============================================================================
# 5. pac_stats.csv — PAC 计数 (3'UTR / 5'UTR / CDS)，child + parent 两个粒度
#    comparison: 有多组时按 disease_col 两两组合展开；单组时用细胞类型间比较
# ==============================================================================
message(">>> [1/4] 生成 pac_stats.csv ...")

pac_anno_df <- as.data.frame(PACds_anno@anno)

region_map <- c("3UTR" = "3'UTR", "5UTR" = "5'UTR", "CDS" = "CDS",
                "intron" = "Intron", "intergenic" = "Intergenic")

# 辅助: 对给定 PACds 和细胞子集计算 PAC region 统计
calc_pac_stats <- function(pacds_obj, cells_subset) {
  cts <- unique(pacds_obj@colData$celltype)
  pac_stats_list <- list()
  for (ct in cts) {
    ct_cells <- intersect(
      rownames(pacds_obj@colData)[pacds_obj@colData$celltype == ct],
      cells_subset
    )
    ct_cells <- intersect(ct_cells, colnames(pacds_obj@counts))
    if (length(ct_cells) == 0) next
    ct_counts <- pacds_obj@counts[, ct_cells, drop = FALSE]
    expressed_pacs <- rownames(ct_counts)[rowSums(ct_counts > 0) > 0]
    ct_anno <- pac_anno_df[rownames(pac_anno_df) %in% expressed_pacs, ]
    if (nrow(ct_anno) == 0) next
    if ("ftr" %in% colnames(ct_anno)) {
      region_counts <- ct_anno %>%
        dplyr::mutate(region = ifelse(ftr %in% names(region_map), region_map[ftr], ftr)) %>%
        dplyr::filter(region %in% c("3'UTR", "5'UTR", "CDS")) %>%
        dplyr::group_by(region) %>%
        dplyr::summarise(count = n(), .groups = "drop") %>%
        dplyr::mutate(cell_type = ct)
    } else {
      region_counts <- data.frame(region = "3'UTR", count = nrow(ct_anno), cell_type = ct)
    }
    pac_stats_list[[ct]] <- region_counts
  }
  if (length(pac_stats_list) == 0) return(NULL)
  do.call(rbind, pac_stats_list)
}

# 辅助: 对一个 PACds 对象按 comparison 循环，返回带 comparison 列的 data.frame
run_pac_stats_for_granularity <- function(pacds_obj, gran_label) {
  if (has_disease_comparison) {
    # 多分组: 按 disease_col 两两比较，ctrl 永远在右
    result_list <- list()
    for (pair in cond_pairs) {
      case_s <- pair[1]; ctrl_s <- pair[2]
      comp_label <- glue("{case_s}_vs_{ctrl_s}")
      comp_cells <- rownames(pacds_obj@colData)[pacds_obj@colData[[disease_col]] %in% pair]
      res <- calc_pac_stats(pacds_obj, comp_cells)
      if (!is.null(res)) result_list[[comp_label]] <- res %>% dplyr::mutate(comparison = comp_label)
    }
  } else {
    # 单分组: 展示全部细胞的整体统计，comparison = "All"
    all_cells <- rownames(pacds_obj@colData)
    res <- calc_pac_stats(pacds_obj, all_cells)
    result_list <- list()
    if (!is.null(res)) result_list[["All"]] <- res %>% dplyr::mutate(comparison = "All")
  }

  if (length(result_list) == 0) return(NULL)
  do.call(rbind, result_list) %>%
    dplyr::mutate(study_id = dataset_number, granularity = gran_label) %>%
    dplyr::select(study_id, comparison, granularity, cell_type, region, count)
}

pac_child  <- run_pac_stats_for_granularity(PACds_anno_child,  "child")
pac_parent <- run_pac_stats_for_granularity(PACds_anno_parent, "parent")

pac_stats <- dplyr::bind_rows(pac_child, pac_parent)
if (nrow(pac_stats) == 0) {
  message(">>> 警告: pac_stats 无数据")
  pac_stats <- data.frame(
    study_id = character(), comparison = character(), granularity = character(),
    cell_type = character(), region = character(), count = integer()
  )
}

# 同时提取 comparison 标签供后续使用（以 parent 为准）
if (has_disease_comparison) {
  cond_pairs_pac <- combn(sort(disease_states), 2, simplify = FALSE)
} else {
  ct_sizes_pac  <- sort(table(PACds_anno_parent@colData$celltype), decreasing = TRUE)
  ref_ct_pac    <- names(ct_sizes_pac)[1]
  cond_pairs_pac <- lapply(names(ct_sizes_pac)[-1], function(ct) c(ref_ct_pac, ct))
}

output_file <- glue("{output_dir_db}/{dataset_number}_pac_stats.csv")
write.csv(pac_stats, output_file, row.names = FALSE, quote = TRUE)
message(glue("✓ 保存: {basename(output_file)} ({nrow(pac_stats)} 行)"))

# ==============================================================================
# 6. pas_distribution.csv — PAS 类型分布 (1/2/3/4+ PAS)，child + parent 两个粒度
#    PAS 数统计基于基因的 PAC 位点数，与细胞类型无关，但需要 granularity 列供前端筛选
# ==============================================================================
message(">>> [2/4] 生成 pas_distribution.csv ...")

calc_pas_dist <- function(anno_df, study_id_val, comp_label, gran_label) {
  gene_col <- if ("GeneSymbol" %in% colnames(anno_df)) "GeneSymbol" else "gene"

  if ("ftr" %in% colnames(anno_df)) {
    gene_pac_count <- anno_df %>%
      dplyr::filter(ftr == "3UTR") %>%
      dplyr::filter(!is.na(.data[[gene_col]])) %>%
      dplyr::group_by(.data[[gene_col]]) %>%
      dplyr::summarise(n_pacs = n(), .groups = "drop")
  } else {
    gene_pac_count <- anno_df %>%
      dplyr::filter(!is.na(.data[[gene_col]])) %>%
      dplyr::group_by(.data[[gene_col]]) %>%
      dplyr::summarise(n_pacs = n(), .groups = "drop")
  }

  pas_dist <- gene_pac_count %>%
    dplyr::mutate(pas_type = dplyr::case_when(
      n_pacs == 1 ~ "1 PAS",
      n_pacs == 2 ~ "2 PAS",
      n_pacs == 3 ~ "3 PAS",
      n_pacs >= 4 ~ "4+ PAS"
    )) %>%
    dplyr::group_by(pas_type) %>%
    dplyr::summarise(count = n(), .groups = "drop") %>%
    dplyr::mutate(study_id = study_id_val, comparison = comp_label, granularity = gran_label) %>%
    dplyr::select(study_id, comparison, granularity, pas_type, count)

  all_types <- c("1 PAS", "2 PAS", "3 PAS", "4+ PAS")
  missing_types <- setdiff(all_types, pas_dist$pas_type)
  if (length(missing_types) > 0) {
    pas_dist <- rbind(pas_dist, data.frame(
      study_id = rep(study_id_val, length(missing_types)),
      comparison = rep(comp_label, length(missing_types)),
      granularity = rep(gran_label, length(missing_types)),
      pas_type = missing_types,
      count = rep(0, length(missing_types))
    ))
  }
  pas_dist[order(match(pas_dist$pas_type, all_types)), ]
}

# 辅助: 对一个 PACds 对象按 comparison 循环
run_pas_dist_for_granularity <- function(pacds_obj, gran_label) {
  if (has_disease_comparison) {
    # 多分组: 按 disease_col 两两比较，ctrl 永远在右
    result_list <- list()
    for (pair in cond_pairs) {
      case_s <- pair[1]; ctrl_s <- pair[2]
      comp_label <- glue("{case_s}_vs_{ctrl_s}")
      comp_cells <- intersect(
        rownames(pacds_obj@colData)[pacds_obj@colData[[disease_col]] %in% pair],
        colnames(pacds_obj@counts))
      comp_counts <- pacds_obj@counts[, comp_cells, drop = FALSE]
      expressed_pacs <- rownames(comp_counts)[rowSums(comp_counts > 0) > 0]
      comp_anno <- pac_anno_df[rownames(pac_anno_df) %in% expressed_pacs, ]
      result_list[[comp_label]] <- calc_pas_dist(comp_anno, dataset_number, comp_label, gran_label)
    }
  } else {
    # 单分组: 展示全部 PAC 的整体统计，comparison = "All"
    all_cells <- intersect(rownames(pacds_obj@colData), colnames(pacds_obj@counts))
    all_counts <- pacds_obj@counts[, all_cells, drop = FALSE]
    expressed_pacs <- rownames(all_counts)[rowSums(all_counts > 0) > 0]
    all_anno <- pac_anno_df[rownames(pac_anno_df) %in% expressed_pacs, ]
    result_list <- list("All" = calc_pas_dist(all_anno, dataset_number, "All", gran_label))
  }
  do.call(rbind, result_list)
}

pas_dist <- dplyr::bind_rows(
  run_pas_dist_for_granularity(PACds_anno_child,  "child"),
  run_pas_dist_for_granularity(PACds_anno_parent, "parent")
)

output_file <- glue("{output_dir_db}/{dataset_number}_pas_distribution.csv")
write.csv(pas_dist, output_file, row.names = FALSE, quote = TRUE)
message(glue("✓ 保存: {basename(output_file)} ({nrow(pas_dist)} 行)"))

# ==============================================================================
# 7. global_scatter.csv — dPAS vs pPAS (按 std_Disease_State 两两比较)
#    新增: sample-level p_value (Wilcoxon/t.test/permutation)
# ==============================================================================
message(">>> [3/4] 生成 global_scatter.csv ...")

log2fc_thd <- opt$scatter_log2fc_thd

# --- 检测 sample 列 (用于 p_value 计算) ---
scatter_sample_col <- NULL
if (has_disease_comparison) {
  sample_candidates <- c("orig.ident", "sample", "Sample", "patient", "Patient", "donor", "Donor")
  found_sample <- sample_candidates[sample_candidates %in% colnames(seu@meta.data)]
  if (length(found_sample) > 0) {
    scatter_sample_col <- found_sample[1]
    message(glue("  p_value 计算使用 sample 列: {scatter_sample_col}"))
  } else {
    message("  警告: 未找到 sample 列，p_value 将使用 permutation test")
  }
}

# 辅助函数: 计算两组间的 dPAS/pPAS log2FC + sample-level p_value
calc_scatter <- function(counts_mat_pool, pd_info, ctrl_col, case_col, comparison_label,
                         counts_mat_sample = NULL, sample_to_disease = NULL) {
  if (!"pdWhich" %in% colnames(pd_info)) return(NULL)

  p_sites <- pd_info[pd_info$pdWhich == "P", ]
  d_sites <- pd_info[pd_info$pdWhich == "D", ]
  common_genes <- intersect(p_sites$gene, d_sites$gene)
  if (length(common_genes) == 0) return(NULL)

  # 确定 case/ctrl samples (用于 p_value)
  case_samples <- ctrl_samples <- NULL
  test_method  <- "none"
  if (!is.null(counts_mat_sample) && !is.null(sample_to_disease)) {
    case_samples <- names(sample_to_disease)[sample_to_disease == case_col]
    ctrl_samples <- names(sample_to_disease)[sample_to_disease == ctrl_col]
    case_samples <- intersect(case_samples, colnames(counts_mat_sample))
    ctrl_samples <- intersect(ctrl_samples, colnames(counts_mat_sample))
    n_case <- length(case_samples); n_ctrl <- length(ctrl_samples)
    if (n_case >= 3 && n_ctrl >= 3)      test_method <- "wilcox"
    else if (n_case >= 2 && n_ctrl >= 2) test_method <- "t.test"
    else                                  test_method <- "permutation"
    message(glue("    {comparison_label}: Case={n_case}, Ctrl={n_ctrl} samples → {test_method}"))
  }

  scatter_list <- lapply(common_genes, function(g) {
    p_idx <- rownames(p_sites[p_sites$gene == g, ])[1]
    d_idx <- rownames(d_sites[d_sites$gene == g, ])[1]
    if (is.na(p_idx) || is.na(d_idx)) return(NULL)
    if (!(p_idx %in% rownames(counts_mat_pool)) || !(d_idx %in% rownames(counts_mat_pool))) return(NULL)
    if (!(ctrl_col %in% colnames(counts_mat_pool)) || !(case_col %in% colnames(counts_mat_pool))) return(NULL)

    gene_symbol <- if ("GeneSymbol" %in% colnames(pd_info)) pd_info[p_idx, "GeneSymbol"] else g

    # 全局 pool 的 log2FC (散点图坐标)
    log2_dpas_val <- log2((counts_mat_pool[d_idx, case_col] + 1) / (counts_mat_pool[d_idx, ctrl_col] + 1))
    log2_ppas_val <- log2((counts_mat_pool[p_idx, case_col] + 1) / (counts_mat_pool[p_idx, ctrl_col] + 1))

    # Sample-level p_value (基于 PDUI)
    p_val <- NA_real_
    if (test_method != "none" && d_idx %in% rownames(counts_mat_sample) && p_idx %in% rownames(counts_mat_sample)) {
      d_case <- counts_mat_sample[d_idx, case_samples]
      d_ctrl <- counts_mat_sample[d_idx, ctrl_samples]
      p_case <- counts_mat_sample[p_idx, case_samples]
      p_ctrl <- counts_mat_sample[p_idx, ctrl_samples]
      pdui_case <- d_case / (p_case + d_case)
      pdui_ctrl <- d_ctrl / (p_ctrl + d_ctrl)
      pdui_case[is.nan(pdui_case)] <- NA
      pdui_ctrl[is.nan(pdui_ctrl)] <- NA
      pdui_case <- pdui_case[!is.na(pdui_case)]
      pdui_ctrl <- pdui_ctrl[!is.na(pdui_ctrl)]

      if (length(pdui_case) >= 2 && length(pdui_ctrl) >= 2 &&
          sd(c(pdui_case, pdui_ctrl), na.rm = TRUE) > 0) {
        p_val <- tryCatch({
          if (test_method == "wilcox") {
            wilcox.test(pdui_case, pdui_ctrl, exact = FALSE)$p.value
          } else if (test_method == "t.test") {
            t.test(pdui_case, pdui_ctrl)$p.value
          } else {
            obs_diff <- mean(pdui_case) - mean(pdui_ctrl)
            all_vals <- c(pdui_case, pdui_ctrl)
            n1 <- length(pdui_case)
            set.seed(42 + which(common_genes == g))
            perm_diffs <- replicate(1000, {
              idx <- sample(length(all_vals), n1)
              mean(all_vals[idx]) - mean(all_vals[-idx])
            })
            (sum(abs(perm_diffs) >= abs(obs_diff)) + 1) / 1001
          }
        }, error = function(e) NA_real_)
      }
    }

    data.frame(gene_symbol = gene_symbol, log2_dpas = log2_dpas_val,
               log2_ppas = log2_ppas_val, p_value = p_val, stringsAsFactors = FALSE)
  })

  scatter_df <- do.call(rbind, scatter_list[!sapply(scatter_list, is.null)])
  if (is.null(scatter_df) || nrow(scatter_df) == 0) return(NULL)

  scatter_df %>%
    dplyr::mutate(
      comparison = comparison_label,
      group = dplyr::case_when(
        log2_dpas > log2fc_thd & log2_ppas < -log2fc_thd ~ "Longer",
        log2_dpas < -log2fc_thd & log2_ppas > log2fc_thd ~ "Shorter",
        TRUE ~ "No Diff"
      ),
      significance = (group != "No Diff")
    )
}

scatter_all <- list()

if (has_disease_comparison) {
  # 全局 pool (散点图坐标)
  PACds_PD@colData[[disease_col]] <- as.character(PACds_PD@colData[[disease_col]])
  PACds_disease <- subsetPACds(PACds_PD, group = disease_col, pool = TRUE)
  counts_mat_pool <- as.matrix(PACds_disease@counts)
  pd_info <- PACds_disease@anno

  # Sample-level pseudobulk (p_value 计算)
  counts_mat_sample <- NULL
  sample_to_disease <- NULL
  if (!is.null(scatter_sample_col)) {
    PACds_PD_tmp <- PACds_PD
    PACds_PD_tmp@colData[[scatter_sample_col]] <- as.character(PACds_PD_tmp@colData[[scatter_sample_col]])
    PACds_sample <- subsetPACds(PACds_PD_tmp, group = scatter_sample_col, pool = TRUE)
    counts_mat_sample <- as.matrix(PACds_sample@counts)
    # 建立 sample -> disease 映射
    meta_tmp <- seu@meta.data
    sample_disease_df <- data.frame(
      sample_id     = as.character(meta_tmp[[scatter_sample_col]]),
      disease_state = as.character(meta_tmp[[disease_col]]),
      stringsAsFactors = FALSE
    ) %>% dplyr::distinct() %>% dplyr::group_by(sample_id) %>% dplyr::slice(1) %>% dplyr::ungroup()
    sample_to_disease <- setNames(sample_disease_df$disease_state, sample_disease_df$sample_id)
  }

  for (pair in cond_pairs) {
    case_state <- pair[1]; ctrl_state <- pair[2]
    comp_label <- glue("{case_state}_vs_{ctrl_state}")
    scatter_df <- calc_scatter(counts_mat_pool, pd_info, ctrl_state, case_state, comp_label,
                               counts_mat_sample, sample_to_disease)
    if (!is.null(scatter_df)) scatter_all[[comp_label]] <- scatter_df
  }
} else {
  # 单分组时无法做疾病组别间比较，输出空表（与 go_enrichment 行为一致）
  message(">>> 疾病状态只有1个，global_scatter 输出空表")
}

if (length(scatter_all) > 0) {
  global_scatter <- do.call(rbind, scatter_all) %>%
    dplyr::mutate(study_id = dataset_number) %>%
    dplyr::group_by(comparison) %>%
    dplyr::mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
    dplyr::ungroup() %>%
    dplyr::select(study_id, gene_symbol, log2_dpas, log2_ppas, comparison, group, significance, p_value, p_adj)
} else {
  message(">>> global_scatter 无数据，输出空表")
  global_scatter <- data.frame(
    study_id = character(), gene_symbol = character(),
    log2_dpas = numeric(), log2_ppas = numeric(),
    comparison = character(), group = character(),
    significance = logical(), p_value = numeric(), p_adj = numeric()
  )
}

output_file <- glue("{output_dir_db}/{dataset_number}_global_scatter.csv")
write.csv(global_scatter, output_file, row.names = FALSE, quote = TRUE)
n_with_pval <- sum(!is.na(global_scatter$p_value))
message(glue("✓ 保存: {basename(output_file)} ({nrow(global_scatter)} 行, {n_with_pval} 有 p_value)"))

# ==============================================================================
# 8. go_enrichment.csv — 功能富集 (GO_BP / KEGG / Reactome)
#    - comparison: 疾病/组别之间的比较 (std_Disease_State)，非细胞类型比较
#    - modality: "APA"
#    - category: Shorter / Longer / Both
#    - enrichment_type: GO_BP / KEGG / Reactome
# ==============================================================================
# ==============================================================================
# 8. go_enrichment.csv — compareCluster 功能富集 (GO_BP / KEGG / Reactome)
#    modality = APA: 按细胞类型分组的 Shorter/Longer 基因（多分组）或 marker PAC 基因（单分组）
#    modality = RNA: 按细胞类型分组的 Disease vs Normal 上调基因（多分组）或 marker 基因（单分组）
# ==============================================================================
message(">>> [4/4] 生成 go_enrichment.csv ...")

suppressPackageStartupMessages({
  if (has_clusterprofiler) library(clusterProfiler)
  has_reactome <- requireNamespace("ReactomePA", quietly = TRUE)
  if (has_reactome) library(ReactomePA)
})
if (!has_clusterprofiler) message(">>> 警告: clusterProfiler 未安装，富集将输出空表")

kegg_cache_file <- "/s1/SHARE/03_scHDAPA/scripts/gsm_analysis/kegg_hsa_cache.rds"
load_kegg_hsa <- function() {
  if (file.exists(kegg_cache_file)) {
    cache <- readRDS(kegg_cache_file)
    if (all(c("term2gene", "term2name") %in% names(cache))) return(cache)
  }
  if (!has_clusterprofiler) return(NULL)
  message(">>> 本地 KEGG cache 不存在，在线下载一次 KEGG hsa 注释...")
  link <- clusterProfiler:::download_KEGG("hsa", "KEGG", "kegg")
  cache <- list(term2gene = link$KEGGPATHID2EXTID,
                term2name = link$KEGGPATHID2NAME)
  dir.create(dirname(kegg_cache_file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(cache, kegg_cache_file)
  cache
}
kegg_hsa <- tryCatch(load_kegg_hsa(), error = function(e) {
  message(glue(">>> 警告: KEGG cache 不可用: {e$message}"))
  NULL
})

# ------------------------------------------------------------------------------
# 辅助: Symbol -> Entrez
# ------------------------------------------------------------------------------
symbols_to_entrez <- function(genes) {
  if (length(genes) == 0) return(character(0))
  ids <- tryCatch(
    mapIds(org.Hs.eg.db, keys = genes, column = "ENTREZID",
           keytype = "SYMBOL", multiVals = "first"),
    error = function(e) NULL)
  if (is.null(ids)) return(character(0))
  ids[!is.na(ids)]
}

# ------------------------------------------------------------------------------
# 辅助: 对 named list of gene vectors 跑 compareCluster，返回整理好的 data.frame
# ------------------------------------------------------------------------------
run_compare_cluster <- function(gene_list, comp_label, cat_label, modality_label,
                                 gran_label, top_n, pval_cutoff) {
  gene_list <- gene_list[sapply(gene_list, length) >= 5]
  if (length(gene_list) == 0) return(NULL)

  results <- list()

  # --- GO_BP ---
  if (has_clusterprofiler) {
    cc_go <- tryCatch({
      clusterProfiler::compareCluster(
        geneClusters  = gene_list,
        fun           = "enrichGO",
        OrgDb         = org.Hs.eg.db,
        ont           = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff  = pval_cutoff,
        readable      = TRUE
      )
    }, error = function(e) { message(glue::glue("  compareCluster GO_BP 失败: {e$message}")); NULL })

    if (!is.null(cc_go) && nrow(as.data.frame(cc_go)) > 0) {
      results[["GO_BP"]] <- as.data.frame(cc_go) %>%
        dplyr::arrange(p.adjust) %>%
        dplyr::group_by(Cluster) %>%
        dplyr::slice_head(n = top_n) %>%
        dplyr::ungroup() %>%
        dplyr::transmute(
          cell_type = as.character(Cluster),
          term_name = Description,
          p_value   = p.adjust,
          gene_count = Count,
          enrichment_type = "GO_BP"
        )
    }
  }

  # --- KEGG ---
  if (has_clusterprofiler && !is.null(kegg_hsa)) {
    kegg_rows <- list()
    for (cluster_name in names(gene_list)) {
      kegg <- tryCatch({
        clusterProfiler::enricher(
          gene = gene_list[[cluster_name]],
          TERM2GENE = kegg_hsa$term2gene,
          TERM2NAME = kegg_hsa$term2name,
          pvalueCutoff = pval_cutoff
        )
      }, error = function(e) { message(glue::glue("  KEGG enricher 失败 ({cluster_name}): {e$message}")); NULL })

      if (!is.null(kegg) && nrow(as.data.frame(kegg)) > 0) {
        kegg_rows[[cluster_name]] <- as.data.frame(kegg) %>%
          dplyr::arrange(p.adjust) %>%
          dplyr::slice_head(n = top_n) %>%
          dplyr::transmute(
            cell_type = as.character(cluster_name),
            term_name = Description,
            p_value   = p.adjust,
            gene_count = Count,
            enrichment_type = "KEGG"
          )
      }
    }
    if (length(kegg_rows) > 0) results[["KEGG"]] <- dplyr::bind_rows(kegg_rows)
  }

  if (length(results) == 0) return(NULL)
  do.call(rbind, results) %>%
    dplyr::mutate(comparison = comp_label, category = cat_label,
                  modality = modality_label, granularity = gran_label)
}

# ------------------------------------------------------------------------------
# APA 模态基因集构建
# ------------------------------------------------------------------------------
build_apa_gene_list <- function(scatter_df, celltype_col, cat_label) {
  # scatter_df 需要有 gene_symbol, group, celltype 列
  if (!("celltype" %in% colnames(scatter_df))) return(list())
  if (cat_label == "Both") {
    sub_df <- scatter_df %>% dplyr::filter(group %in% c("Shorter", "Longer"))
  } else {
    sub_df <- scatter_df %>% dplyr::filter(group == cat_label)
  }
  if (nrow(sub_df) == 0) return(list())
  gene_list <- split(sub_df$gene_symbol, sub_df[[celltype_col]])
  lapply(gene_list, function(g) symbols_to_entrez(unique(g)))
}

# ------------------------------------------------------------------------------
# RNA 模态基因集构建（多分组: Disease vs Normal per cell type）
# ------------------------------------------------------------------------------
build_rna_disease_gene_list <- function(seu_obj, celltype_col, disease_col,
                                         case_state, ctrl_state,
                                         logfc_thd, pct_thd) {
  cell_types <- unique(seu_obj@meta.data[[celltype_col]])
  gene_list  <- list()

  for (ct in cell_types) {
    ct_cells <- rownames(seu_obj@meta.data)[seu_obj@meta.data[[celltype_col]] == ct]
    case_cells <- ct_cells[seu_obj@meta.data[ct_cells, disease_col] == case_state]
    ctrl_cells <- ct_cells[seu_obj@meta.data[ct_cells, disease_col] == ctrl_state]
    if (length(case_cells) < 3 || length(ctrl_cells) < 3) next

    markers <- tryCatch({
      Seurat::FindMarkers(
        seu_obj,
        ident.1    = case_cells,
        ident.2    = ctrl_cells,
        group.by   = NULL,
        only.pos   = TRUE,
        min.pct    = pct_thd,
        logfc.threshold = logfc_thd,
        verbose    = FALSE
      )
    }, error = function(e) { message(glue("  RNA FindMarkers 失败 ({ct}): {e$message}")); NULL })

    if (!is.null(markers) && nrow(markers) > 0) {
      genes <- rownames(markers)
      entrez <- symbols_to_entrez(genes)
      if (length(entrez) >= 5) gene_list[[ct]] <- entrez
    }
  }
  gene_list
}

# ------------------------------------------------------------------------------
# RNA 模态基因集构建（单分组: marker genes per cell type）
# ------------------------------------------------------------------------------
build_rna_marker_gene_list <- function(seu_obj, celltype_col, logfc_thd, pct_thd) {
  Seurat::Idents(seu_obj) <- seu_obj@meta.data[[celltype_col]]
  markers <- tryCatch({
    Seurat::FindAllMarkers(
      seu_obj,
      only.pos        = TRUE,
      min.pct         = pct_thd,
      logfc.threshold = logfc_thd,
      verbose         = FALSE
    )
  }, error = function(e) { message(glue("  RNA FindAllMarkers 失败: {e$message}")); NULL })

  if (is.null(markers) || nrow(markers) == 0) return(list())
  gene_list <- split(markers$gene, markers$cluster)
  lapply(gene_list, function(g) symbols_to_entrez(unique(g)))
}

# ------------------------------------------------------------------------------
# APA 模态基因集构建（单分组: marker PAC 基因 per cell type）
# 用每个细胞类型 pool 后与其他细胞类型比较的高表达 PAC 基因
# ------------------------------------------------------------------------------
build_apa_marker_gene_list <- function(pacds_pd, celltype_col) {
  if (!celltype_col %in% colnames(pacds_pd@colData)) return(list())
  cell_types <- unique(pacds_pd@colData[[celltype_col]])
  gene_list  <- list()

  pd_anno <- as.data.frame(pacds_pd@anno)
  gene_col <- if ("GeneSymbol" %in% colnames(pd_anno)) "GeneSymbol" else "gene"

  for (ct in cell_types) {
    ct_cells    <- rownames(pacds_pd@colData)[pacds_pd@colData[[celltype_col]] == ct]
    other_cells <- rownames(pacds_pd@colData)[pacds_pd@colData[[celltype_col]] != ct]
    ct_cells    <- intersect(ct_cells,    colnames(pacds_pd@counts))
    other_cells <- intersect(other_cells, colnames(pacds_pd@counts))
    if (length(ct_cells) < 3 || length(other_cells) < 3) next

    ct_mean    <- Matrix::rowMeans(pacds_pd@counts[, ct_cells,    drop = FALSE])
    other_mean <- Matrix::rowMeans(pacds_pd@counts[, other_cells, drop = FALSE])
    log2fc     <- log2((ct_mean + 1) / (other_mean + 1))
    top_pacs   <- names(sort(log2fc, decreasing = TRUE))[1:min(200, length(log2fc))]
    top_genes  <- unique(pd_anno[top_pacs, gene_col])
    top_genes  <- top_genes[!is.na(top_genes)]
    entrez     <- symbols_to_entrez(top_genes)
    if (length(entrez) >= 5) gene_list[[ct]] <- entrez
  }
  gene_list
}

# ------------------------------------------------------------------------------
# 主逻辑：构建所有富集结果
# ------------------------------------------------------------------------------
enrich_results_all <- list()

# 加载 RNA Seurat 对象
rna_seu_file <- glue("{output_dir_rna}/seu_annotated_AI_{dataset_number}.qs")
seu_rna <- NULL
if (file.exists(rna_seu_file)) {
  message(">>> 加载 RNA Seurat 对象用于富集分析...")
  seu_rna <- tryCatch(qread(rna_seu_file), error = function(e) {
    message(glue("  RNA Seurat 加载失败: {e$message}")); NULL })
} else {
  message(glue(">>> 警告: RNA Seurat 对象不存在: {rna_seu_file}"))
}

pval_cutoff <- opt$go_pvalue
top_n       <- opt$go_top_n
logfc_thd   <- opt$rna_marker_logfc
pct_thd     <- opt$rna_marker_pct

# 用于 APA 的 global_scatter 需要加 celltype 列
# 通过 PACds_PD 的 colData 把每个 PAC 对应的细胞类型信息关联到基因
# 这里用 parent 粒度做 APA 富集（与 pac_stats 一致）
if (has_disease_comparison && nrow(global_scatter) > 0) {
  # --- 多分组 APA (child + parent 两个粒度) ---
  message(">>> 构建 APA 多分组基因集 (compareCluster)...")
  comparisons_gs <- unique(global_scatter$comparison)

  for (comp in comparisons_gs) {
    pair <- strsplit(comp, "_vs_")[[1]]
    if (length(pair) != 2) next
    case_state <- pair[1]; ctrl_state <- pair[2]

    for (gran in c("child", "parent")) {
      pacds_use  <- if (gran == "child") PACds_PD_child  else PACds_PD_parent
      ct_col_use <- if (gran == "child") child_col       else parent_col

      case_cells <- rownames(pacds_use@colData)[pacds_use@colData[[disease_col]] == case_state]
      ctrl_cells <- rownames(pacds_use@colData)[pacds_use@colData[[disease_col]] == ctrl_state]
      case_cells <- intersect(case_cells, colnames(pacds_use@counts))
      ctrl_cells <- intersect(ctrl_cells, colnames(pacds_use@counts))
      if (length(case_cells) < 3 || length(ctrl_cells) < 3) next

      pd_anno_df2 <- as.data.frame(pacds_use@anno)
      gene_col2   <- if ("GeneSymbol" %in% colnames(pd_anno_df2)) "GeneSymbol" else "gene"
      cell_types_apa <- unique(pacds_use@colData[[ct_col_use]])

      for (cat_label in c("Shorter", "Longer", "Both")) {
        gene_list_apa <- list()
        for (ct in cell_types_apa) {
          ct_case <- intersect(case_cells,
            rownames(pacds_use@colData)[pacds_use@colData[[ct_col_use]] == ct])
          ct_ctrl <- intersect(ctrl_cells,
            rownames(pacds_use@colData)[pacds_use@colData[[ct_col_use]] == ct])
          if (length(ct_case) < 3 || length(ct_ctrl) < 3) next

          ct_case_mean <- Matrix::rowMeans(pacds_use@counts[, ct_case, drop = FALSE])
          ct_ctrl_mean <- Matrix::rowMeans(pacds_use@counts[, ct_ctrl, drop = FALSE])
          log2fc_ct    <- log2((ct_case_mean + 1) / (ct_ctrl_mean + 1))

          sel_pacs <- if (cat_label == "Shorter") {
            names(log2fc_ct)[log2fc_ct < -opt$scatter_log2fc_thd]
          } else if (cat_label == "Longer") {
            names(log2fc_ct)[log2fc_ct >  opt$scatter_log2fc_thd]
          } else {
            names(log2fc_ct)[abs(log2fc_ct) > opt$scatter_log2fc_thd]
          }

          if (length(sel_pacs) == 0) next
          genes_ct <- unique(pd_anno_df2[sel_pacs, gene_col2])
          genes_ct <- genes_ct[!is.na(genes_ct)]
          entrez   <- symbols_to_entrez(genes_ct)
          if (length(entrez) >= 5) gene_list_apa[[ct]] <- entrez
        }

        res <- run_compare_cluster(gene_list_apa, comp, cat_label, "APA", gran, top_n, pval_cutoff)
        if (!is.null(res)) enrich_results_all[[paste("APA", gran, comp, cat_label)]] <- res
      }
    }
  }

  # --- 多分组 RNA (child + parent 两个粒度) ---
  if (!is.null(seu_rna)) {
    message(">>> 构建 RNA 多分组基因集 (compareCluster)...")
    for (comp in comparisons_gs) {
      pair <- strsplit(comp, "_vs_")[[1]]
      if (length(pair) != 2) next
      case_state <- pair[1]; ctrl_state <- pair[2]

      for (gran in c("child", "parent")) {
        ct_col_rna <- if (gran == "child") child_col else parent_col
        gene_list_rna <- build_rna_disease_gene_list(
          seu_rna, ct_col_rna, disease_col, case_state, ctrl_state, logfc_thd, pct_thd)
        res <- run_compare_cluster(gene_list_rna, comp, comp, "RNA", gran, top_n, pval_cutoff)
        if (!is.null(res)) enrich_results_all[[paste("RNA", gran, comp)]] <- res
      }
    }
  }

} else {
  # --- 单分组 APA marker (child + parent) ---
  message(">>> 单分组: 构建 APA marker 基因集 (compareCluster)...")
  for (gran in c("child", "parent")) {
    pacds_use  <- if (gran == "child") PACds_PD_child  else PACds_PD_parent
    ct_col_use <- if (gran == "child") child_col       else parent_col
    gene_list_apa <- build_apa_marker_gene_list(pacds_use, ct_col_use)
    res <- run_compare_cluster(gene_list_apa, "All", "Marker", "APA", gran, top_n, pval_cutoff)
    if (!is.null(res)) enrich_results_all[[paste("APA_marker", gran)]] <- res
  }

  # --- 单分组 RNA marker (child + parent) ---
  if (!is.null(seu_rna)) {
    message(">>> 单分组: 构建 RNA marker 基因集 (compareCluster)...")
    for (gran in c("child", "parent")) {
      ct_col_rna <- if (gran == "child") child_col else parent_col
      gene_list_rna <- build_rna_marker_gene_list(seu_rna, ct_col_rna, logfc_thd, pct_thd)
      res <- run_compare_cluster(gene_list_rna, "All", "Marker", "RNA", gran, top_n, pval_cutoff)
      if (!is.null(res)) enrich_results_all[[paste("RNA_marker", gran)]] <- res
    }
  }
}

if (length(enrich_results_all) > 0) {
  go_enrichment <- do.call(rbind, enrich_results_all) %>%
    dplyr::mutate(study_id = dataset_number) %>%
    dplyr::select(study_id, modality, granularity, enrichment_type, cell_type,
                  term_name, p_value, gene_count, comparison, category)
} else {
  message(">>> 无显著富集结果，输出空表")
  go_enrichment <- data.frame(
    study_id = character(), modality = character(), granularity = character(),
    enrichment_type = character(), cell_type = character(),
    term_name = character(), p_value = numeric(),
    gene_count = integer(), comparison = character(), category = character()
  )
}

output_file <- glue("{output_dir_db}/{dataset_number}_go_enrichment.csv")
write.csv(go_enrichment, output_file, row.names = FALSE, quote = TRUE)
message(glue("✓ 保存: {basename(output_file)} ({nrow(go_enrichment)} 行)"))

# ==============================================================================
# 9. 完成
# ==============================================================================
cat(paste0("\n", strrep("=", 60), "\n"))
cat("✓ Cell Type Specificity CSV 导出完成！\n")
cat(paste0(strrep("=", 60), "\n"))
cat(glue("输出目录: {output_dir_db}\n\n"))
cat("生成的文件:\n")
cat(glue("  1. {dataset_number}_pac_stats.csv      (cell_type = {opt$celltype_column})\n"))
cat(glue("  2. {dataset_number}_pas_distribution.csv\n"))
cat(glue("  3. {dataset_number}_global_scatter.csv  (comparison = {disease_col})\n"))
cat(glue("  4. {dataset_number}_go_enrichment.csv   (modality=APA/RNA, enrichment_type=GO_BP/KEGG/Reactome, cell_type, comparison)\n"))
cat("\n")
