#!/usr/bin/env Rscript
# ==============================================================================
# 04b_add_scatter_pvalue.R
# 为 global_scatter.csv 添加 p_value 列
#
# 策略:
#   1. 加载 PACds_PD 对象 + Seurat 对象
#   2. 按 [sample × disease_state] 做 pseudobulk (对每个 PAC 位点求和)
#   3. 对每个基因的 Distal/Proximal PAC，计算 sample-level 的 log2FC
#   4. 用 Wilcoxon rank-sum test 比较 Case vs Control 的 sample-level log2FC
#   5. 保留原有 log2_dpas/log2_ppas (全局 pool 的值，用于散点图坐标)
#   6. 新增 p_value 列 (sample-level 统计检验)
#
# 降级策略:
#   - 若每组 sample 数 >= 3: Wilcoxon rank-sum test
#   - 若每组 sample 数 >= 2 但 < 3: t.test (近似)
#   - 若每组 sample 数 < 2 (即只有 1 个 sample per group): 
#     使用 permutation test (随机打乱细胞的 disease 标签 1000 次)
#
# 用法:
#   Rscript 04b_add_scatter_pvalue.R --dataset GSE111896
#   Rscript 04b_add_scatter_pvalue.R --dataset GSE111896 --sample_column orig.ident
#
# 批量:
#   for gse in GSE111896 GSE117824 ...; do
#     Rscript 04b_add_scatter_pvalue.R --dataset $gse
#   done
# ==============================================================================

# --- 0. lib_path 预处理 ---
raw_args <- commandArgs(trailingOnly = TRUE)
if ("--lib_path" %in% raw_args) {
  idx <- which(raw_args == "--lib_path") + 1
  if (idx <= length(raw_args)) .libPaths(c(raw_args[idx], .libPaths()))
}

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option(c("--lib_path"),        type = "character", default = NULL),
  make_option(c("-d", "--dataset"),    type = "character", default = "GSE111896"),
  make_option(c("-w", "--workdir"),    type = "character",
              default = "/s1/SHARE/03_scHDAPA/analysis"),
  make_option(c("--output_dir"),      type = "character", default = ""),
  make_option(c("--disease_column"),  type = "character", default = "std_Disease_State"),
  make_option(c("--sample_column"),   type = "character", default = "orig.ident"),
  make_option(c("--scatter_log2fc_thd"), type = "numeric", default = 1.0),
  make_option(c("--n_perm"),          type = "integer",   default = 1000L,
              help = "Permutation 次数 (降级模式) [default: %default]"),
  make_option(c("--min_cells_per_sample"), type = "integer", default = 5L,
              help = "每个 sample 最少细胞数 [default: %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))
if (opt$output_dir == "") {
  opt$output_dir <- sprintf("%s/%s/outputs/database", opt$workdir, opt$dataset)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(glue)
  library(qs)
  library(movAPA)
  library(Seurat)
  library(Matrix)
})

dataset_number <- opt$dataset
message(glue("\n{'='|>strrep(60)}"))
message(glue("Add p_value to global_scatter: {dataset_number}"))
message(glue("{'='|>strrep(60)}\n"))

# ==============================================================================
# 1. 加载数据
# ==============================================================================
base_dir       <- glue("{opt$workdir}/{dataset_number}")
output_dir_apa <- glue("{base_dir}/outputs/apa")
output_dir_db  <- opt$output_dir

seu_file <- glue("{output_dir_apa}/AllCellType_smartRUD_PolyA_Counts_{dataset_number}.qs")
pd_file  <- glue("{output_dir_apa}/AllCellType_scAPAtrapds3UTR_PD_{dataset_number}.qs")

if (!file.exists(seu_file)) stop(glue("Seurat 对象不存在: {seu_file}"))
if (!file.exists(pd_file))  stop(glue("PD 对象不存在: {pd_file}"))

seu <- qread(seu_file)
PACds_PD <- qread(pd_file)
message(glue(">>> Seurat: {ncol(seu)} cells | PD: {nrow(PACds_PD@counts)} PACs x {ncol(PACds_PD@counts)} cells"))

# ==============================================================================
# 2. 同步细胞 + 获取 meta
# ==============================================================================
common_cells <- intersect(colnames(seu), colnames(PACds_PD@counts))
message(glue(">>> 共有细胞: {length(common_cells)}"))
seu <- seu[, common_cells]
PACds_PD@counts  <- PACds_PD@counts[, common_cells]
PACds_PD@colData <- seu@meta.data[common_cells, ]

meta <- seu@meta.data[common_cells, ]

# --- 检查 disease_column ---
disease_col <- opt$disease_column
if (!disease_col %in% colnames(meta)) {
  stop(glue("disease_column '{disease_col}' 不存在于 meta.data"))
}
disease_states <- unique(as.character(meta[[disease_col]]))
if (length(disease_states) < 2) {
  message(">>> 只有单分组，无需计算 p_value，保持原文件不变")
  quit(save = "no", status = 0)
}
message(glue(">>> Disease states: {paste(disease_states, collapse = ' | ')}"))

# --- 检查 sample_column ---
sample_col <- opt$sample_column
if (!sample_col %in% colnames(meta)) {
  message(glue("  警告: sample_column '{sample_col}' 不存在，尝试常见列名..."))
  candidates <- c("orig.ident", "sample", "Sample", "patient", "Patient", "donor", "Donor")
  found <- candidates[candidates %in% colnames(meta)]
  if (length(found) > 0) {
    sample_col <- found[1]
    message(glue("  使用 '{sample_col}' 作为 sample 列"))
  } else {
    message("  未找到 sample 列，将用 disease_column 作为 sample 代理（permutation 模式）")
    sample_col <- disease_col
  }
}

# ==============================================================================
# 3. 构建 cond_pairs (与 04 脚本一致)
# ==============================================================================
ctrl_pattern    <- "^(normal|control|healthy|ctrl|wt|wild.?type)$"
ctrl_candidates <- disease_states[grepl(ctrl_pattern, disease_states, ignore.case = TRUE)]
all_pairs_pre   <- combn(sort(disease_states), 2, simplify = FALSE)
cond_pairs <- lapply(all_pairs_pre, function(pair) {
  if (pair[2] %in% ctrl_candidates && !pair[1] %in% ctrl_candidates) c(pair[1], pair[2])
  else if (pair[1] %in% ctrl_candidates && !pair[2] %in% ctrl_candidates) c(pair[2], pair[1])
  else c(pair[1], pair[2])
})

# ==============================================================================
# 4. 计算全局 pool 的 log2FC (保持与原脚本一致的散点图坐标)
# ==============================================================================
message(">>> 计算全局 pool log2FC (散点图坐标)...")

PACds_PD@colData[[disease_col]] <- as.character(PACds_PD@colData[[disease_col]])
PACds_disease <- subsetPACds(PACds_PD, group = disease_col, pool = TRUE)
counts_mat_pool <- as.matrix(PACds_disease@counts)
pd_info <- PACds_disease@anno

log2fc_thd <- opt$scatter_log2fc_thd

# ==============================================================================
# 5. 按 sample 做 pseudobulk (不 pool，保留 sample 粒度)
# ==============================================================================
message(">>> 按 sample 做 pseudobulk...")

# 创建 sample-level 的 PACds: group = sample_col, pool = TRUE
PACds_PD_sample <- PACds_PD
PACds_PD_sample@colData[[sample_col]] <- as.character(PACds_PD_sample@colData[[sample_col]])
PACds_sample <- subsetPACds(PACds_PD_sample, group = sample_col, pool = TRUE)
counts_mat_sample <- as.matrix(PACds_sample@counts)

# 建立 sample -> disease_state 映射
sample_disease_map <- meta %>%
  dplyr::mutate(sample_id = as.character(.data[[sample_col]]),
                disease_state = as.character(.data[[disease_col]])) %>%
  dplyr::select(sample_id, disease_state) %>%
  dplyr::distinct()

# 去重 (一个 sample 可能有多个 disease_state 标签，取众数)
sample_disease_map <- sample_disease_map %>%
  dplyr::group_by(sample_id) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

sample_to_disease <- setNames(sample_disease_map$disease_state, sample_disease_map$sample_id)

message(glue(">>> Pseudobulk 矩阵: {nrow(counts_mat_sample)} PACs x {ncol(counts_mat_sample)} samples"))
message(glue(">>> Sample-disease 映射: {length(sample_to_disease)} samples"))

# ==============================================================================
# 6. 对每个 comparison 计算 p_value
# ==============================================================================
message(">>> 计算 sample-level p_value...")

calc_scatter_with_pvalue <- function(counts_mat_pool, counts_mat_sample,
                                     pd_info, sample_to_disease,
                                     case_state, ctrl_state, comparison_label) {
  if (!"pdWhich" %in% colnames(pd_info)) return(NULL)

  p_sites <- pd_info[pd_info$pdWhich == "P", ]
  d_sites <- pd_info[pd_info$pdWhich == "D", ]
  common_genes <- intersect(p_sites$gene, d_sites$gene)
  if (length(common_genes) == 0) return(NULL)

  # 获取 case/ctrl 的 sample 列表
  case_samples <- names(sample_to_disease)[sample_to_disease == case_state]
  ctrl_samples <- names(sample_to_disease)[sample_to_disease == ctrl_state]
  case_samples <- intersect(case_samples, colnames(counts_mat_sample))
  ctrl_samples <- intersect(ctrl_samples, colnames(counts_mat_sample))

  n_case <- length(case_samples)
  n_ctrl <- length(ctrl_samples)
  message(glue("  {comparison_label}: Case={n_case} samples, Ctrl={n_ctrl} samples"))

  # 确定检验方法
  if (n_case >= 3 && n_ctrl >= 3) {
    test_method <- "wilcox"
  } else if (n_case >= 2 && n_ctrl >= 2) {
    test_method <- "t.test"
  } else {
    test_method <- "permutation"
  }
  message(glue("  检验方法: {test_method}"))

  scatter_list <- lapply(common_genes, function(g) {
    p_idx <- rownames(p_sites[p_sites$gene == g, ])[1]
    d_idx <- rownames(d_sites[d_sites$gene == g, ])[1]
    if (is.na(p_idx) || is.na(d_idx)) return(NULL)
    if (!(p_idx %in% rownames(counts_mat_pool)) || !(d_idx %in% rownames(counts_mat_pool))) return(NULL)
    if (!(ctrl_state %in% colnames(counts_mat_pool)) || !(case_state %in% colnames(counts_mat_pool))) return(NULL)

    gene_symbol <- if ("GeneSymbol" %in% colnames(pd_info)) pd_info[p_idx, "GeneSymbol"] else g

    # Distal- and proximal-count log2 fold changes (pseudocount 1).
    # log2_dpas is NOT log2[(D/P)_case / (D/P)_ctrl]. Fig. 4A plots log2_dpas.
    # Lengthening: log2_dpas > 1 and log2_ppas < -1. Shortening is the opposite pair of inequalities.
    log2_dpas_val <- log2((counts_mat_pool[d_idx, case_state] + 1) / (counts_mat_pool[d_idx, ctrl_state] + 1))
    log2_ppas_val <- log2((counts_mat_pool[p_idx, case_state] + 1) / (counts_mat_pool[p_idx, ctrl_state] + 1))

    # --- Sample-level p_value ---
    p_val <- NA_real_

    if (d_idx %in% rownames(counts_mat_sample)) {
      d_case_vals <- counts_mat_sample[d_idx, case_samples]
      d_ctrl_vals <- counts_mat_sample[d_idx, ctrl_samples]

      # 使用 PDUI 而非 raw count: PDUI = D / (P + D)
      if (p_idx %in% rownames(counts_mat_sample)) {
        p_case_vals <- counts_mat_sample[p_idx, case_samples]
        p_ctrl_vals <- counts_mat_sample[p_idx, ctrl_samples]

        pdui_case <- d_case_vals / (p_case_vals + d_case_vals)
        pdui_ctrl <- d_ctrl_vals / (p_ctrl_vals + d_ctrl_vals)

        # 处理 0/0 = NaN
        pdui_case[is.nan(pdui_case)] <- NA
        pdui_ctrl[is.nan(pdui_ctrl)] <- NA
        pdui_case <- pdui_case[!is.na(pdui_case)]
        pdui_ctrl <- pdui_ctrl[!is.na(pdui_ctrl)]

        if (length(pdui_case) >= 2 && length(pdui_ctrl) >= 2) {
          # 检查是否有方差
          if (sd(c(pdui_case, pdui_ctrl), na.rm = TRUE) > 0) {
            p_val <- tryCatch({
              if (test_method == "wilcox") {
                wilcox.test(pdui_case, pdui_ctrl, exact = FALSE)$p.value
              } else if (test_method == "t.test") {
                t.test(pdui_case, pdui_ctrl)$p.value
              } else {
                # Permutation test
                obs_diff <- mean(pdui_case) - mean(pdui_ctrl)
                all_vals <- c(pdui_case, pdui_ctrl)
                n1 <- length(pdui_case)
                n_total <- length(all_vals)
                set.seed(42 + which(common_genes == g))
                perm_diffs <- replicate(opt$n_perm, {
                  perm_idx <- sample(n_total, n1)
                  mean(all_vals[perm_idx]) - mean(all_vals[-perm_idx])
                })
                (sum(abs(perm_diffs) >= abs(obs_diff)) + 1) / (opt$n_perm + 1)
              }
            }, error = function(e) NA_real_)
          }
        }
      }
    }

    data.frame(
      gene_symbol = gene_symbol,
      log2_dpas   = log2_dpas_val,
      log2_ppas   = log2_ppas_val,
      p_value     = p_val,
      stringsAsFactors = FALSE
    )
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
for (pair in cond_pairs) {
  case_state <- pair[1]; ctrl_state <- pair[2]
  comp_label <- glue("{case_state}_vs_{ctrl_state}")
  scatter_df <- calc_scatter_with_pvalue(
    counts_mat_pool, counts_mat_sample, pd_info, sample_to_disease,
    case_state, ctrl_state, comp_label
  )
  if (!is.null(scatter_df)) scatter_all[[comp_label]] <- scatter_df
}

# ==============================================================================
# 7. 合并 + FDR 校正 + 保存
# ==============================================================================
if (length(scatter_all) > 0) {
  global_scatter <- do.call(rbind, scatter_all) %>%
    dplyr::mutate(study_id = dataset_number) %>%
    # 按 comparison 分组做 FDR 校正
    dplyr::group_by(comparison) %>%
    dplyr::mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
    dplyr::ungroup() %>%
    dplyr::select(study_id, gene_symbol, log2_dpas, log2_ppas,
                  comparison, group, significance, p_value, p_adj)
} else {
  message(">>> global_scatter 无数据，输出空表")
  global_scatter <- data.frame(
    study_id = character(), gene_symbol = character(),
    log2_dpas = numeric(), log2_ppas = numeric(),
    comparison = character(), group = character(),
    significance = logical(), p_value = numeric(), p_adj = numeric()
  )
}

# 保存 (覆盖原文件)
if (!dir.exists(output_dir_db)) dir.create(output_dir_db, recursive = TRUE)
output_file <- glue("{output_dir_db}/{dataset_number}_global_scatter.csv")
write.csv(global_scatter, output_file, row.names = FALSE, quote = TRUE)

n_with_pval <- sum(!is.na(global_scatter$p_value))
n_sig       <- sum(global_scatter$p_adj < 0.05, na.rm = TRUE)
message(glue("\n✓ 保存: {output_file}"))
message(glue("  总行数: {nrow(global_scatter)}"))
message(glue("  有 p_value: {n_with_pval} ({round(n_with_pval/max(nrow(global_scatter),1)*100,1)}%)"))
message(glue("  p_adj < 0.05: {n_sig}"))
message(glue("\n{'='|>strrep(60)}"))
message("Done!")
