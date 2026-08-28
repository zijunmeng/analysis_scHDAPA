#!/usr/bin/env Rscript
# 07_export_apa_glm.R
# 使用 PDUI (Percentage of Distal Usage Index) + Pseudobulk 策略
# 对每个 APA 基因做线性回归方差分解（eta^2），分解 disease_state 和 cell_type 的效应
#
# 核心优化：
#   1. 用 PDUI = Distal / (Proximal + Distal) 替代分别对 P/D 建模，计算量减半
#   2. Pseudobulk：按 [sample x cell_type] 聚合，N 从数万降至 ~100，速度从小时降至秒
#
# 输出: {GSEID}_apa_glm.csv
#   列: study_id, gene, granularity,
#       celltype_effect, celltype_pval,
#       disease_effect, disease_pval   (单分组时为 NA)

raw_args <- commandArgs(trailingOnly = TRUE)
if ("--lib_path" %in% raw_args) {
  idx <- which(raw_args == "--lib_path") + 1
  if (idx <= length(raw_args)) .libPaths(c(raw_args[idx], .libPaths()))
}

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option(c("--lib_path"),        type = "character", default = NULL),
  make_option(c("-d", "--dataset"),   type = "character", default = "GSE106543"),
  make_option(c("-w", "--workdir"),   type = "character",
              default = "/s1/SHARE/03_scHDAPA/analysis"),
  make_option(c("--output_dir"),      type = "character", default = ""),
  make_option(c("--disease_column"),  type = "character", default = "std_Disease_State"),
  make_option(c("--sample_column"),   type = "character", default = "orig.ident"),
  make_option(c("--celltype_child"),  type = "character", default = "AI_CellType"),
  make_option(c("--celltype_parent"), type = "character", default = "AI_Parent"),
  make_option(c("--min_cells"),       type = "integer",   default = 10L),
  make_option(c("--top_n_genes"),     type = "integer",   default = 2000L),
  make_option(c("--alias_map"),       type = "character", default = "")
)

opt <- parse_args(OptionParser(option_list = option_list))
if (opt$output_dir == "") {
  opt$output_dir <- sprintf("%s/%s/outputs/database", opt$workdir, opt$dataset)
}

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(matrixStats)
  library(dplyr)
  library(glue)
  library(qs)
  library(movAPA)
})

dataset_number <- opt$dataset
message(glue("=== APA GLM Export (Pseudobulk + PDUI): {dataset_number} ==="))
start_total <- Sys.time()

# ==============================================================================
# 1. 加载数据
# ==============================================================================
seu_file <- glue("{opt$workdir}/{dataset_number}/outputs/apa/AllCellType_smartRUD_PolyA_Counts_{dataset_number}.qs")
pd_file  <- glue("{opt$workdir}/{dataset_number}/outputs/apa/AllCellType_scAPAtrapds3UTR_PD_{dataset_number}.qs")

if (!file.exists(seu_file)) stop(glue("Seurat 对象不存在: {seu_file}"))
if (!file.exists(pd_file))  stop(glue("PD 对象不存在: {pd_file}"))

seu <- qread(seu_file)
source("/s1/SHARE/03_scHDAPA/scripts/metadata/apply_alias_map_runtime.R")
seu <- apply_alias_map_to_seurat(seu, dataset_number, opt$alias_map)
pd  <- qread(pd_file)
message(glue(">>> Seurat: {ncol(seu)} cells | PD: {nrow(pd@counts)} PACs x {ncol(pd@counts)} cells"))

# ==============================================================================
# 2. 同步细胞
# ==============================================================================
common_cells <- intersect(colnames(seu), colnames(pd@counts))
message(glue(">>> 共有细胞: {length(common_cells)}"))
seu <- seu[, common_cells]
pd@counts  <- pd@counts[, common_cells]
pd@colData <- pd@colData[common_cells, , drop = FALSE]

# ==============================================================================
# 3. 提取 meta 和 PAC 注释
# ==============================================================================
meta <- seu@meta.data

# 检查 sample_column 是否存在，不存在则用 disease_column 作为 sample 代理
if (!opt$sample_column %in% colnames(meta)) {
  message(glue("  警告: sample_column '{opt$sample_column}' 不存在，尝试常见列名..."))
  candidates <- c("orig.ident", "sample", "Sample", "patient", "Patient", "donor", "Donor")
  found <- candidates[candidates %in% colnames(meta)]
  if (length(found) > 0) {
    opt$sample_column <- found[1]
    message(glue("  使用 '{opt$sample_column}' 作为 sample 列"))
  } else {
    message("  未找到 sample 列，将用 disease_state 作为 pseudobulk 分组（降级模式）")
    opt$sample_column <- opt$disease_column
  }
}

disease_states <- unique(as.character(meta[[opt$disease_column]]))
has_disease    <- length(disease_states) >= 2
message(glue(">>> Disease states: {paste(disease_states, collapse=' | ')}"))
message(glue(">>> 多分组模式: {has_disease}"))

pac_anno <- as.data.frame(pd@anno)
pac_mat  <- pd@counts  # PAC x cell sparse matrix

# 分离 Proximal / Distal PAC
p_pacs <- rownames(pac_anno)[pac_anno$pdWhich == "P"]
d_pacs <- rownames(pac_anno)[pac_anno$pdWhich == "D"]
message(glue(">>> Proximal PACs: {length(p_pacs)} | Distal PACs: {length(d_pacs)}"))

# 获取 P 和 D 都有的基因
p_genes <- unique(pac_anno[p_pacs, "GeneSymbol"])
d_genes <- unique(pac_anno[d_pacs, "GeneSymbol"])
common_genes <- intersect(p_genes, d_genes)
message(glue(">>> P/D 共有基因: {length(common_genes)}"))

# ==============================================================================
# 4. 计算 per-cell PDUI = Distal / (Proximal + Distal)
# ==============================================================================
message(">>> 计算 per-cell PDUI...")

# 聚合 PAC -> gene（稀疏矩阵，避免 dense 转换）
aggregate_pacs_to_gene <- function(pac_ids, genes_use) {
  gene_map <- pac_anno[pac_ids, "GeneSymbol"]
  result_list <- lapply(genes_use, function(g) {
    g_pacs <- pac_ids[gene_map == g & !is.na(gene_map)]
    if (length(g_pacs) == 0) return(rep(0, length(common_cells)))
    if (length(g_pacs) == 1) as.numeric(pac_mat[g_pacs, common_cells])
    else Matrix::colSums(pac_mat[g_pacs, common_cells, drop = FALSE])
  })
  result <- do.call(rbind, result_list)
  rownames(result) <- genes_use
  colnames(result) <- common_cells
  result
}

# 先用方差筛 top N 基因（基于 Proximal 计数方差，快速近似）
if (length(common_genes) > opt$top_n_genes) {
  message(glue("  按方差筛选 top {opt$top_n_genes} 基因..."))
  gene_map_p <- pac_anno[p_pacs, "GeneSymbol"]
  gene_vars <- sapply(common_genes, function(g) {
    g_pacs <- p_pacs[gene_map_p == g & !is.na(gene_map_p)]
    if (length(g_pacs) == 0) return(0)
    v <- if (length(g_pacs) == 1) as.numeric(pac_mat[g_pacs, ])
         else Matrix::colMeans(pac_mat[g_pacs, , drop = FALSE])
    var(v)
  })
  common_genes <- names(sort(gene_vars, decreasing = TRUE))[1:opt$top_n_genes]
}
message(glue(">>> 使用 {length(common_genes)} 个基因计算 PDUI"))

mat_p <- aggregate_pacs_to_gene(p_pacs, common_genes)
mat_d <- aggregate_pacs_to_gene(d_pacs, common_genes)

# PDUI = D / (P + D)，分母为 0 时设为 NA
denom <- mat_p + mat_d
mat_pdui <- mat_d / denom
mat_pdui[denom == 0] <- NA
message(glue(">>> PDUI 矩阵: {nrow(mat_pdui)} genes x {ncol(mat_pdui)} cells"))

# ==============================================================================
# 5. Pseudobulk 聚合：[sample x cell_type] -> 均值 PDUI
# ==============================================================================
run_pseudobulk_glm <- function(gran_label, ct_col, comp_cells = NULL) {
  message(glue(">>> Pseudobulk GLM [{gran_label}]..."))
  t0 <- Sys.time()

  # 限定细胞范围
  cells_use <- if (is.null(comp_cells)) common_cells else intersect(comp_cells, common_cells)

  # 构建 pseudobulk 分组标签
  pb_group <- paste(meta[cells_use, opt$sample_column], meta[cells_use, ct_col], sep = "__")
  names(pb_group) <- cells_use

  unique_groups <- unique(pb_group)
  message(glue("  Pseudobulk 组数: {length(unique_groups)}"))

  # 对每个 pseudobulk 组计算 PDUI 均值（忽略 NA）
  pb_pdui_list <- lapply(unique_groups, function(grp) {
    cells_in_grp <- intersect(names(pb_group)[pb_group == grp], common_cells)
    if (length(cells_in_grp) < opt$min_cells) return(NULL)
    if (length(cells_in_grp) == 1) mat_pdui[, cells_in_grp]
    else rowMeans(mat_pdui[, cells_in_grp, drop = FALSE], na.rm = TRUE)
  })
  names(pb_pdui_list) <- unique_groups

  # 过滤掉细胞数不足的组
  valid_groups <- names(Filter(Negate(is.null), pb_pdui_list))
  if (length(valid_groups) < 4) {
    message(glue("  警告: [{gran_label}] 有效 pseudobulk 组数 < 4，跳过"))
    return(NULL)
  }

  # 构建 pseudobulk 矩阵 (gene x group)
  pb_mat <- do.call(cbind, pb_pdui_list[valid_groups])
  colnames(pb_mat) <- valid_groups

  # 构建 pseudobulk meta
  pb_meta <- data.frame(
    group         = valid_groups,
    sample        = sub("__.*$", "", valid_groups),
    celltype      = sub("^[^_]*__", "", valid_groups),
    stringsAsFactors = FALSE
  )
  # 从原始 meta 中查找每个 sample 对应的 disease_state
  sample_disease <- meta %>%
    select(sample = !!opt$sample_column, disease_state = !!opt$disease_column) %>%
    distinct() %>%
    mutate(sample = as.character(sample), disease_state = as.character(disease_state))
  pb_meta <- left_join(pb_meta, sample_disease, by = "sample")
  pb_meta$celltype      <- as.factor(pb_meta$celltype)
  pb_meta$disease_state <- as.factor(pb_meta$disease_state)

  n_groups <- nrow(pb_meta)
  message(glue("  有效 pseudobulk 样本数: {n_groups}"))

  # 对每个基因跑 lm + ANOVA
  results <- lapply(seq_len(nrow(pb_mat)), function(i) {
    y <- pb_mat[i, ]
    df <- data.frame(pdui = y, pb_meta)
    df <- df[!is.na(df$pdui), ]
    if (nrow(df) < 4) return(NULL)
    if (length(unique(df$celltype)) < 2) return(NULL)

    tryCatch({
      if (has_disease && length(unique(df$disease_state)) >= 2) {
        fit     <- lm(pdui ~ disease_state + celltype, data = df)
        aov_res <- anova(fit)
        ss_tot  <- sum(aov_res$`Sum Sq`)
        data.frame(
          study_id        = dataset_number,
          gene            = rownames(pb_mat)[i],
          granularity     = gran_label,
          celltype_effect = aov_res["celltype",      "Sum Sq"] / ss_tot,
          celltype_pval   = aov_res["celltype",      "Pr(>F)"],
          disease_effect  = aov_res["disease_state", "Sum Sq"] / ss_tot,
          disease_pval    = aov_res["disease_state", "Pr(>F)"],
          stringsAsFactors = FALSE
        )
      } else {
        fit     <- lm(pdui ~ celltype, data = df)
        aov_res <- anova(fit)
        ss_tot  <- sum(aov_res$`Sum Sq`)
        data.frame(
          study_id        = dataset_number,
          gene            = rownames(pb_mat)[i],
          granularity     = gran_label,
          celltype_effect = aov_res["celltype", "Sum Sq"] / ss_tot,
          celltype_pval   = aov_res["celltype", "Pr(>F)"],
          disease_effect  = NA_real_,
          disease_pval    = NA_real_,
          stringsAsFactors = FALSE
        )
      }
    }, error = function(e) NULL)
  })

  filtered <- Filter(Negate(is.null), results)
  elapsed  <- round(difftime(Sys.time(), t0, units = "secs"), 1)
  message(glue("  [{gran_label}] 完成，{length(filtered)} 个基因有效，耗时: {elapsed} 秒"))
  if (length(filtered) == 0) return(NULL)
  do.call(rbind, filtered)
}

# ==============================================================================
# 6. Per-cell 降采样 GLM（pseudobulk 组数不足时的降级模式）
# ==============================================================================
PSEUDOBULK_MIN_GROUPS <- 20L
DOWNSAMPLE_MAX_CELLS  <- 10000L

run_percell_glm <- function(gran_label, ct_col, comp_cells = NULL) {
  message(glue(">>> Per-cell 降采样 GLM [{gran_label}]（pseudobulk 组数不足，降级模式）..."))
  t0 <- Sys.time()

  cells_use <- if (is.null(comp_cells)) common_cells else intersect(comp_cells, common_cells)

  # 降采样：按 celltype × disease_state 分层
  strata <- paste(meta[cells_use, ct_col], meta[cells_use, opt$disease_column], sep = "__")
  names(strata) <- cells_use
  set.seed(42)
  sampled_cells <- unlist(tapply(cells_use, strata, function(cells) {
    n <- length(cells)
    k <- max(1L, round(DOWNSAMPLE_MAX_CELLS * n / length(cells_use)))
    if (n <= k) cells else sample(cells, k)
  }))
  sampled_cells <- intersect(sampled_cells, common_cells)
  message(glue("  降采样后细胞数: {length(sampled_cells)} / {length(common_cells)}"))

  meta_use <- data.frame(
    disease_state = as.factor(meta[sampled_cells, opt$disease_column]),
    celltype      = as.factor(meta[sampled_cells, ct_col]),
    row.names     = sampled_cells
  )

  results <- lapply(seq_len(nrow(mat_pdui)), function(i) {
    y  <- mat_pdui[i, sampled_cells]
    df <- data.frame(pdui = y, meta_use)
    df <- df[!is.na(df$pdui), ]
    if (nrow(df) < 20) return(NULL)
    if (length(unique(df$celltype)) < 2) return(NULL)

    tryCatch({
      if (has_disease && length(unique(df$disease_state)) >= 2) {
        fit     <- lm(pdui ~ disease_state + celltype, data = df)
        aov_res <- anova(fit)
        ss_tot  <- sum(aov_res$`Sum Sq`)
        data.frame(
          study_id        = dataset_number,
          gene            = rownames(mat_pdui)[i],
          granularity     = gran_label,
          celltype_effect = aov_res["celltype",      "Sum Sq"] / ss_tot,
          celltype_pval   = aov_res["celltype",      "Pr(>F)"],
          disease_effect  = aov_res["disease_state", "Sum Sq"] / ss_tot,
          disease_pval    = aov_res["disease_state", "Pr(>F)"],
          stringsAsFactors = FALSE
        )
      } else {
        fit     <- lm(pdui ~ celltype, data = df)
        aov_res <- anova(fit)
        ss_tot  <- sum(aov_res$`Sum Sq`)
        data.frame(
          study_id        = dataset_number,
          gene            = rownames(mat_pdui)[i],
          granularity     = gran_label,
          celltype_effect = aov_res["celltype", "Sum Sq"] / ss_tot,
          celltype_pval   = aov_res["celltype", "Pr(>F)"],
          disease_effect  = NA_real_,
          disease_pval    = NA_real_,
          stringsAsFactors = FALSE
        )
      }
    }, error = function(e) NULL)
  })

  filtered <- Filter(Negate(is.null), results)
  elapsed  <- round(difftime(Sys.time(), t0, units = "mins"), 2)
  message(glue("  [{gran_label}] 完成，{length(filtered)} 个基因有效，耗时: {elapsed} 分钟"))
  if (length(filtered) == 0) return(NULL)
  do.call(rbind, filtered)
}

# ==============================================================================
# 7. 构建 comparison 列表
# 规则：
#   - 单分组 → comparison = "All"
#   - 多分组 → 所有两两组合，normal/control 作为参照（放在 _vs_ 右边）
#             无 normal 时按字母序排列（较小的在左）
# ==============================================================================
ctrl_pat   <- "^(normal|control|healthy|ctrl|wt|wild.?type)$"
ctrl_cands <- disease_states[grepl(ctrl_pat, disease_states, ignore.case = TRUE)]

if (!has_disease) {
  # 单分组
  cond_pairs  <- list(NULL)
  comp_labels <- "All"
} else {
  # 多分组：所有两两组合
  pairs_raw <- combn(sort(disease_states), 2, simplify = FALSE)
  cond_pairs <- lapply(pairs_raw, function(p) {
    # p[1] < p[2] 字母序
    # 如果其中一个是 normal，normal 放右边（作为参照）
    if (p[2] %in% ctrl_cands && !p[1] %in% ctrl_cands) {
      c(p[1], p[2])   # disease vs normal ✓
    } else if (p[1] %in% ctrl_cands && !p[2] %in% ctrl_cands) {
      c(p[2], p[1])   # disease vs normal ✓
    } else {
      c(p[1], p[2])   # 无 normal，字母序
    }
  })
  comp_labels <- sapply(cond_pairs, function(p) glue("{p[1]}_vs_{p[2]}"))
}

# ==============================================================================
# 8. 对 comparison × granularity 跑 APA GLM
# ==============================================================================
all_results <- list()

for (ci in seq_along(comp_labels)) {
  comp <- comp_labels[ci]

  # 筛选该 comparison 对应的细胞
  if (has_disease) {
    comp_cells <- rownames(meta)[meta[[opt$disease_column]] %in% cond_pairs[[ci]]]
  } else {
    comp_cells <- common_cells
  }

  for (gran in c("child", "parent")) {
    ct_col <- if (gran == "child") opt$celltype_child else opt$celltype_parent

    pb_group_comp <- paste(meta[comp_cells, opt$sample_column],
                           meta[comp_cells, ct_col], sep = "__")
    names(pb_group_comp) <- comp_cells
    n_valid_pb <- sum(tapply(comp_cells, pb_group_comp, function(cells) {
      length(intersect(cells, common_cells)) >= opt$min_cells
    }))

    if (n_valid_pb >= PSEUDOBULK_MIN_GROUPS) {
      message(glue("  [{comp}/{gran}] Pseudobulk 模式 ({n_valid_pb} 组)"))
      res <- run_pseudobulk_glm(gran, ct_col, comp_cells = comp_cells)
    } else {
      message(glue("  [{comp}/{gran}] 降采样模式"))
      res <- run_percell_glm(gran, ct_col, comp_cells = comp_cells)
    }

    if (!is.null(res) && nrow(res) > 0) {
      res$comparison <- comp
      all_results[[paste(comp, gran)]] <- res
    }
  }
}

glm_all <- dplyr::bind_rows(all_results)
message(glue(">>> APA GLM 完成，共 {nrow(glm_all)} 行"))

# 计算 FDR（按 granularity 分组校正）
if (nrow(glm_all) > 0) {
  glm_all <- glm_all %>%
    group_by(comparison, granularity) %>%
    mutate(
      modality     = "APA",
      celltype_fdr = p.adjust(celltype_pval, method = "BH"),
      disease_fdr  = if (all(is.na(disease_pval))) NA_real_
                     else p.adjust(disease_pval, method = "BH")
    ) %>%
    ungroup()
}

# ==============================================================================
# 8. RNA GLM（与 APA 相同策略，用 log-normalized 表达量替代 PDUI）
# ==============================================================================
message(">>> 开始 RNA GLM...")
rna_glm_all <- NULL

{
  DefaultAssay(seu) <- "RNA"
  rna_mat_raw <- tryCatch(
    LayerData(seu, assay = "RNA", layer = "data"),
    error = function(e) seu[["RNA"]]@data
  )

  # 筛选与 APA 相同的基因（PDUI 基因集），保持可比性
  rna_genes <- intersect(rownames(rna_mat_raw), rownames(mat_pdui))
  if (length(rna_genes) == 0) rna_genes <- rownames(rna_mat_raw)

  # 按方差筛 top N（全程保持稀疏）
  if (length(rna_genes) > opt$top_n_genes) {
    # 用 rowMeans 近似方差（避免 dense 转换）
    rna_sub   <- rna_mat_raw[rna_genes, common_cells, drop = FALSE]
    row_means <- Matrix::rowMeans(rna_sub)
    # E[X^2] - E[X]^2 近似方差
    row_means2 <- Matrix::rowMeans(rna_sub^2)
    gene_vars_rna <- row_means2 - row_means^2
    rna_genes <- rna_genes[order(gene_vars_rna, decreasing = TRUE)[1:opt$top_n_genes]]
  }
  mat_rna <- rna_mat_raw[rna_genes, common_cells, drop = FALSE]
  message(glue(">>> RNA 矩阵: {nrow(mat_rna)} genes x {ncol(mat_rna)} cells"))

  run_rna_glm <- function(gran, ct_col, comp_cells = NULL) {
    cells_use       <- if (is.null(comp_cells)) common_cells else intersect(comp_cells, common_cells)
    pb_group        <- paste(meta[cells_use, opt$sample_column], meta[cells_use, ct_col], sep = "__")
    names(pb_group) <- cells_use
    n_valid_pb <- sum(tapply(cells_use, pb_group, function(cells) {
      length(intersect(cells, common_cells)) >= opt$min_cells
    }))

    if (n_valid_pb >= PSEUDOBULK_MIN_GROUPS) {
      # Pseudobulk 模式
      message(glue("  [RNA/{gran}] Pseudobulk 模式 ({n_valid_pb} 组)"))
      t0 <- Sys.time()
      unique_groups <- unique(pb_group)
      pb_list <- list()
      for (grp in unique_groups) {
        cells <- intersect(names(pb_group)[pb_group == grp], common_cells)
        if (length(cells) < opt$min_cells) next
        pb_list[[grp]] <- as.numeric(Matrix::rowMeans(mat_rna[, cells, drop = FALSE]))
      }
      valid_grps <- names(pb_list)
      if (length(valid_grps) == 0) {
        message(glue("  [RNA/{gran}] 无有效 pseudobulk 组，跳过"))
        return(NULL)
      }
      pb_mat_rna <- matrix(
        unlist(pb_list, use.names = FALSE),
        nrow     = nrow(mat_rna),
        ncol     = length(valid_grps),
        dimnames = list(rownames(mat_rna), valid_grps)
      )
      message(glue("  [RNA/{gran}] pseudobulk 矩阵: {nrow(pb_mat_rna)} genes x {ncol(pb_mat_rna)} groups"))

      pb_meta <- data.frame(
        sample   = sub("__.*$", "", valid_grps),
        celltype = as.factor(sub("^[^_]*__", "", valid_grps)),
        stringsAsFactors = FALSE
      )
      sample_disease <- meta %>%
        select(sample = !!opt$sample_column, disease_state = !!opt$disease_column) %>%
        distinct() %>%
        mutate(sample = as.character(sample)) %>%
        group_by(sample) %>% slice(1) %>% ungroup()  # 防止 left_join 产生重复行
      pb_meta <- left_join(pb_meta, sample_disease, by = "sample")
      pb_meta$disease_state <- as.factor(pb_meta$disease_state)

      # 确保 pb_meta 行数与 pb_mat_rna 列数一致
      if (nrow(pb_meta) != ncol(pb_mat_rna)) {
        message(glue("  [RNA/{gran}] pb_meta 行数 ({nrow(pb_meta)}) 与矩阵列数 ({ncol(pb_mat_rna)}) 不一致，跳过"))
        return(NULL)
      }

      results <- lapply(seq_len(nrow(pb_mat_rna)), function(i) {
        df <- data.frame(expr = pb_mat_rna[i, ], pb_meta)
        if (length(unique(df$celltype)) < 2) return(NULL)
        tryCatch({
          if (has_disease && length(unique(df$disease_state)) >= 2) {
            fit <- lm(expr ~ disease_state + celltype, data = df)
            aov_res <- anova(fit); ss_tot <- sum(aov_res$`Sum Sq`)
            data.frame(study_id = dataset_number, gene = rownames(pb_mat_rna)[i],
                       granularity = gran,
                       celltype_effect = aov_res["celltype",      "Sum Sq"] / ss_tot,
                       celltype_pval   = aov_res["celltype",      "Pr(>F)"],
                       disease_effect  = aov_res["disease_state", "Sum Sq"] / ss_tot,
                       disease_pval    = aov_res["disease_state", "Pr(>F)"],
                       stringsAsFactors = FALSE)
          } else {
            fit <- lm(expr ~ celltype, data = df)
            aov_res <- anova(fit); ss_tot <- sum(aov_res$`Sum Sq`)
            data.frame(study_id = dataset_number, gene = rownames(pb_mat_rna)[i],
                       granularity = gran,
                       celltype_effect = aov_res["celltype", "Sum Sq"] / ss_tot,
                       celltype_pval   = aov_res["celltype", "Pr(>F)"],
                       disease_effect  = NA_real_, disease_pval = NA_real_,
                       stringsAsFactors = FALSE)
          }
        }, error = function(e) NULL)
      })
      elapsed <- round(difftime(Sys.time(), t0, units = "secs"), 1)
      filtered <- Filter(Negate(is.null), results)
      message(glue("  [RNA/{gran}] 完成，{length(filtered)} 基因，耗时: {elapsed} 秒"))
      if (length(filtered) == 0) return(NULL)
      do.call(rbind, filtered)

    } else {
      # 降采样 per-cell 模式
      message(glue("  [RNA/{gran}] 降采样模式"))
      t0 <- Sys.time()
      strata <- paste(meta[cells_use, ct_col], meta[cells_use, opt$disease_column], sep = "__")
      names(strata) <- cells_use
      set.seed(42)
      sampled <- unlist(tapply(cells_use, strata, function(cells) {
        k <- max(1L, round(DOWNSAMPLE_MAX_CELLS * length(cells) / length(cells_use)))
        if (length(cells) <= k) cells else sample(cells, k)
      }))
      sampled <- intersect(sampled, common_cells)
      meta_use <- data.frame(
        disease_state = as.factor(meta[sampled, opt$disease_column]),
        celltype      = as.factor(meta[sampled, ct_col]),
        row.names     = sampled
      )
      results <- lapply(seq_len(nrow(mat_rna)), function(i) {
        df <- data.frame(expr = as.numeric(mat_rna[i, sampled]), meta_use)
        if (nrow(df) < 20 || length(unique(df$celltype)) < 2) return(NULL)
        tryCatch({
          if (has_disease && length(unique(df$disease_state)) >= 2) {
            fit <- lm(expr ~ disease_state + celltype, data = df)
            aov_res <- anova(fit); ss_tot <- sum(aov_res$`Sum Sq`)
            data.frame(study_id = dataset_number, gene = rownames(mat_rna)[i],
                       granularity = gran,
                       celltype_effect = aov_res["celltype",      "Sum Sq"] / ss_tot,
                       celltype_pval   = aov_res["celltype",      "Pr(>F)"],
                       disease_effect  = aov_res["disease_state", "Sum Sq"] / ss_tot,
                       disease_pval    = aov_res["disease_state", "Pr(>F)"],
                       stringsAsFactors = FALSE)
          } else {
            fit <- lm(expr ~ celltype, data = df)
            aov_res <- anova(fit); ss_tot <- sum(aov_res$`Sum Sq`)
            data.frame(study_id = dataset_number, gene = rownames(mat_rna)[i],
                       granularity = gran,
                       celltype_effect = aov_res["celltype", "Sum Sq"] / ss_tot,
                       celltype_pval   = aov_res["celltype", "Pr(>F)"],
                       disease_effect  = NA_real_, disease_pval = NA_real_,
                       stringsAsFactors = FALSE)
          }
        }, error = function(e) NULL)
      })
      elapsed <- round(difftime(Sys.time(), t0, units = "mins"), 2)
      filtered <- Filter(Negate(is.null), results)
      message(glue("  [RNA/{gran}] 完成，{length(filtered)} 基因，耗时: {elapsed} 分钟"))
      if (length(filtered) == 0) return(NULL)
      do.call(rbind, filtered)
    }
  }

  rna_results <- list()
  for (ci in seq_along(comp_labels)) {
    comp       <- comp_labels[ci]
    comp_cells <- if (has_disease) rownames(meta)[meta[[opt$disease_column]] %in% cond_pairs[[ci]]] else common_cells

    for (gran in c("child", "parent")) {
      ct_col <- if (gran == "child") opt$celltype_child else opt$celltype_parent
      res <- run_rna_glm(gran, ct_col, comp_cells = comp_cells)
      if (!is.null(res) && nrow(res) > 0) {
        res$comparison <- comp
        rna_results[[paste(comp, gran)]] <- res
      }
    }
  }

  if (length(rna_results) > 0) {
    rna_glm_all <- dplyr::bind_rows(rna_results) %>%
      group_by(comparison, granularity) %>%
      mutate(
        modality     = "RNA",
        celltype_fdr = p.adjust(celltype_pval, method = "BH"),
        disease_fdr  = if (all(is.na(disease_pval))) NA_real_
                       else p.adjust(disease_pval, method = "BH")
      ) %>%
      ungroup()
    message(glue(">>> RNA GLM 完成，共 {nrow(rna_glm_all)} 行"))
  }
}

# ==============================================================================
# 9. 合并 APA + RNA，保存
# ==============================================================================
glm_final <- dplyr::bind_rows(glm_all, rna_glm_all) %>%
  dplyr::select(study_id, modality, comparison, gene, granularity,
                celltype_effect, celltype_pval, celltype_fdr,
                disease_effect,  disease_pval,  disease_fdr)

if (!dir.exists(opt$output_dir)) dir.create(opt$output_dir, recursive = TRUE)
out_file <- glue("{opt$output_dir}/{dataset_number}_apa_glm.csv")
write.csv(glm_final, out_file, row.names = FALSE, quote = TRUE)
message(glue("✓ 保存: {out_file}"))
message(glue("=== 完成，总耗时: {round(difftime(Sys.time(), start_total, units='mins'), 2)} 分钟 ==="))
