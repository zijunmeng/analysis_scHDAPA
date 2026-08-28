#!/usr/bin/env Rscript

# =============================================================================
# 04_apa_bindplots.R
# APA 可视化脚本：生成 APA 分析相关的统计图和热图
#
# 图1: APA 基础统计 (PACs/PATs 柱状图, PAS/gene 饼图, APA extent)
# 图2: DEPAC 差异分析 (DE PACs heatmap, RUD heatmap)
# 图3: RBP 表达 + 序列特征 (Violin plot, Nucleotide frequency, Sequence logo)
#
# 用法:
#   Rscript 04_apa_bindplots.R --dataset GSE106543
#   Rscript 04_apa_bindplots.R --dataset GSE106543 --condition_column label_1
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

cat("[Boot] Current .libPaths():\n")
print(.libPaths())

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
              help = "Dataset ID [default: %default]"),
  make_option(c("-w", "--workdir"), type = "character",
              default = "/s1/SHARE/03_scHDAPA/analysis",
              help = "Analysis root directory [default: %default]"),
  make_option(c("--group_column"), type = "character", default = "AI_CellType",
              help = "Cell type column name [default: %default]"),
  make_option(c("--condition_column"), type = "character", default = "",
              help = "Condition column (e.g. label_1). Empty = skip condition-based plots [default: none]"),
  make_option(c("--rbp_list"), type = "character",
              default = "CPSF1,CPSF2,CPSF3,CPSF4,CSTF1,CSTF2,CSTF3,NUDT21,FIP1L1,PABPC1",
              help = "RBP gene list, comma-separated [default: %default]"),
  make_option(c("--cpa_list"), type = "character",
              default = "/s1/SHARE/03_scHDAPA/refs/apa/cpa_list.txt",
              help = "CPA gene list file (one gene per line) [default: %default]"),
  make_option(c("--min_pat"), type = "integer", default = 20,
              help = "Minimum PAT threshold for movStat [default: %default]"),
  make_option(c("--min_pat2"), type = "integer", default = 40,
              help = "Second PAT threshold for movStat [default: %default]"),
  make_option(c("--skip_fig1"), action = "store_true", default = FALSE,
              help = "Skip Figure 1 (basic APA stats)"),
  make_option(c("--skip_fig2"), action = "store_true", default = FALSE,
              help = "Skip Figure 2 (DEPAC / RUD heatmap)"),
  make_option(c("--skip_fig3"), action = "store_true", default = FALSE,
              help = "Skip Figure 3 (RBP expression / sequence)"),
  make_option(c("--alias_map"), type = "character", default = "",
              help = "Runtime sample alias map for std disease metadata [default: none]")
)

opt <- parse_args(OptionParser(option_list = option_list))

# ==============================================================================
# 2. 加载包
# ==============================================================================
message(">>> 加载 R 包...")
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(glue)
  library(qs)
  library(ggsci)
  library(movAPA)
  library(Seurat)
  library(Matrix)
  library(pheatmap)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(org.Hs.eg.db)
})

# ==============================================================================
# 3. 路径设置
# ==============================================================================
dataset_number <- opt$dataset
base_dir       <- glue("{opt$workdir}/{dataset_number}")
output_dir_apa <- glue("{base_dir}/outputs/apa")
output_dir_rna <- glue("{base_dir}/outputs/rna")
figures_dir    <- glue("{base_dir}/figures/apa")

if (!dir.exists(figures_dir)) dir.create(figures_dir, recursive = TRUE)

cat(paste0("\n", strrep("=", 60), "\n"))
cat(glue("APA Bindplots - {dataset_number}\n"))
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
if (!file.exists(pacds_anno_file)) {
  message(">>> 注释后 PACds 不存在，部分图将使用 PD 对象替代")
  PACds_anno <- PACds_PD
} else {
  PACds_anno <- qread(pacds_anno_file)
}

cat(glue("Seurat: {nrow(seu)} genes x {ncol(seu)} cells\n"))
cat(glue("PACds_PD: {nrow(PACds_PD@counts)} PACs x {ncol(PACds_PD@counts)} cells\n\n"))

# ============================================================================
# ============================================================================
#                    图1: APA 基础统计
# ============================================================================
# ============================================================================
if (!opt$skip_fig1) {
  message("\n>>> ========== 图1: APA 基础统计 ==========")

  # ------------------------------------------------------------------
  # 1.1 按细胞类型 pool，计算 movStat
  # ------------------------------------------------------------------
  message(">>> 按细胞类型 pool 并计算 movStat...")

  # 确保 colData 有 celltype 列
  if (!"celltype" %in% colnames(PACds_anno@colData)) {
    if (opt$group_column %in% colnames(PACds_anno@colData)) {
      PACds_anno@colData$celltype <- PACds_anno@colData[[opt$group_column]]
    } else {
      # 从 Seurat 对象获取
      common <- intersect(colnames(PACds_anno@counts), colnames(seu))
      PACds_anno@colData <- seu@meta.data[common, ]
      PACds_anno@counts <- PACds_anno@counts[, common]
      PACds_anno@colData$celltype <- PACds_anno@colData[[opt$group_column]]
    }
  }

  PACds_celltype <- subsetPACds(PACds_anno, group = "celltype", pool = TRUE)

  movstat_result <- movStat(PACds_celltype,
                            minPAT = c(opt$min_pat, opt$min_pat2),
                            ofilePrefix = NULL)

  # ------------------------------------------------------------------
  # 1.1a plotPACdsStat — movAPA 内置统计图 (PACs/PATs 柱状图)
  # ------------------------------------------------------------------
  message(">>> 绘制 movAPA 内置统计图...")
  pdf(glue("{figures_dir}/{dataset_number}_movStat_overview.pdf"), width = 16, height = 12)
  plotPACdsStat(movstat_result, pdfFile = NULL)
  dev.off()
  message(glue("✓ 保存: {dataset_number}_movStat_overview.pdf"))

  # ------------------------------------------------------------------
  # 1.2 PAS/gene 饼图 (3'UTR PAS 和 Intron PAS)
  # ------------------------------------------------------------------
  message(">>> 绘制 PAS/gene 饼图...")

  anno_df <- as.data.frame(PACds_anno@anno)

  plot_pas_pie <- function(anno_sub, title_text) {
    gene_counts <- anno_sub %>%
      dplyr::group_by(gene) %>%
      dplyr::summarise(n_pas = n(), .groups = "drop") %>%
      dplyr::mutate(pas_group = dplyr::case_when(
        n_pas == 1 ~ "PAS/gene = 1",
        n_pas == 2 ~ "PAS/gene = 2",
        n_pas == 3 ~ "PAS/gene = 3",
        n_pas >= 4 ~ "PAS/gene >= 4"
      )) %>%
      dplyr::group_by(pas_group) %>%
      dplyr::summarise(count = n(), .groups = "drop") %>%
      dplyr::mutate(pct = round(count / sum(count) * 100, 1))

    ggplot(gene_counts, aes(x = "", y = count, fill = pas_group)) +
      geom_bar(stat = "identity", width = 1) +
      coord_polar("y") +
      scale_fill_manual(values = c("#2166AC", "#92C5DE", "#F4A582", "#B2182B")) +
      labs(title = title_text, fill = "PAS/gene") +
      geom_text(aes(label = paste0(pct, "%")),
                position = position_stack(vjust = 0.5), size = 3.5) +
      theme_void() +
      theme(plot.title = element_text(hjust = 0.5, size = 14))
  }

  # 3'UTR
  if ("ftr" %in% colnames(anno_df)) {
    anno_3utr <- anno_df %>% dplyr::filter(ftr == "3UTR")
    anno_intron <- anno_df %>% dplyr::filter(ftr == "intron")

    p_pie_3utr <- plot_pas_pie(anno_3utr, "3'UTR PAS")
    p_pie_intron <- plot_pas_pie(anno_intron, "Intron PAS")

    pdf(glue("{figures_dir}/{dataset_number}_PAS_per_gene_pie.pdf"), width = 10, height = 5)
    gridExtra::grid.arrange(p_pie_3utr, p_pie_intron, ncol = 2)
    dev.off()
    message(glue("✓ 保存: {dataset_number}_PAS_per_gene_pie.pdf"))
  } else {
    message(">>> 跳过饼图: anno 中无 ftr 列")
  }

  # ------------------------------------------------------------------
  # 1.3 APA extent 堆叠柱状图 (singlePA vs APA per celltype)
  # ------------------------------------------------------------------
  message(">>> 绘制 APA extent 堆叠柱状图...")

  if (!is.null(movstat_result)) {
    # 从 movStat 结果提取 APA extent 数据
    for (pat_label in names(movstat_result)) {
      if (is.null(movstat_result[[pat_label]])) next
      stat_df <- movstat_result[[pat_label]]

      if ("nGene" %in% colnames(stat_df) && "nAPAgene" %in% colnames(stat_df)) {
        apa_extent <- data.frame(
          CellType = rownames(stat_df),
          APA = stat_df$nAPAgene,
          singlePA = stat_df$nGene - stat_df$nAPAgene
        ) %>%
          tidyr::pivot_longer(cols = c("APA", "singlePA"),
                              names_to = "Gene", values_to = "count")

        # 计算百分比标签
        apa_extent <- apa_extent %>%
          dplyr::group_by(CellType) %>%
          dplyr::mutate(total = sum(count),
                        pct = round(count / total * 100, 0)) %>%
          dplyr::ungroup()

        p_apa_extent <- ggplot(apa_extent, aes(x = CellType, y = count, fill = Gene)) +
          geom_bar(stat = "identity", position = "stack") +
          geom_text(aes(label = paste0(pct, "%")),
                    position = position_stack(vjust = 0.5), size = 3) +
          scale_fill_manual(values = c("APA" = "#2166AC", "singlePA" = "#F4A582")) +
          labs(title = glue("APA extent ({pat_label})"),
               x = "", y = "Number of genes") +
          theme_bw() +
          theme(axis.text.x = element_text(angle = 45, hjust = 1))

        ggsave(glue("{figures_dir}/{dataset_number}_APA_extent_{pat_label}.pdf"),
               p_apa_extent, width = 10, height = 6)
        message(glue("✓ 保存: {dataset_number}_APA_extent_{pat_label}.pdf"))
      }
    }
  }

  message(">>> 图1 完成")
}

# ============================================================================
# ============================================================================
#                    图2: DEPAC 差异分析 + RUD 热图
# ============================================================================
# ============================================================================
if (!opt$skip_fig2) {
  message("\n>>> ========== 图2: DEPAC 差异分析 + RUD 热图 ==========")

  # ------------------------------------------------------------------
  # 2.1 DE PACs heatmap (细胞类型间 DEPAC 数量)
  # ------------------------------------------------------------------
  message(">>> 绘制 DE PACs 细胞类型间热图...")

  depac_file <- glue("{output_dir_apa}/DEPAC_Result_Celltype_{dataset_number}.qs")
  if (file.exists(depac_file)) {
    DEPAC <- qread(depac_file)

    depac_stat <- movStat(object = DEPAC, padjThd = 0.05, valueThd = 1)
    nsig_raw <- depac_stat$nsig

    if (!is.null(nsig_raw) && nrow(nsig_raw) > 0) {

      # --- 解析 "CellTypeA.CellTypeB" 行名为成对 data.frame ---
      pair_names <- rownames(nsig_raw)
      pair_df <- do.call(rbind, lapply(pair_names, function(pn) {
        # 按第一个 "." 分割（细胞类型名本身可能不含 "."）
        # movAPA 用 "." 连接两个细胞类型
        parts <- strsplit(pn, "\\.")[[1]]
        if (length(parts) == 2) {
          data.frame(ct1 = parts[1], ct2 = parts[2], stringsAsFactors = FALSE)
        } else {
          # 处理细胞类型名含空格的情况，尝试所有可能的分割点
          for (i in 1:(nchar(pn) - 1)) {
            if (substr(pn, i, i) == ".") {
              ct1 <- substr(pn, 1, i - 1)
              ct2 <- substr(pn, i + 1, nchar(pn))
              if (nchar(ct1) > 0 && nchar(ct2) > 0) {
                return(data.frame(ct1 = ct1, ct2 = ct2, stringsAsFactors = FALSE))
              }
            }
          }
          data.frame(ct1 = NA, ct2 = NA, stringsAsFactors = FALSE)
        }
      }))

      pair_df$value <- nsig_raw$sig.num
      pair_df <- pair_df[!is.na(pair_df$ct1), ]

      # --- 提取所有细胞类型，保持出现顺序 ---
      all_cts <- unique(c(pair_df$ct1, pair_df$ct2))

      # --- 构建下三角方阵 ---
      n <- length(all_cts)
      mat <- matrix(NA, nrow = n, ncol = n, dimnames = list(all_cts, all_cts))
      for (i in seq_len(nrow(pair_df))) {
        r <- pair_df$ct1[i]
        cc <- pair_df$ct2[i]
        # 行名在 y 轴 (ct2)，列名在 x 轴 (ct1) → 下三角
        mat[cc, r] <- pair_df$value[i]
      }

      # --- 转为 ggplot2 长格式 ---
      plot_df <- expand.grid(
        y = factor(all_cts, levels = all_cts),
        x = factor(all_cts, levels = all_cts)
      )
      plot_df$value <- as.vector(mat)
      plot_df <- plot_df[!is.na(plot_df$value), ]

      # --- 绘制下三角热图 ---
      max_val <- max(plot_df$value, na.rm = TRUE)

      p_depac <- ggplot(plot_df, aes(x = x, y = y, fill = value)) +
        geom_tile(color = "white", linewidth = 0.8) +
        geom_text(aes(label = round(value, 0)), size = 4, fontface = "bold") +
        scale_fill_gradientn(
          colors = c("#E0F3DB", "#A8DDB5", "#7BCCC4", "#4EB3D3", "#2B8CBE", "#08589E", "#08306B"),
          name = "DE PACs",
          limits = c(0, max_val)
        ) +
        scale_y_discrete(limits = rev(all_cts)) +
        scale_x_discrete(position = "bottom") +
        labs(title = "Number of Significant DE PACs Between Cell Types",
             x = "", y = "") +
        theme_minimal() +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
          axis.text.y = element_text(size = 11),
          plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
          panel.grid = element_blank(),
          legend.position = "right"
        )

      ggsave(glue("{figures_dir}/{dataset_number}_DEPAC_heatmap.pdf"),
             p_depac, width = 9, height = 7)
      message(glue("✓ 保存: {dataset_number}_DEPAC_heatmap.pdf"))
    }
  } else {
    message(">>> 跳过 DEPAC 热图: DEPAC 结果文件不存在")
  }

  # ------------------------------------------------------------------
  # 2.2 RUD 热图 (按条件分组 + 全局)
  # ------------------------------------------------------------------
  message(">>> 绘制 RUD 热图...")

  has_condition <- opt$condition_column != "" &&
                   opt$condition_column %in% colnames(seu@meta.data)

  htCol <- c("#bd0026", "white", "#08519c")

  if (has_condition) {
    conditions <- unique(seu@meta.data[[opt$condition_column]])

    if (length(conditions) >= 2) {
      message(glue(">>> 按条件 ({opt$condition_column}) 分别计算并绘制 RUD 热图: {paste(conditions, collapse=', ')}"))

      # 确保 PACds_PD 有 celltype 和 condition 列
      if (!"celltype" %in% colnames(PACds_PD@colData)) {
        common_cells <- intersect(colnames(PACds_PD@counts), colnames(seu))
        PACds_PD@colData <- seu@meta.data[common_cells, ]
        PACds_PD@counts <- PACds_PD@counts[, common_cells]
        PACds_PD@colData$celltype <- PACds_PD@colData[[opt$group_column]]
      }

      # 定义 RUD 计算函数
      calc_rud_from_counts <- function(counts_data) {
        gene_names <- sub("[+-].*", "", rownames(counts_data))
        gene_counts <- table(gene_names)
        paired_genes <- names(gene_counts[gene_counts == 2])
        filtered_data <- counts_data[gene_names %in% paired_genes, ]
        if (nrow(filtered_data) < 2) return(NULL)

        distal_idx <- seq(1, nrow(filtered_data), 2)
        proximal_idx <- seq(2, nrow(filtered_data), 2)
        distal <- as.matrix(filtered_data[distal_idx, ])
        proximal <- as.matrix(filtered_data[proximal_idx, ])
        total <- distal + proximal
        RUD <- distal / total
        RUD[total == 0] <- NA
        RUD[distal == 0 & total > 0] <- 0
        RUD[proximal == 0 & total > 0] <- 1
        rownames(RUD) <- sub("[+-].*", "", rownames(filtered_data)[distal_idx])
        as.data.frame(RUD)
      }

      plot_list <- list()
      for (cond in conditions) {
        # 筛选该条件的细胞
        cond_cells <- rownames(seu@meta.data)[seu@meta.data[[opt$condition_column]] == cond]
        cond_cells <- intersect(cond_cells, colnames(PACds_PD@counts))

        if (length(cond_cells) < 10) {
          message(glue(">>> 跳过条件 {cond}: 细胞数太少 ({length(cond_cells)})"))
          next
        }

        # 构建该条件下的 PACds 子集
        pacds_sub <- PACds_PD
        pacds_sub@counts <- pacds_sub@counts[, cond_cells]
        pacds_sub@colData <- pacds_sub@colData[cond_cells, , drop = FALSE]

        # 按细胞类型 pool
        ds_cond <- subsetPACds(pacds_sub, group = "celltype", pool = TRUE)
        counts_cond <- as.data.frame(ds_cond@counts)

        # 计算 RUD
        rud_cond <- calc_rud_from_counts(counts_cond)
        if (is.null(rud_cond) || nrow(rud_cond) == 0) next

        rud_cond <- rud_cond[rowSums(is.na(rud_cond)) == 0, ]
        if (nrow(rud_cond) == 0) next

        # 标准化 + 排序
        rud_scaled <- as.data.frame(t(scale(t(rud_cond))))
        rud_scaled <- rud_scaled[order(rowMeans(abs(rud_scaled)), decreasing = TRUE), ]
        n_show <- min(100, nrow(rud_scaled))
        rud_top <- rud_scaled[1:n_show, ]

        # 绘制
        pdf(glue("{figures_dir}/{dataset_number}_RUD_heatmap_{cond}.pdf"), width = 8, height = 10)
        pheatmap(rud_top,
                 color = colorRampPalette(htCol)(100),
                 cluster_rows = FALSE, cluster_cols = FALSE,
                 show_rownames = FALSE, show_colnames = TRUE,
                 breaks = seq(-2, 2, length.out = 101),
                 main = cond,
                 fontsize = 10, fontsize_col = 11,
                 border_color = NA)
        dev.off()
        message(glue("✓ 保存: {dataset_number}_RUD_heatmap_{cond}.pdf"))
      }

    } else {
      message(glue(">>> 条件列 {opt$condition_column} 只有1个值 ({conditions[1]})，画全局 RUD 热图"))
    }
  }

  # 全局 RUD 热图 (无论有无条件列都画)
  rud_file <- glue("{output_dir_apa}/scAPAtrap_RUD_{dataset_number}.csv")
  if (file.exists(rud_file)) {
    gpi2 <- read.csv(rud_file, row.names = 1)
    gpi2 <- gpi2[rowSums(is.na(gpi2)) == 0, ]

    if (nrow(gpi2) > 0) {
      gpi2_scaled <- as.data.frame(t(scale(t(gpi2))))
      gpi2_scaled <- gpi2_scaled[order(rowMeans(abs(gpi2_scaled)), decreasing = TRUE), ]
      n_show <- min(100, nrow(gpi2_scaled))
      gpi2_top <- gpi2_scaled[1:n_show, ]

      pdf(glue("{figures_dir}/{dataset_number}_RUD_heatmap_all.pdf"), width = 8, height = 10)
      pheatmap(gpi2_top,
               color = colorRampPalette(htCol)(100),
               cluster_rows = FALSE, cluster_cols = FALSE,
               show_rownames = FALSE, show_colnames = TRUE,
               breaks = seq(-2, 2, length.out = 101),
               main = glue("Cell Type-Specific RUD - {dataset_number}"),
               fontsize = 10,
               border_color = NA)
      dev.off()
      message(glue("✓ 保存: {dataset_number}_RUD_heatmap_all.pdf"))
    }
  } else {
    message(">>> 跳过全局 RUD 热图: RUD 文件不存在")
  }

  # ------------------------------------------------------------------
  # 2.3 APA Switch 散点图 (dPAS vs pPAS log2FC)
  # ------------------------------------------------------------------
  message(">>> 绘制 APA Switch 散点图...")

  has_condition <- opt$condition_column != "" &&
                   opt$condition_column %in% colnames(seu@meta.data)

  if (has_condition) {
    conditions <- unique(seu@meta.data[[opt$condition_column]])

    if (length(conditions) >= 2) {
      # 确保 PACds_PD 有 celltype
      if (!"celltype" %in% colnames(PACds_PD@colData)) {
        common_cells <- intersect(colnames(PACds_PD@counts), colnames(seu))
        PACds_PD@colData <- seu@meta.data[common_cells, ]
        PACds_PD@counts <- PACds_PD@counts[, common_cells]
        PACds_PD@colData$celltype <- PACds_PD@colData[[opt$group_column]]
      }

      # 按条件 pool
      PACds_PD@colData[[opt$condition_column]] <- as.character(PACds_PD@colData[[opt$condition_column]])
      PACds_cond <- subsetPACds(PACds_PD, group = opt$condition_column, pool = TRUE)
      counts_mat <- as.matrix(PACds_cond@counts)
      pd_info <- PACds_cond@anno

      if ("pdWhich" %in% colnames(pd_info)) {
        p_sites <- pd_info[pd_info$pdWhich == "P", ]
        d_sites <- pd_info[pd_info$pdWhich == "D", ]
        common_genes <- intersect(p_sites$gene, d_sites$gene)

        # --- 所有两两组合的散点图 ---
        cond_pairs <- combn(conditions, 2, simplify = FALSE)
        message(glue(">>> 共 {length(cond_pairs)} 对条件组合"))

        for (pair in cond_pairs) {
          cond1 <- pair[1]
          cond2 <- pair[2]

          if (!(cond1 %in% colnames(counts_mat)) || !(cond2 %in% colnames(counts_mat))) next

          scatter_list <- lapply(common_genes, function(g) {
            p_idx <- rownames(p_sites[p_sites$gene == g, ])[1]
            d_idx <- rownames(d_sites[d_sites$gene == g, ])[1]
            if (is.na(p_idx) || is.na(d_idx)) return(NULL)
            if (!(p_idx %in% rownames(counts_mat)) || !(d_idx %in% rownames(counts_mat))) return(NULL)

            data.frame(
              gene = g,
              log2_dPAS = log2((counts_mat[d_idx, cond2] + 1) / (counts_mat[d_idx, cond1] + 1)),
              log2_pPAS = log2((counts_mat[p_idx, cond2] + 1) / (counts_mat[p_idx, cond1] + 1))
            )
          })

          scatter_df <- do.call(rbind, scatter_list[!sapply(scatter_list, is.null)])
          if (is.null(scatter_df) || nrow(scatter_df) == 0) next

          scatter_df <- scatter_df %>%
            dplyr::mutate(category = dplyr::case_when(
              log2_dPAS > 1 & log2_pPAS < -1 ~ "longer",
              log2_dPAS < -1 & log2_pPAS > 1 ~ "shorter",
              TRUE ~ "No difference"
            ))

          n_longer  <- sum(scatter_df$category == "longer")
          n_shorter <- sum(scatter_df$category == "shorter")
          n_nodiff  <- sum(scatter_df$category == "No difference")

          # 清理文件名中的特殊字符
          pair_label <- gsub("[^A-Za-z0-9_]", "_", glue("{cond2}_vs_{cond1}"))

          p_scatter <- ggplot(scatter_df, aes(x = log2_dPAS, y = log2_pPAS, color = category)) +
            geom_point(alpha = 0.5, size = 0.8) +
            scale_color_manual(
              values = c("No difference" = "grey70", "longer" = "#2166AC", "shorter" = "#B2182B"),
              labels = c(
                glue("{cond2} longer(n={n_longer})"),
                glue("{cond2} shorter(n={n_shorter})"),
                glue("No difference(n={n_nodiff})")
              )
            ) +
            geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
            labs(title = glue("{cond2} vs {cond1}"),
                 x = glue("log2({cond2}/{cond1}) of dPAS"),
                 y = glue("log2({cond2}/{cond1}) of pPAS"),
                 color = "") +
            theme_bw() +
            theme(legend.position = "top")

          ggsave(glue("{figures_dir}/{dataset_number}_APA_switch_{pair_label}.pdf"),
                 p_scatter, width = 8, height = 8)
          message(glue("✓ 保存: {dataset_number}_APA_switch_{pair_label}.pdf"))
        }
      }
    }
  } else {
    message(">>> 跳过 APA Switch 散点图: 无条件列 (--condition_column)")
  }

  # ------------------------------------------------------------------
  # 2.4 Venn / UpSet: 条件间 pPAS 偏好基因交集
  # ------------------------------------------------------------------
  message(">>> 绘制 pPAS 基因交集图...")

  has_condition_venn <- opt$condition_column != "" &&
                        opt$condition_column %in% colnames(seu@meta.data)

  if (has_condition_venn) {
    conditions <- unique(seu@meta.data[[opt$condition_column]])

    if (length(conditions) >= 2) {
      # 确保 PACds_PD colData 已同步
      if (!"celltype" %in% colnames(PACds_PD@colData)) {
        common_cells <- intersect(colnames(PACds_PD@counts), colnames(seu))
        PACds_PD@colData <- seu@meta.data[common_cells, ]
        PACds_PD@counts <- PACds_PD@counts[, common_cells]
        PACds_PD@colData$celltype <- PACds_PD@colData[[opt$group_column]]
      }

      # 按条件 pool
      PACds_PD@colData[[opt$condition_column]] <- as.character(PACds_PD@colData[[opt$condition_column]])
      PACds_cond_pooled <- subsetPACds(PACds_PD, group = opt$condition_column, pool = TRUE)
      counts_pooled <- as.matrix(PACds_cond_pooled@counts)
      anno_pooled <- PACds_cond_pooled@anno

      if ("pdWhich" %in% colnames(anno_pooled) && "GeneSymbol" %in% colnames(anno_pooled)) {
        p_sites <- anno_pooled[anno_pooled$pdWhich == "P", ]
        d_sites <- anno_pooled[anno_pooled$pdWhich == "D", ]
        common_genes_pd <- intersect(p_sites$gene, d_sites$gene)

        # 对每个条件，找 pPAS 偏好基因
        get_ppas_genes <- function(cond_name) {
          ppas_genes <- c()
          for (g in common_genes_pd) {
            p_idx <- rownames(p_sites[p_sites$gene == g, ])[1]
            d_idx <- rownames(d_sites[d_sites$gene == g, ])[1]
            if (is.na(p_idx) || is.na(d_idx)) next
            if (!(p_idx %in% rownames(counts_pooled)) || !(d_idx %in% rownames(counts_pooled))) next
            if (!(cond_name %in% colnames(counts_pooled))) next

            p_val <- counts_pooled[p_idx, cond_name]
            d_val <- counts_pooled[d_idx, cond_name]

            if (p_val > d_val && (p_val + d_val) > 0) {
              gene_symbol <- p_sites[p_idx, "GeneSymbol"]
              if (!is.na(gene_symbol)) ppas_genes <- c(ppas_genes, gene_symbol)
            }
          }
          unique(ppas_genes)
        }

        ppas_by_cond <- setNames(lapply(conditions, get_ppas_genes), conditions)
        n_conds <- length(conditions)

        message(glue(">>> pPAS 基因数: {paste(sapply(conditions, function(c) paste0(c, '=', length(ppas_by_cond[[c]]))), collapse=', ')}"))

        # --- 2 组: 双圆 Venn ---
        if (n_conds == 2 && requireNamespace("VennDiagram", quietly = TRUE)) {
          library(VennDiagram)
          venn_colors <- c("#A8DDB5", "#4EB3D3")

          pdf(glue("{figures_dir}/{dataset_number}_pPAS_venn.pdf"), width = 8, height = 6)
          grid::grid.newpage()
          draw.pairwise.venn(
            area1 = length(ppas_by_cond[[1]]),
            area2 = length(ppas_by_cond[[2]]),
            cross.area = length(intersect(ppas_by_cond[[1]], ppas_by_cond[[2]])),
            category = paste(conditions, "pPAS Gene"),
            fill = venn_colors, alpha = 0.5, col = "black", lwd = 2,
            cex = 1.5, cat.cex = 1.2,
            cat.pos = c(-30, 30), cat.dist = c(0.05, 0.05),
            fontfamily = "sans", cat.fontfamily = "sans"
          )
          dev.off()
          message(glue("✓ 保存: {dataset_number}_pPAS_venn.pdf"))

        # --- 3 组: 三圆 Venn ---
        } else if (n_conds == 3 && requireNamespace("VennDiagram", quietly = TRUE)) {
          library(VennDiagram)
          venn_colors <- c("#A8DDB5", "#4EB3D3", "#F4A582")

          n12 <- length(intersect(ppas_by_cond[[1]], ppas_by_cond[[2]]))
          n13 <- length(intersect(ppas_by_cond[[1]], ppas_by_cond[[3]]))
          n23 <- length(intersect(ppas_by_cond[[2]], ppas_by_cond[[3]]))
          n123 <- length(Reduce(intersect, ppas_by_cond))

          pdf(glue("{figures_dir}/{dataset_number}_pPAS_venn.pdf"), width = 9, height = 7)
          grid::grid.newpage()
          draw.triple.venn(
            area1 = length(ppas_by_cond[[1]]),
            area2 = length(ppas_by_cond[[2]]),
            area3 = length(ppas_by_cond[[3]]),
            n12 = n12, n13 = n13, n23 = n23, n123 = n123,
            category = paste(conditions, "pPAS Gene"),
            fill = venn_colors, alpha = 0.5, col = "black", lwd = 2,
            cex = 1.3, cat.cex = 1.1,
            fontfamily = "sans", cat.fontfamily = "sans"
          )
          dev.off()
          message(glue("✓ 保存: {dataset_number}_pPAS_venn.pdf"))

        # --- 4+ 组: UpSet Plot ---
        } else if (n_conds >= 4) {
          if (requireNamespace("UpSetR", quietly = TRUE)) {
            library(UpSetR)

            # 构建 UpSetR 输入
            all_genes <- unique(unlist(ppas_by_cond))
            upset_df <- data.frame(gene = all_genes, stringsAsFactors = FALSE)
            for (cond in conditions) {
              upset_df[[cond]] <- as.integer(upset_df$gene %in% ppas_by_cond[[cond]])
            }

            pdf(glue("{figures_dir}/{dataset_number}_pPAS_upset.pdf"), width = 10, height = 6)
            print(upset(upset_df, sets = conditions, order.by = "freq",
                        main.bar.color = "#08589E",
                        sets.bar.color = "#4EB3D3",
                        text.scale = 1.3,
                        mb.ratio = c(0.6, 0.4)))
            dev.off()
            message(glue("✓ 保存: {dataset_number}_pPAS_upset.pdf"))
          } else {
            message(">>> 跳过 UpSet Plot: UpSetR 包未安装")
            # fallback: 两两 Venn
            if (requireNamespace("VennDiagram", quietly = TRUE)) {
              library(VennDiagram)
              cond_pairs <- combn(conditions, 2, simplify = FALSE)
              for (pair in cond_pairs) {
                pair_label <- gsub("[^A-Za-z0-9_]", "_", glue("{pair[1]}_vs_{pair[2]}"))
                pdf(glue("{figures_dir}/{dataset_number}_pPAS_venn_{pair_label}.pdf"), width = 8, height = 6)
                grid::grid.newpage()
                draw.pairwise.venn(
                  area1 = length(ppas_by_cond[[pair[1]]]),
                  area2 = length(ppas_by_cond[[pair[2]]]),
                  cross.area = length(intersect(ppas_by_cond[[pair[1]]], ppas_by_cond[[pair[2]]])),
                  category = paste(pair, "pPAS Gene"),
                  fill = c("#A8DDB5", "#4EB3D3"), alpha = 0.5, col = "black", lwd = 2,
                  cex = 1.5, cat.cex = 1.2,
                  fontfamily = "sans", cat.fontfamily = "sans"
                )
                dev.off()
                message(glue("✓ 保存: {dataset_number}_pPAS_venn_{pair_label}.pdf"))
              }
            }
          }
        }
      }
    }
  } else {
    message(">>> 跳过 pPAS 交集图: 无条件列 (--condition_column)")
  }

  message(">>> 图2 完成")
}

# ============================================================================
# ============================================================================
#                    图3: RBP 表达 + 序列特征
# ============================================================================
# ============================================================================
if (!opt$skip_fig3) {
  message("\n>>> ========== 图3: RBP 表达 + 序列特征 ==========")

  # ------------------------------------------------------------------
  # 3.1 RBP Violin Plot
  # ------------------------------------------------------------------
  message(">>> 绘制 RBP 表达 Violin Plot...")

  rna_assay <- if ("RNA" %in% Assays(seu)) "RNA" else DefaultAssay(seu)
  if (rna_assay == "RNA") {
    DefaultAssay(seu) <- "RNA"
  } else {
    warning(glue("RNA assay 不存在，RBP 表达将使用默认 assay: {rna_assay}"))
  }
  rna_feature_names <- rownames(seu[[rna_assay]])

  rbp_genes <- unlist(strsplit(opt$rbp_list, ","))
  rbp_genes <- trimws(rbp_genes)
  rbp_in_data <- rbp_genes[rbp_genes %in% rna_feature_names]

  if (length(rbp_in_data) > 0) {

    has_condition <- opt$condition_column != "" &&
                     opt$condition_column %in% colnames(seu@meta.data)

    if (has_condition) {
      # 按条件分组的 Violin Plot
      conditions <- unique(seu@meta.data[[opt$condition_column]])

      for (rbp in rbp_in_data) {
        # 提取表达数据
        expr_data <- tryCatch({
          as.numeric(LayerData(seu, assay = rna_assay, layer = "data")[rbp, ])
        }, error = function(e) {
          as.numeric(seu[[rna_assay]]@data[rbp, ])
        })

        plot_df <- data.frame(
          expression = expr_data,
          condition = seu@meta.data[[opt$condition_column]],
          cell = colnames(seu)
        )

        # 归一化为相对表达
        global_mean <- mean(plot_df$expression[plot_df$expression > 0])
        if (!is.na(global_mean) && global_mean > 0) {
          plot_df$relative_expression <- plot_df$expression / global_mean
        } else {
          plot_df$relative_expression <- plot_df$expression
        }

        p_vln <- ggplot(plot_df, aes(x = condition, y = relative_expression, fill = condition)) +
          geom_violin(trim = FALSE, alpha = 0.7) +
          geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
          scale_fill_manual(values = c("#F4A582", "#92C5DE", "#B2182B", "#2166AC")) +
          labs(title = rbp, y = "Relative expression", x = "") +
          theme_bw() +
          theme(legend.position = "none",
                plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

        # 添加统计检验
        if (length(conditions) == 2) {
          test_result <- tryCatch({
            wilcox.test(
              plot_df$relative_expression[plot_df$condition == conditions[1]],
              plot_df$relative_expression[plot_df$condition == conditions[2]]
            )
          }, error = function(e) NULL)

          if (!is.null(test_result)) {
            sig_label <- ifelse(test_result$p.value < 0.001, "***",
                         ifelse(test_result$p.value < 0.01, "**",
                         ifelse(test_result$p.value < 0.05, "*", "ns")))

            y_max <- max(plot_df$relative_expression, na.rm = TRUE) * 1.1
            p_vln <- p_vln +
              annotate("text", x = 1.5, y = y_max, label = sig_label, size = 5)
          }
        }

        ggsave(glue("{figures_dir}/{dataset_number}_RBP_{rbp}_violin.pdf"),
               p_vln, width = 4, height = 5)
        message(glue("✓ 保存: {dataset_number}_RBP_{rbp}_violin.pdf"))
      }

      # 合并多个 RBP 到一张图
      if (length(rbp_in_data) >= 2) {
        plot_list <- list()
        for (i in seq_along(rbp_in_data)) {
          rbp <- rbp_in_data[i]
          expr_data <- tryCatch({
            as.numeric(LayerData(seu, assay = rna_assay, layer = "data")[rbp, ])
          }, error = function(e) {
            as.numeric(seu[[rna_assay]]@data[rbp, ])
          })

          plot_df <- data.frame(
            expression = expr_data,
            condition = seu@meta.data[[opt$condition_column]]
          )
          global_mean <- mean(plot_df$expression[plot_df$expression > 0])
          if (!is.na(global_mean) && global_mean > 0) {
            plot_df$relative_expression <- plot_df$expression / global_mean
          } else {
            plot_df$relative_expression <- plot_df$expression
          }

          plot_list[[i]] <- ggplot(plot_df, aes(x = condition, y = relative_expression, fill = condition)) +
            geom_violin(trim = FALSE, alpha = 0.7) +
            geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
            scale_fill_manual(values = c("#F4A582", "#92C5DE", "#B2182B", "#2166AC")) +
            labs(title = rbp, y = "Relative expression", x = "") +
            theme_bw() +
            theme(legend.position = "none",
                  plot.title = element_text(hjust = 0.5, face = "bold"))
        }

        n_cols <- min(4, length(plot_list))
        pdf(glue("{figures_dir}/{dataset_number}_RBP_violin_combined.pdf"),
            width = 4 * n_cols, height = 5)
        gridExtra::grid.arrange(grobs = plot_list, ncol = n_cols)
        dev.off()
        message(glue("✓ 保存: {dataset_number}_RBP_violin_combined.pdf"))
      }

    } else {
      # 无条件列 — 按细胞类型绘制
      p_vln_ct <- VlnPlot(seu, features = rbp_in_data[1:min(4, length(rbp_in_data))],
                           group.by = opt$group_column, pt.size = 0) &
        theme(axis.text.x = element_text(angle = 45, hjust = 1))

      ggsave(glue("{figures_dir}/{dataset_number}_RBP_violin_by_celltype.pdf"),
             p_vln_ct, width = 12, height = 8)
      message(glue("✓ 保存: {dataset_number}_RBP_violin_by_celltype.pdf"))
    }
  } else {
    message(glue(">>> 跳过 RBP Violin: 指定的 RBP 基因不在数据中"))
  }

  # 保存 rbp_expression.csv 供前端使用
  db_output_dir_rbp <- glue("{opt$workdir}/{dataset_number}/outputs/database")
  if (!dir.exists(db_output_dir_rbp)) dir.create(db_output_dir_rbp, recursive = TRUE)

  disease_col_rbp <- "std_Disease_State"
  has_disease_rbp <- disease_col_rbp %in% colnames(seu@meta.data) &&
                     length(unique(seu@meta.data[[disease_col_rbp]])) >= 2

  if (has_disease_rbp) {
    disease_states_rbp <- sort(unique(seu@meta.data[[disease_col_rbp]]))
    ctrl_pat <- "^(normal|control|healthy|ctrl|wt|wild.?type)$"
    ctrl_cands_rbp <- disease_states_rbp[grepl(ctrl_pat, disease_states_rbp, ignore.case = TRUE)]
    cond_pairs_rbp <- lapply(combn(disease_states_rbp, 2, simplify = FALSE), function(p) {
      if (p[2] %in% ctrl_cands_rbp && !p[1] %in% ctrl_cands_rbp) c(p[1], p[2])
      else if (p[1] %in% ctrl_cands_rbp && !p[2] %in% ctrl_cands_rbp) c(p[2], p[1])
      else c(p[1], p[2])
    })
    comp_labels_rbp <- sapply(cond_pairs_rbp, function(p) glue("{p[1]}_vs_{p[2]}"))
  } else {
    cond_pairs_rbp  <- list(NULL)
    comp_labels_rbp <- "All"
  }

  rbp_genes_all <- trimws(unlist(strsplit(opt$rbp_list, ",")))

  # 读取 CPA 列表并合并，构建 gene_type 映射
  cpa_genes <- character(0)
  if (!is.null(opt$cpa_list) && opt$cpa_list != "" && file.exists(opt$cpa_list)) {
    cpa_genes <- trimws(readLines(opt$cpa_list))
    cpa_genes <- cpa_genes[nchar(cpa_genes) > 0]
    message(glue("  CPA 列表: {length(cpa_genes)} 个基因"))
  }
  # 每个基因按 gene_type 独立一行，重叠基因在 rbp 和 cpa 各出现一次
  all_genes_df <- dplyr::bind_rows(
    data.frame(gene = rbp_genes_all, gene_type = "rbp", stringsAsFactors = FALSE),
    data.frame(gene = cpa_genes,     gene_type = "cpa", stringsAsFactors = FALSE)
  ) %>% dplyr::distinct()

  rbp_in_seu <- unique(all_genes_df$gene[all_genes_df$gene %in% rna_feature_names])

  if (length(rbp_in_seu) > 0) {
    DefaultAssay(seu) <- rna_assay
    rna_mat <- tryCatch(
      LayerData(seu, assay = rna_assay, layer = "data"),
      error = function(e) seu[[rna_assay]]@data
    )

    rbp_csv_list <- list()
    for (gran in c("child", "parent")) {
      ct_col <- if (gran == "child") "AI_CellType" else "AI_Parent"
      if (!ct_col %in% colnames(seu@meta.data)) next
      cell_types_rbp <- unique(seu@meta.data[[ct_col]])

      for (ci in seq_along(comp_labels_rbp)) {
        comp <- comp_labels_rbp[ci]
        if (has_disease_rbp) {
          pair_cells <- rownames(seu@meta.data)[
            seu@meta.data[[disease_col_rbp]] %in% cond_pairs_rbp[[ci]]]
        } else {
          pair_cells <- colnames(seu)
        }

        for (ct in cell_types_rbp) {
          ct_cells <- intersect(
            rownames(seu@meta.data)[seu@meta.data[[ct_col]] == ct],
            pair_cells
          )
          if (length(ct_cells) == 0) next

          # 确定当前迭代的具体分组列表
          groups_in_comp <- if (has_disease_rbp) cond_pairs_rbp[[ci]] else "All"

          for (grp in groups_in_comp) {
            grp_cells <- if (has_disease_rbp) {
              intersect(ct_cells,
                rownames(seu@meta.data)[seu@meta.data[[disease_col_rbp]] == grp])
            } else {
              ct_cells
            }
            if (length(grp_cells) == 0) next

            for (i in seq_len(nrow(all_genes_df))) {
              rbp       <- all_genes_df$gene[i]
              gtype     <- all_genes_df$gene_type[i]
              if (!rbp %in% rbp_in_seu) next
              expr_vals <- as.numeric(rna_mat[rbp, grp_cells])
              q <- quantile(expr_vals, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
              rbp_csv_list[[length(rbp_csv_list) + 1]] <- data.frame(
                study_id      = dataset_number,
                comparison    = comp,
                group         = grp,
                granularity   = gran,
                cell_type     = ct,
                gene_name     = rbp,
                gene_type     = gtype,
                n_cells       = length(expr_vals),
                pct_expressed = mean(expr_vals > 0, na.rm = TRUE) * 100,
                mean          = mean(expr_vals, na.rm = TRUE),
                q0            = q[1],
                q25           = q[2],
                q50           = q[3],
                q75           = q[4],
                q100          = q[5],
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
    }

    if (length(rbp_csv_list) > 0) {
      rbp_csv <- do.call(rbind, rbp_csv_list)
      out_rbp <- glue("{db_output_dir_rbp}/{dataset_number}_rbp_expression.csv")
      write.csv(rbp_csv, out_rbp, row.names = FALSE, quote = TRUE)
      message(glue("✓ 保存: {dataset_number}_rbp_expression.csv ({nrow(rbp_csv)} 行)"))
    }
  }
  # ------------------------------------------------------------------
  # 3.2 序列特征 (Nucleotide Frequency + Sequence Logo)
  # ------------------------------------------------------------------
  message(">>> 绘制序列特征图...")

  bsgenome <- BSgenome.Hsapiens.UCSC.hg38
  db_output_dir_seq <- glue("{opt$workdir}/{dataset_number}/outputs/database")
  if (!dir.exists(db_output_dir_seq)) dir.create(db_output_dir_seq, recursive = TRUE)

  # 确定 comparison 分组
  disease_col_seq <- "std_Disease_State"
  has_disease_seq <- disease_col_seq %in% colnames(seu@meta.data) &&
                     length(unique(seu@meta.data[[disease_col_seq]])) >= 2

  if (has_disease_seq) {
    disease_states_seq <- sort(unique(seu@meta.data[[disease_col_seq]]))
    ctrl_pat <- "^(normal|control|healthy|ctrl|wt|wild.?type)$"
    ctrl_cands_seq <- disease_states_seq[grepl(ctrl_pat, disease_states_seq, ignore.case = TRUE)]
    cond_pairs_seq <- lapply(combn(disease_states_seq, 2, simplify = FALSE), function(p) {
      if (p[2] %in% ctrl_cands_seq && !p[1] %in% ctrl_cands_seq) c(p[1], p[2])
      else if (p[1] %in% ctrl_cands_seq && !p[2] %in% ctrl_cands_seq) c(p[2], p[1])
      else c(p[1], p[2])
    })
    comp_labels_seq <- sapply(cond_pairs_seq, function(p) glue("{p[1]}_vs_{p[2]}"))
  } else {
    cond_pairs_seq  <- list(NULL)
    comp_labels_seq <- "All"
  }

  # 辅助: 对给定细胞子集提取序列并计算核苷酸频率
  calc_seq_freq <- function(pac_anno_sub, cells_subset) {
    # 筛选这些细胞表达的 PAC
    if (!is.null(cells_subset)) {
      cells_sub <- intersect(cells_subset, colnames(PACds_PD@counts))
      if (length(cells_sub) == 0) return(NULL)
      expressed_pacs <- rownames(PACds_PD@counts)[
        rowSums(PACds_PD@counts[, cells_sub, drop = FALSE] > 0) > 0]
      pac_sub <- pac_anno_sub[rownames(pac_anno_sub) %in% expressed_pacs, ]
    } else {
      pac_sub <- pac_anno_sub
    }
    if (nrow(pac_sub) == 0) return(NULL)

    n_sample <- min(2000, nrow(pac_sub))
    set.seed(42)
    pac_s <- pac_sub[sample(nrow(pac_sub), n_sample), ]

    seqs <- tryCatch({
      gr <- GenomicRanges::GRanges(
        seqnames = pac_s$chr,
        ranges = IRanges::IRanges(
          start = pmax(pac_s$coord - 50, 1),
          end = pac_s$coord + 50
        ),
        strand = pac_s$strand
      )
      Biostrings::getSeq(bsgenome, gr)
    }, error = function(e) NULL)
    if (is.null(seqs)) return(NULL)

    sm <- as.matrix(seqs)
    freq_list <- lapply(1:ncol(sm), function(i) {
      b <- sm[, i]
      f <- table(factor(b, levels = c("A", "T", "C", "G"))) / length(b)
      data.frame(position = i - 51,
                 A = as.numeric(f["A"]), U = as.numeric(f["T"]),
                 G = as.numeric(f["G"]), C = as.numeric(f["C"]))
    })
    do.call(rbind, freq_list) %>%
      tidyr::pivot_longer(cols = c("A", "U", "G", "C"),
                          names_to = "base", values_to = "fraction")
  }

  # 辅助: 对给定细胞子集做 annotateByPAS，返回 pas 向量
  calc_pas_signal <- function(cells_subset) {
    if (!is.null(cells_subset)) {
      cells_sub <- intersect(cells_subset, colnames(PACds_PD@counts))
      if (length(cells_sub) == 0) return(NULL)
      pacds_sub <- PACds_PD
      pacds_sub@counts  <- pacds_sub@counts[, cells_sub]
      pacds_sub@colData <- pacds_sub@colData[cells_sub, , drop = FALSE]
    } else {
      pacds_sub <- PACds_PD
    }
    # 直接传 grams='mm'，annotateByPAS 内部自动调用 getVarGrams 展开（官方用法）
    PACds_PAS_sub <- tryCatch({
      annotateByPAS(pacds_sub, bsgenome,
                    grams    = 'mm',
                    priority = NULL,
                    from = -50, to = -1, label = 'mm')
    }, error = function(e) NULL)
    if (is.null(PACds_PAS_sub) || !"mm_gram" %in% colnames(PACds_PAS_sub@anno)) return(NULL)
    pas_vec <- PACds_PAS_sub@anno$mm_gram[!is.na(PACds_PAS_sub@anno$mm_gram)]
    if (length(pas_vec) == 0) return(NULL)
    pas_vec
  }

  # 辅助: 从 pas 向量计算 bits，返回 data.frame(position, base, bits)
  # base 用 RNA 表示（T→U），与 plotSeqLogo 一致
  calc_logo_bits <- function(pas_vec) {
    pas_char  <- as.character(pas_vec)
    motif_len <- nchar(pas_char[1])
    pas_mat   <- do.call(rbind, strsplit(pas_char, ""))
    bases_dna <- c("A", "T", "C", "G")
    bases_rna <- c("A", "U", "C", "G")  # T→U
    rows <- list()
    for (pos in seq_len(motif_len)) {
      col_b <- pas_mat[, pos]
      freq  <- table(factor(col_b, levels = bases_dna)) / length(col_b)
      p     <- as.numeric(freq)
      H     <- -sum(p[p > 0] * log2(p[p > 0]))
      total_bits <- log2(4) - H
      for (i in seq_along(bases_dna)) {
        rows[[length(rows) + 1]] <- data.frame(
          position = pos,
          base     = bases_rna[i],   # 用 RNA 碱基名
          bits     = total_bits * as.numeric(freq[bases_dna[i]]),
          stringsAsFactors = FALSE)
      }
    }
    do.call(rbind, rows)
  }

  pac_anno <- as.data.frame(PACds_PD@anno)

  seq_profile_list <- list()
  seq_logo_list    <- list()

  # 遍历 comparison × granularity × cell_type × pas_type
  for (ci in seq_along(comp_labels_seq)) {
    comp <- comp_labels_seq[ci]

    if (has_disease_seq) {
      pair_cells <- rownames(seu@meta.data)[
        seu@meta.data[[disease_col_seq]] %in% cond_pairs_seq[[ci]]]
    } else {
      pair_cells <- NULL
    }

    # 按 granularity × cell_type × pas_type（不计算 All）
    for (gran in c("child", "parent")) {
      ct_col <- if (gran == "child") "AI_CellType" else "AI_Parent"
      if (!ct_col %in% colnames(seu@meta.data)) next
      cell_types_seq <- unique(seu@meta.data[[ct_col]])

      for (ct in cell_types_seq) {
        ct_cells <- rownames(seu@meta.data)[seu@meta.data[[ct_col]] == ct]
        if (!is.null(pair_cells)) ct_cells <- intersect(ct_cells, pair_cells)
        if (length(ct_cells) < 10) next

        for (pas_type in c("Proximal", "Distal")) {
          pac_anno_sub <- pac_anno[pac_anno$pdWhich == substr(pas_type, 1, 1), ]
          if (nrow(pac_anno_sub) == 0) next
          key <- paste(comp, gran, ct, pas_type, sep = "__")

          freq_long <- calc_seq_freq(pac_anno_sub, ct_cells)
          if (!is.null(freq_long)) {
            seq_profile_list[[key]] <- freq_long %>%
              dplyr::rename(frequency = fraction) %>%
              dplyr::mutate(study_id = dataset_number, comparison = comp,
                            granularity = gran, cell_type = ct, pas_type = pas_type) %>%
              dplyr::select(study_id, comparison, granularity, cell_type, pas_type, position, base, frequency)
          }
          pas_vec <- calc_pas_signal(ct_cells)
          if (!is.null(pas_vec)) {
            seq_logo_list[[key]] <- calc_logo_bits(pas_vec) %>%
              dplyr::mutate(study_id = dataset_number, comparison = comp,
                            granularity = gran, cell_type = ct, pas_type = pas_type) %>%
              dplyr::select(study_id, comparison, granularity, cell_type, pas_type, position, base, bits)
          }
        }
      }
    }
  }

  # --- 保存 sequence_profile.csv ---
  if (length(seq_profile_list) > 0) {
    seq_profile_csv <- do.call(rbind, seq_profile_list)
    out_seq <- glue("{db_output_dir_seq}/{dataset_number}_sequence_profile.csv")
    write.csv(seq_profile_csv, out_seq, row.names = FALSE, quote = TRUE)
    message(glue("✓ 保存: {dataset_number}_sequence_profile.csv ({nrow(seq_profile_csv)} 行)"))

    # 用第一个 comparison 的数据绘制 nucleotide_frequency.pdf（代表性图）
    first_freq <- seq_profile_list[[1]] %>%
      dplyr::rename(fraction = frequency)
    p_freq <- ggplot(first_freq, aes(x = position, y = fraction, color = base)) +
      geom_line(linewidth = 0.8) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
      scale_color_manual(values = c("A" = "#E64B35", "U" = "#7570B3",
                                     "G" = "#1B9E77", "C" = "#66A61E")) +
      labs(title = glue("Nucleotide Frequency around pAS - {dataset_number}"),
           x = "Distance to pAS (nt)", y = "Fraction", color = "") +
      ylim(0, 1) + theme_bw() + theme(legend.position = "top")
    ggsave(glue("{figures_dir}/{dataset_number}_nucleotide_frequency.pdf"),
           p_freq, width = 8, height = 5)
    message(glue("✓ 保存: {dataset_number}_nucleotide_frequency.pdf"))
  }

  # --- 保存 sequence_logo.csv + 绘制 PDF（用 ggseqlogo，无空白页）---
  if (length(seq_logo_list) > 0) {
    seq_logo_csv <- do.call(rbind, seq_logo_list)
    out_logo_csv <- glue("{db_output_dir_seq}/{dataset_number}_sequence_logo.csv")
    write.csv(seq_logo_csv, out_logo_csv, row.names = FALSE, quote = TRUE)
    message(glue("✓ 保存: {dataset_number}_sequence_logo.csv ({nrow(seq_logo_csv)} 行)"))

    # 用第一个 comparison 的 pas 绘制 logo PDF
    # 使用 plotSeqLogo（movAPA 标准方法，T→U 显示），pdf(onefile=FALSE) 避免空白首页
    if (has_disease_seq) {
      first_cells <- rownames(seu@meta.data)[
        seu@meta.data[[disease_col_seq]] %in% cond_pairs_seq[[1]]]
    } else {
      first_cells <- NULL
    }
    pas_for_plot <- calc_pas_signal(first_cells)
    if (!is.null(pas_for_plot)) {
      logo_file <- glue("{figures_dir}/{dataset_number}_sequence_logo.pdf")
      grDevices::pdf(logo_file, width = 6, height = 4, onefile = FALSE)
      plotSeqLogo(pas_for_plot)
      grDevices::dev.off()
      message(glue("✓ 保存: {dataset_number}_sequence_logo.pdf"))

      # 同时复制到 database 目录
      file.copy(logo_file, glue("{db_output_dir_seq}/{dataset_number}_sequence_logo.pdf"),
                overwrite = TRUE)
      message(glue("✓ 复制到 database: {dataset_number}_sequence_logo.pdf"))
    }
  }

  message(">>> 图3 完成")
}

# ==============================================================================
# 完成
# ==============================================================================
message(paste0("\n", strrep("=", 60)))
message(glue("APA 可视化完成 - {dataset_number}"))
message(glue("输出目录: {figures_dir}"))
message(paste0(strrep("=", 60), "\n"))
