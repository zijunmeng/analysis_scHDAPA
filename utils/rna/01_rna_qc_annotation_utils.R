#  ============================================================================
#  1. 质控指标计算函数，新增保存摘要功能
#  ============================================================================
calculate_qc_metrics <- function(seu, species = "human", save_path = NULL) {
  cat("正在计算质控指标，物种:", species, "\n")
  
  # --- 1. 基础计算逻辑 (保持不变) ---
  
  # 检查是否已存在基本计数
  if (!"nCount_RNA" %in% colnames(seu@meta.data)) {
    seu$nCount_RNA <- colSums(seu@assays$RNA@counts)
  }
  
  if (!"nFeature_RNA" %in% colnames(seu@meta.data)) {
    seu$nFeature_RNA <- colSums(seu@assays$RNA@counts > 0)
  }
  
  # 设置匹配模式
  if (species == "human") {
    mt_pattern <- "^MT-"
    rb_pattern <- "^RPS[0-9]|^RPL[0-9]|^MRPS[0-9]|^MRPL[0-9]"
    hb_pattern <- "^HBA[1-2]$|^HBB$|^HBG[1-2]$|^HBD$|^HBE1$"
  } else if (species == "mouse") {
    mt_pattern <- "^mt-"
    rb_pattern <- "^Rps[0-9]|^Rpl[0-9]|^Mrps[0-9]|^Mrpl[0-9]"
    hb_pattern <- "^Hba-[as][1-2]$|^Hbb-[as][0-9]|^Hbb-b[hs]"
  } else {
    warning("未知物种，默认使用人类模式")
    mt_pattern <- "^MT-"
    rb_pattern <- "^RPS[0-9]|^RPL[0-9]"
    hb_pattern <- "^HBA|^HBB"
  }
  
  # 计算各项比例
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = mt_pattern)
  
  # Compute percent mito ratio (retained from your code)
  seu$mitoRatio <- PercentageFeatureSet(object = seu, pattern = mt_pattern)
  seu$mitoRatio <- seu@meta.data$mitoRatio / 100
  
  seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = rb_pattern)
  seu[["percent.hb"]] <- PercentageFeatureSet(seu, pattern = hb_pattern)
  
  # 计算复杂度
  seu$log10GenesPerUMI <- log10(seu$nFeature_RNA) / log10(seu$nCount_RNA)
  
  # --- 2. 构建并输出摘要 ---
  
  # 将摘要内容构建为一个字符向量，方便打印和保存
  summary_lines <- c(
    "\nstatical summary:",
    "----------------------------------------",
    sprintf("cell_number: %d", ncol(seu)),
    sprintf("median_UMI: %.0f", median(seu$nCount_RNA)),
    sprintf("median_gene_number: %.0f", median(seu$nFeature_RNA)),
    sprintf("median_mt_percent: %.2f%%", median(seu$percent.mt)),
    sprintf("median_rb_percent: %.2f%%", median(seu$percent.rb)),
    sprintf("median_hb_percent: %.2f%%", median(seu$percent.hb)),
    "----------------------------------------"
  )
  
  # 将向量合并为一个长字符串，用于 cat 显示
  summary_text <- paste(summary_lines, collapse = "\n")
  
  # 在控制台打印 (保持原有交互体验)
  cat(summary_text, "\n")
  
  # --- 3. 保存到文件 (新增功能) ---
  
  if (!is.null(save_path)) {
    # 检查目录是否存在，不存在则尝试创建（可选）
    dir_name <- dirname(save_path)
    if (!dir.exists(dir_name) && dir_name != ".") {
      dir.create(dir_name, recursive = TRUE)
    }
    
    # 写入文件
    tryCatch({
      writeLines(summary_text, con = save_path)
      cat(sprintf("已将统计摘要保存至: %s\n", save_path))
    }, error = function(e) {
      warning("保存摘要文件失败: ", e$message)
    })
  }
  
  return(seu)
}

# ============================================================================
# 2. 自动化动态过滤函数 (修正版)
# ============================================================================
auto_filter_seurat <- function(seu, 
                               nmads = 3,           
                               min_features = 200,  
                               max_mito_hard = 25,  
                               plot_dir = "../plots") {
  
  cat("\n==============================================\n")
  cat("开始自动化动态过滤 (Method: Median +/-", nmads, "* MAD)\n")
  
  if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
  
  # --- Step 1: 过滤前的可视化（手动绘图，绕过 VlnPlot/FeatureScatter 的 S4 报错）---
cat("绘制过滤前质控图...\n")

tryCatch({
  # ---- 提取数据到普通 data.frame ----
  qc_df <- data.frame(
    nFeature_RNA = seu$nFeature_RNA,
    nCount_RNA   = seu$nCount_RNA,
    percent.mt   = seu$percent.mt,
    orig.ident   = seu$orig.ident
  )

  # ---- Violin Plot ----
  p1 <- ggplot(qc_df, aes(x = orig.ident, y = nFeature_RNA, fill = orig.ident)) +
    geom_violin(scale = "width") +
    labs(y = "nFeature_RNA", x = "", title = "nFeature_RNA") +
    theme_bw() + theme(legend.position = "none",
                       axis.text.x = element_blank(), axis.ticks.x = element_blank())

  p2 <- ggplot(qc_df, aes(x = orig.ident, y = nCount_RNA, fill = orig.ident)) +
    geom_violin(scale = "width") +
    labs(y = "nCount_RNA", x = "", title = "nCount_RNA") +
    theme_bw() + theme(legend.position = "none",
                       axis.text.x = element_blank(), axis.ticks.x = element_blank())

  p3 <- ggplot(qc_df, aes(x = orig.ident, y = percent.mt, fill = orig.ident)) +
    geom_violin(scale = "width") +
    labs(y = "percent.mt", x = "", title = "percent.mt") +
    theme_bw() + theme(legend.position = "none",
                       axis.text.x = element_blank(), axis.ticks.x = element_blank())

  p_vln_before <- p1 + p2 + p3 + patchwork::plot_layout(ncol = 3)
  ggsave(filename = glue("{plot_dir}/QC_VlnPlot_Before_Filter.pdf"), plot = p_vln_before, width = 12, height = 6)

  # ---- Scatter Plot ----
  p4 <- ggplot(qc_df, aes(x = nCount_RNA, y = percent.mt)) +
    geom_point(size = 0.3, alpha = 0.5) +
    labs(title = "nCount_RNA vs percent.mt") +
    theme_bw()

  p5 <- ggplot(qc_df, aes(x = nCount_RNA, y = nFeature_RNA)) +
    geom_point(size = 0.3, alpha = 0.5) +
    labs(title = "nCount_RNA vs nFeature_RNA") +
    theme_bw()

  p_scatter_before <- p4 + p5 + patchwork::plot_layout(ncol = 2)
  ggsave(filename = glue("{plot_dir}/QC_Scatter_Before_Filter.pdf"), plot = p_scatter_before, width = 12, height = 5)

}, error = function(e) { cat("Warning: 绘图步骤出错，跳过绘图继续执行...\nError detail:", conditionMessage(e), "\n") })

  # --- Step 2: 计算动态阈值 ---
  meta <- seu@meta.data
  # 初始化列，防止不存在报错
  meta$keep_cell <- TRUE 
  meta$filter_reason <- "Pass"
  
  threshold_stats <- list()
  samples <- unique(meta$orig.ident)
  
  for (s in samples) {
    # 提取当前样本的 meta 信息
    sub_meta <- meta[meta$orig.ident == s, ]
    
    # 1. nFeature_RNA
    med_feat <- median(sub_meta$nFeature_RNA, na.rm = TRUE)
    mad_feat <- mad(sub_meta$nFeature_RNA, na.rm = TRUE)
    low_feat <- max(med_feat - nmads * mad_feat, min_features) 
    high_feat <- med_feat + nmads * mad_feat
    
    # 2. nCount_RNA
    med_count <- median(sub_meta$nCount_RNA, na.rm = TRUE)
    mad_count <- mad(sub_meta$nCount_RNA, na.rm = TRUE)
    low_count <- max(med_count - nmads * mad_count, 0)
    high_count <- med_count + nmads * mad_count
    
    # 3. percent.mt
    med_mt <- median(sub_meta$percent.mt, na.rm = TRUE)
    mad_mt <- mad(sub_meta$percent.mt, na.rm = TRUE)
    high_mt <- min(med_mt + nmads * mad_mt, max_mito_hard) 
    
    # 记录阈值
    threshold_stats[[s]] <- data.frame(
      Sample = s,
      nFeature_Low = low_feat, nFeature_High = high_feat,
      nCount_Low = low_count, nCount_High = high_count,
      MT_High = high_mt
    )
    
    # 获取当前样本的所有细胞ID (行名)
    cell_ids <- rownames(sub_meta)
    
    # 逻辑判断 (结果为 TRUE/FALSE 向量)
    bad_features <- sub_meta$nFeature_RNA < low_feat | sub_meta$nFeature_RNA > high_feat
    bad_counts   <- sub_meta$nCount_RNA < low_count | sub_meta$nCount_RNA > high_count
    bad_mt       <- sub_meta$percent.mt > high_mt
    
    # --- 核心修正部分 ---
    
    # 1. 更新 keep_cell
    # 这里的 cell_ids 是字符向量，用来匹配 meta 的行名
    meta[cell_ids, "keep_cell"] <- !(bad_features | bad_counts | bad_mt)
    
    # 2. 更新 filter_reason
    # 使用 cell_ids[逻辑向量] 来提取特定的细胞名称
    if(any(bad_features)) {
      meta[cell_ids[bad_features], "filter_reason"] <- "Outlier_nFeature"
    }
    if(any(bad_counts)) {
      # 注意：如果同一细胞既是 nFeature 异常又是 nCount 异常，这里会覆盖前者
      meta[cell_ids[bad_counts], "filter_reason"] <- "Outlier_nCount"
    }
    if(any(bad_mt)) {
      meta[cell_ids[bad_mt], "filter_reason"] <- "High_Mito"
    }
  }
  
  # 保存阈值表
  df_thresholds <- do.call(rbind, threshold_stats)
  # 检查 outs_dir 是否在外部定义，如果没有则尝试从 plot_dir 推导或使用当前目录
  save_dir <- if(exists("outs_dir")) outs_dir else dirname(plot_dir)
  write.csv(df_thresholds, file = glue("{save_dir}/filtering_thresholds_per_sample.csv"), row.names = F)
  cat(sprintf("已保存各样本动态计算的阈值至 %s/filtering_thresholds_per_sample.csv\n", save_dir))
  
  # --- Step 3: 执行过滤与统计 ---
  seu <- AddMetaData(seu, meta)
  
  cat("\n过滤统计 (Cells):\n")
  print(table(seu$orig.ident, seu$keep_cell))
  
  cat("\n过滤原因分布:\n")
  print(table(seu$filter_reason))
  
  seu_after_basic_filtering <- subset(seu, subset = keep_cell == TRUE)
  
  # --- Step 4: 过滤后的可视化（手动绘图，绕过 VlnPlot 的 S4 报错）---
cat("绘制过滤后质控图...\n")

tryCatch({
  # ---- 提取数据到普通 data.frame ----
  qc_df_after <- data.frame(
    nFeature_RNA = seu_after_basic_filtering$nFeature_RNA,
    nCount_RNA   = seu_after_basic_filtering$nCount_RNA,
    percent.mt   = seu_after_basic_filtering$percent.mt,
    orig.ident   = seu_after_basic_filtering$orig.ident
  )

  # ---- Violin Plot ----
  p1 <- ggplot(qc_df_after, aes(x = orig.ident, y = nFeature_RNA, fill = orig.ident)) +
    geom_violin(scale = "width") +
    labs(y = "nFeature_RNA", x = "", title = "nFeature_RNA") +
    theme_bw() + theme(legend.position = "none",
                       axis.text.x = element_blank(), axis.ticks.x = element_blank())

  p2 <- ggplot(qc_df_after, aes(x = orig.ident, y = nCount_RNA, fill = orig.ident)) +
    geom_violin(scale = "width") +
    labs(y = "nCount_RNA", x = "", title = "nCount_RNA") +
    theme_bw() + theme(legend.position = "none",
                       axis.text.x = element_blank(), axis.ticks.x = element_blank())

  p3 <- ggplot(qc_df_after, aes(x = orig.ident, y = percent.mt, fill = orig.ident)) +
    geom_violin(scale = "width") +
    labs(y = "percent.mt", x = "", title = "percent.mt") +
    theme_bw() + theme(legend.position = "none",
                       axis.text.x = element_blank(), axis.ticks.x = element_blank())

  p_vln_after <- p1 + p2 + p3 + patchwork::plot_layout(ncol = 3)
  ggsave(filename = glue("{plot_dir}/QC_VlnPlot_After_Filter.pdf"), plot = p_vln_after, width = 12, height = 6)

}, error = function(e) { cat("Warning: 绘图步骤出错，跳过绘图继续执行...\nError detail:", conditionMessage(e), "\n") })
  
  cat("保存过滤前后对比摘要...\n")
  cells_before <- ncol(seu)
  cells_after <- ncol(seu_after_basic_filtering)
  cat(sprintf("Done. Cells before: %d -> Cells after: %d (Removed: %d, %.2f%%)\n", 
              cells_before, cells_after, cells_before - cells_after, 
              (cells_before - cells_after)/cells_before * 100))
  
  return(seu_after_basic_filtering)
}


# ============================================================================
# 3. 双细胞检测与过滤函数 (scDblFinder)
# ============================================================================
# library(Seurat)
# library(scDblFinder)
# library(SingleCellExperiment)
# library(BiocParallel)
# library(ggplot2)
# library(glue)

remove_doublets_scDblFinder <- function(seu, 
                                        outs_dir = "../outs", 
                                        plot_dir = "../plots") {
  
  cat("\n==============================================\n")
  cat("开始双细胞检测 (Method: scDblFinder - Robust Version)\n")
  
  if (!dir.exists(outs_dir)) dir.create(outs_dir, recursive = TRUE)
  if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
  
  DefaultAssay(seu) <- "RNA"
  seu$scDblFinder.class <- "singlet"
  seu$scDblFinder.score <- 0
  seu$doublet_status <- "pending"
  
  # 1. 按样本拆分
  cat(" -> 正在按样本拆分对象...\n")
  seu_list <- SplitObject(seu, split.by = "orig.ident")
  
  # 2. 循环运行 scDblFinder
  cat(" -> 正在对", length(seu_list), "个样本逐一运行 scDblFinder...\n")
  
  doublet_results <- lapply(names(seu_list), function(nm) {
    obj <- seu_list[[nm]]
    n_cells <- ncol(obj)
    cell_ids <- colnames(obj)
    
    # --- A. 初始化 ---
    result <- data.frame(
      cell = cell_ids,
      scDblFinder.class = "singlet",
      scDblFinder.score = 0,
      doublet_status = "not_run",
      stringsAsFactors = FALSE
    )
    
    # --- B. 检查数量 ---
    if (n_cells < 50) {
      cat(sprintf("   [Warning] 样本 %s 细胞数过少 (%d cells)，跳过。\n", nm, n_cells))
      result$doublet_status <- "skipped_low_cells"
      return(result)
    }
    
    # --- C. 辅助聚类 ---
    tryCatch({
      need_clustering <- TRUE
      if (!is.null(Idents(obj))) {
        if (length(unique(Idents(obj))) >= 2) {
           need_clustering <- FALSE
           z_labels <- as.character(Idents(obj))
        }
      }
      
      if (need_clustering) {
        sub_tmp <- NormalizeData(obj, verbose = FALSE)
        sub_tmp <- FindVariableFeatures(sub_tmp, verbose = FALSE)
        sub_tmp <- ScaleData(sub_tmp, verbose = FALSE)
        sub_tmp <- RunPCA(sub_tmp, verbose = FALSE)
        sub_tmp <- FindNeighbors(sub_tmp, dims = 1:15, verbose = FALSE)
        sub_tmp <- FindClusters(sub_tmp, resolution = 0.3, verbose = FALSE)
        z_labels <- as.character(Idents(sub_tmp))
      }
      
      # --- D. 运行 scDblFinder ---
      sce <- as.SingleCellExperiment(obj, assay = "RNA")
      sce <- scDblFinder(sce, 
                         clusters = z_labels, 
                         verbose = FALSE, 
                         BPPARAM = BiocParallel::SerialParam())
      
      result$scDblFinder.class <- as.character(sce$scDblFinder.class)
      result$scDblFinder.score <- as.numeric(sce$scDblFinder.score)
      result$doublet_status <- "called"
      
      cat(sprintf("   [Success] 样本 %s: %d cells | Clusters: %d\n", nm, n_cells, length(unique(z_labels))))
      
    }, error = function(e) {
      cat(sprintf("   [Error] 样本 %s 运行失败: %s\n", nm, e$message))
      result$doublet_status <- "failed_fallback_singlet"
    })
    
    return(result)
  })
  
  # 3. 回填结果到原对象，避免 Seurat v5 merge layer 在极小样本上崩溃
  cat(" -> 正在回填双细胞检测结果...\n")
  doublet_df <- do.call(rbind, doublet_results)
  rownames(doublet_df) <- doublet_df$cell
  matched_cells <- intersect(colnames(seu), doublet_df$cell)

  meta <- seu@meta.data
  meta[matched_cells, "scDblFinder.class"] <- doublet_df[matched_cells, "scDblFinder.class"]
  meta[matched_cells, "scDblFinder.score"] <- doublet_df[matched_cells, "scDblFinder.score"]
  meta[matched_cells, "doublet_status"] <- doublet_df[matched_cells, "doublet_status"]
  seu@meta.data <- meta

  seu_total <- JoinLayers(seu)
  
  # 4. 统计
  if (!"scDblFinder.class" %in% colnames(seu_total@meta.data)) {
    stop("致命错误：合并后的对象中未找到 scDblFinder.class 列。")
  }
  
  dbl_table <- table(Sample = seu_total$orig.ident, Class = seu_total$scDblFinder.class)
  print(dbl_table)
  
  write.csv(as.data.frame(dbl_table), 
            file = glue("{outs_dir}/doublet_summary.csv"), 
            row.names = FALSE)
  status_table <- table(Sample = seu_total$orig.ident, Status = seu_total$doublet_status)
  write.csv(as.data.frame(status_table),
            file = glue("{outs_dir}/doublet_status_summary.csv"),
            row.names = FALSE)
  
  # 5. 可视化 (改用 ggplot2 直接画 metadata，绕过 Seurat Layer Bug)
  cat(" -> 绘制双细胞评分分布图...\n")
  
  if (all(seu_total$scDblFinder.score == 0)) {
     cat("Warning: 所有细胞分数均为0，跳过绘图。\n")
  } else {
     # 提取 Metadata 绘图，100% 稳健
     plot_data <- seu_total@meta.data
     
     p_dbl_vln <- ggplot(plot_data, aes(x = orig.ident, y = scDblFinder.score, fill = orig.ident)) +
                  # 使用 violin 模拟 VlnPlot
                  geom_violin(scale = "width", trim = FALSE, adjust = 1) +
                  # 移除背景和多余元素，模仿 Seurat 风格
                  theme_classic() +
                  theme(legend.position = "none",
                        axis.text.x = element_text(angle = 45, hjust = 1),
                        axis.title.x = element_blank()) +
                  ggtitle("scDblFinder Score Distribution") +
                  ylab("Doublet Score")
     
     ggsave(glue("{plot_dir}/QC_Doublet_Scores.pdf"), p_dbl_vln, width = 10, height = 6)
  }

  # 6. 过滤
  total_doublets <- sum(seu_total$scDblFinder.class == "doublet")
  cat(sprintf("\n -> 共检测到 %d 个双细胞 (Doublets)。\n", total_doublets))
  cat(" -> 正在剔除双细胞...\n")
  
  seu_singlet <- subset(seu_total, subset = scDblFinder.class == "singlet")
  
  cells_before <- ncol(seu)
  cells_after <- ncol(seu_singlet)
  
  cat(sprintf("Done. Cells before: %d -> Cells after: %d (Removed: %d, %.2f%%)\n", 
              cells_before, cells_after, cells_before - cells_after, 
              (cells_before - cells_after)/cells_before * 100))
  
  return(seu_singlet)
}

# ============================================================================
# 6. 去除环境游离 RNA (Ambient RNA Removal) - 修正版
# ============================================================================

# library(Seurat)
# library(ggplot2)
# library(glue)
# library(celda) # 需要安装此包

remove_ambient_rna_decontX <- function(seu, 
                                       nmads = 3,            
                                       max_threshold = 0.5,  
                                       min_threshold_floor = 0.05, 
                                       use_corrected_counts = FALSE, 
                                       outs_dir = "../outs", 
                                       plot_dir = "../plots",
                                       min_cells_for_decontx = 50 
                                       ) {
  
  cat("\n==============================================\n")
  cat("开始去除环境游离 RNA (Method: decontX - Batch-aware)\n")
  
  if (!dir.exists(outs_dir)) dir.create(outs_dir, recursive = TRUE)
  if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
  
  DefaultAssay(seu) <- "RNA"
  seu$contamination <- 0
  raw_counts_all <- GetAssayData(seu, assay = "RNA", layer = "counts")
  decontx_counts_all <- raw_counts_all
  contamination_vec <- setNames(rep(0, ncol(seu)), colnames(seu))
  
  # 1. 按样本拆分
  cat(" -> 正在按样本拆分对象以进行 decontX 处理...\n")
  seu_list <- SplitObject(seu, split.by = "orig.ident")
  
  # 2. 遍历每个样本
  cat(" -> 正在对", length(seu_list), "个样本逐一运行 decontX...\n")
  
  decontx_results <- lapply(names(seu_list), function(nm) {
    sub_seu <- seu_list[[nm]]
    n_cells_sub <- ncol(sub_seu)
    cell_ids <- colnames(sub_seu)
    
    result <- list(
      cells = cell_ids,
      contamination = rep(0, length(cell_ids)),
      counts = raw_counts_all[, cell_ids, drop = FALSE],
      status = "not_run"
    )
    
    # --- 情况 A: 细胞太少 ---
    if (n_cells_sub < min_cells_for_decontx) {
      cat(sprintf("   [Skip] 样本 %s 细胞数过少 (%d)，跳过计算。\n", nm, n_cells_sub))
      result$status <- "skipped_low_cells"
      return(result)
    }
    
    # --- 情况 B: 正常计算 ---
    # 辅助聚类
    if (length(unique(Idents(sub_seu))) < 2) {
      sub_tmp <- NormalizeData(sub_seu, verbose = FALSE)
      sub_tmp <- FindVariableFeatures(sub_tmp, verbose = FALSE)
      sub_tmp <- ScaleData(sub_tmp, verbose = FALSE)
      sub_tmp <- RunPCA(sub_tmp, verbose = FALSE)
      sub_tmp <- FindNeighbors(sub_tmp, dims = 1:20, verbose = FALSE)
      sub_tmp <- FindClusters(sub_tmp, resolution = 0.5, verbose = FALSE)
      z_labels <- as.character(Idents(sub_tmp))
    } else {
      z_labels <- as.character(Idents(sub_seu))
    }
    
    tryCatch({
      raw_counts <- GetAssayData(sub_seu, assay = "RNA", layer = "counts")
      counts_mtx <- as(raw_counts, "CsparseMatrix") 
      res <- decontX::decontX(x = counts_mtx, z = z_labels, batch = NULL, verbose = FALSE)
      
      result$contamination <- res$contamination
      result$counts <- res$decontXcounts
      result$status <- "called"
      cat(sprintf("   [Success] 样本 %s 运行成功。\n", nm))
      
    }, error = function(e) {
      cat(sprintf("   [Error] 样本 %s 运行失败: %s\n", nm, e$message))
      result$status <- "failed_fallback_raw_counts"
    })
    
    return(result)
  })
  
  # 3. 回填结果到原对象，避免 Seurat v5 在极小样本 merge layer 时崩溃
  cat(" -> 正在回填 decontX 结果...\n")
  decontx_status <- data.frame(
    cell = character(),
    decontx_status = character(),
    stringsAsFactors = FALSE
  )
  for (result in decontx_results) {
    cells <- result$cells
    contamination_vec[cells] <- result$contamination
    decontx_counts_all[, cells] <- result$counts
    decontx_status <- rbind(
      decontx_status,
      data.frame(cell = cells, decontx_status = result$status, stringsAsFactors = FALSE)
    )
  }
  rownames(decontx_status) <- decontx_status$cell
  matched_cells <- intersect(colnames(seu), decontx_status$cell)
  meta <- seu@meta.data
  meta[colnames(seu), "contamination"] <- contamination_vec[colnames(seu)]
  meta[matched_cells, "decontx_status"] <- decontx_status[matched_cells, "decontx_status"]
  seu@meta.data <- meta
  
  seu[["DecontX"]] <- CreateAssayObject(counts = decontx_counts_all)
  seu_total <- JoinLayers(seu)
  
  # 4. 计算阈值
  cat(" -> 计算动态过滤阈值...\n")
  cont_data <- seu_total$contamination
  print(summary(cont_data))

  med_cont <- median(cont_data, na.rm = TRUE)
  mad_cont <- mad(cont_data, na.rm = TRUE)
  
  calculated_threshold <- max(med_cont + nmads * mad_cont, min_threshold_floor)
  final_threshold <- min(calculated_threshold, max_threshold)
  
  cat(sprintf("   - Median: %.4f, MAD: %.4f\n", med_cont, mad_cont))
  cat(sprintf("   - Applied Cutoff: %.4f\n", final_threshold))
  
  # 5. 可视化 (【修复】：改用 ggplot2 直接画 metadata，避开 Seurat Layer Bug)
  cat(" -> 绘制污染概况图...\n")
  
  # 提取 Metadata 绘图
  plot_df <- seu_total@meta.data
  
  p_cont <- ggplot(plot_df, aes(x = orig.ident, y = contamination, fill = orig.ident)) +
            # 模仿 VlnPlot 样式
            geom_violin(scale = "width", trim = FALSE) +
            # 添加红线
            geom_hline(yintercept = final_threshold, color = "red", linetype = "dashed", linewidth = 1) +
            # 美化
            theme_classic() +
            theme(legend.position = "none",
                  axis.text.x = element_text(angle = 45, hjust = 1),
                  axis.title.x = element_blank()) +
            labs(title = glue("DecontX Contamination (Cutoff: {round(final_threshold, 3)})"),
                 y = "Contamination Score")

  ggsave(glue("{plot_dir}/QC_DecontX_Contamination.pdf"), p_cont, width = 10, height = 6)
  
  # 6. 过滤
  cat(" -> 正在过滤高污染细胞...\n")
  seu_total$keep_clean <- seu_total$contamination < final_threshold
  
  stats_table <- table(Sample = seu_total$orig.ident, Keep = seu_total$keep_clean)
  print(stats_table)
  status_table <- table(Sample = seu_total$orig.ident, Status = seu_total$decontx_status)
  write.csv(as.data.frame(status_table),
            file = glue("{outs_dir}/decontx_status_summary.csv"),
            row.names = FALSE)
  
  seu_clean <- subset(seu_total, subset = keep_clean == TRUE)
  
  # 7. 设置 Assay
  if (use_corrected_counts) {
    cat(" -> [注意] 切换默认 Assay 为 'DecontX'\n")
    DefaultAssay(seu_clean) <- "DecontX"
  } else {
    cat(" -> 保持默认 Assay 为 'RNA'\n")
  }
  
  cells_before <- ncol(seu)
  cells_after <- ncol(seu_clean)
  cat(sprintf("Done. Cells before: %d -> Cells after: %d (Removed: %d, %.2f%%)\n", 
              cells_before, cells_after, cells_before - cells_after, 
              (cells_before - cells_after)/cells_before * 100))
  
  return(seu_clean)
}


# ============================================================================
# 7. 全自动无监督聚类流程 (Auto Clustering Pipeline)
# ============================================================================
run_unsupervised_clustering_harmony <- function(seu, 
                                                n_features = 3000,   
                                                default_res = 0.5,   
                                                run_clustree = TRUE, 
                                                outs_dir = "../outs", 
                                                plot_dir = "../plots") {
  
  cat("\n==============================================\n")
  cat("开始无监督聚类流程 (Method: Classic RunHarmony + findPC)\n")
  
  if (!dir.exists(outs_dir)) dir.create(outs_dir, recursive = TRUE)
  if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
  
  # 1. 标准化与寻找高变基因
  # ---------------------------------------------------------
  cat(" -> 1. 标准化与寻找高变基因...\n")
  DefaultAssay(seu) <- "RNA"
  
  # 确保图层是合并的 (以防万一之前被拆分过)
  seu <- JoinLayers(seu)
  
  seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = n_features, verbose = FALSE)
  seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
  
  # 2. PCA 降维
  # ---------------------------------------------------------
  cat(" -> 2. 运行 PCA...\n")
  seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = 50, verbose = FALSE)
  
  # 3. 自动确定最佳 PC 数量 (findPC)
  # ---------------------------------------------------------
  cat(" -> 3. 使用 findPC 自动确定最佳 PC 数量...\n")
  
  optimal_dim <- 30 # 默认兜底值
  
  tryCatch({
    pca_stdev <- seu@reductions$pca@stdev
    findpc_res <- findPC::findPC(sdev = pca_stdev, number = 50, method = 'all', figure = FALSE)
    
    if (length(findpc_res) > 0) {
      optimal_dim <- max(findpc_res)
      cat(sprintf("   [Result] findPC 推荐的最佳维度 (Dims) 为: %d\n", optimal_dim))
    } else {
      cat("   [Warning] findPC 未返回结果，使用默认维度 30。\n")
    }
    
    # 绘制碎石图
    pdf(glue("{plot_dir}/Clustering_ElbowPlot_findPC.pdf"), width = 8, height = 6)
    plot(findpc_res)
    print(ElbowPlot(seu, ndims = 50) + geom_vline(xintercept = optimal_dim, color="red", linetype="dashed") +
      ggtitle(glue("Elbow Plot (Optimal Dims: {optimal_dim})")))
    dev.off()
    
  }, error = function(e) {
    cat(sprintf("   [Error] findPC 运行失败: %s。使用默认维度 30。\n", e$message))
  })
  
  # 4. 运行 Harmony (使用原生函数)
  # ---------------------------------------------------------
  cat(" -> 4. 运行 RunHarmony 去除批次效应...\n")
  
  # 检查是否有多个批次（样本），单样本时跳过 Harmony
  n_batches <- length(unique(seu$orig.ident))
  if (n_batches >= 2) {
    seu <- RunHarmony(seu, 
                      group.by.vars = "orig.ident", 
                      reduction = "pca", 
                      assay.use = "RNA", 
                      reduction.save = "harmony",
                      plot_convergence = FALSE,
                      verbose = FALSE)
    cat("   - Harmony 整合完成。Reduction 'harmony' 已生成。\n")
    reduction_use <- "harmony"
  } else {
    cat("   - 单样本数据集，跳过 Harmony，直接使用 PCA。\n")
    reduction_use <- "pca"
  }
  
  # 5. 邻近图构建与聚类
  # ---------------------------------------------------------
  cat(sprintf(" -> 5. 构建邻近图 (Dims = 1:%d)...\n", optimal_dim))
  
  # 使用 harmony 或 pca reduction
  seu <- FindNeighbors(seu, reduction = reduction_use, dims = 1:optimal_dim, verbose = FALSE)
  
  if (run_clustree) {
    cat(" -> 6. 运行多分辨率聚类 (Resolution 0.1 - 1.0, step = 0.2) 并绘制 Clustree...\n")
    res_range <- seq(0.4, 1.2, 0.2)
    seu <- FindClusters(seu, resolution = res_range, verbose = FALSE)
    
    # p_tree <- clustree::clustree(seu, prefix = "RNA_snn_res.")
    # ggsave(glue("{plot_dir}/Clustering_Clustree.pdf"), p_tree, width = 12, height = 10)
  }
  
  # 最终聚类
  cat(sprintf(" -> 7. 设定最终聚类分辨率: %.1f\n", default_res))
  seu <- FindClusters(seu, resolution = default_res, verbose = FALSE)
  
  # 6. UMAP 降维可视化
  # ---------------------------------------------------------
  cat(" -> 8. 运行 UMAP...\n")
  # 基于 harmony/pca 坐标运行 UMAP
  umap_init <- Sys.getenv("UMAP_INIT", unset = "spectral")
  seu <- tryCatch(
    RunUMAP(seu, reduction = reduction_use, dims = 1:optimal_dim, verbose = FALSE,
            init = umap_init),
    error = function(e) {
      cat("  UMAP spectral init 失败，降级为 random init...\n")
      RunUMAP(seu, reduction = reduction_use, dims = 1:optimal_dim, verbose = FALSE,
              init = "random")
    }
  )
  
  # 7. 整理与可视化
  # ---------------------------------------------------------
  cat(" -> 9. 保存绘图...\n")
  
  p1 <- DimPlot(seu, reduction = "umap", group.by = "orig.ident", raster = FALSE) + 
        ggtitle("Integration Check (By Batch)") + 
        theme(legend.position = "bottom")
  
  p2 <- DimPlot(seu, reduction = "umap", group.by = "seurat_clusters", label = TRUE, raster = FALSE) + 
        ggtitle(glue("Clustering (Res: {default_res})"))
  
  p_final <- p1 | p2
  ggsave(glue("{plot_dir}/Clustering_UMAP_Harmony.pdf"), p_final, width = 16, height = 8)
  
  cat("Done.\n")
  return(seu)
}


# =============================================================================
# 7. 利用SingleR进行细胞亚群注释流程 (本地离线版)
# =============================================================================
run_singler_annotation_fix <- function(seu, 
                                             cluster_col = "RNA_snn_res.1", 
                                             ref_dir = "/s1/SHARE/00_ref_genecode/refs_singler", 
                                             outs_dir = "../outs", 
                                             plot_dir = "../plots") {
  
  cat("\n==============================================\n")
  cat("开始 SingleR 注释 (人脑修复策略: 强制匹配 MouseRNAseq)\n")
  
  if (!dir.exists(outs_dir)) dir.create(outs_dir, recursive = TRUE)
  if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
  
  # 1. 加载本地参考集
  # ---------------------------------------------------------
  cat(" -> 1. 读取本地参考集文件...\n")
  
  path_hpca  <- glue("{ref_dir}/HPCA.rds")
  path_mouse <- glue("{ref_dir}/MouseRNAseq.rds")
  # 注意：这次我们去掉 Blueprint (BP)，因为它不仅没用，还在捣乱 (导致 B cell 误判)
  # 对于纯脑部数据，HPCA + Mouse 足够了
  
  if (!file.exists(path_hpca)) stop(glue("错误: 找不到 {path_hpca}"))
  if (!file.exists(path_mouse)) stop(glue("错误: 找不到 {path_mouse}"))
  
  ref_hpca <- readRDS(path_hpca)
  ref_mouse <- readRDS(path_mouse)
  
  # 【核心修复】：将小鼠参考集的基因名转换为全大写 (Human format)
  cat("    正在将小鼠参考集基因名转换为全大写 (Map2 -> MAP2)...\n")
  rownames(ref_mouse) <- toupper(rownames(ref_mouse))
  
  # 组合参考集 (只用 HPCA 和 Mouse)
  ref_list <- list(HPCA = ref_hpca, Mouse = ref_mouse)
  
  # 2. 准备输入数据
  # ---------------------------------------------------------
  sce <- as.SingleCellExperiment(seu, assay = "RNA")
  
  if (!cluster_col %in% colnames(seu@meta.data)) {
    stop(glue("错误: 在 metadata 中找不到聚类列 '{cluster_col}'"))
  }
  clusters <- seu@meta.data[[cluster_col]]
  
  # 3. 运行 SingleR
  # ---------------------------------------------------------
  cat(glue(" -> 2. 运行 SingleR (Ref: HPCA + Mouse[Converted])...\n"))
  
  pred <- SingleR(test = sce, 
                  ref = ref_list, 
                  labels = list(ref_hpca$label.main, ref_mouse$label.main),
                  clusters = clusters, 
                  assay.type.test = "logcounts", 
                  assay.type.ref = "logcounts")
  
  cat("    注释计算完成。\n")
  
  # 4. 结果处理
  # ---------------------------------------------------------
  final_labels <- pred$labels
  names(final_labels) <- rownames(pred)
  
  cat("\n[Cluster 注释结果预览]\n")
  print(data.frame(Cluster = names(final_labels), Label = final_labels))
  
  # 写入 Metadata
  col_name <- "SingleR_Best_Labels"
  seu[[col_name]] <- unname(final_labels[as.character(seu@meta.data[[cluster_col]])])
  
  # 5. 可视化
  # ---------------------------------------------------------
  cat(" -> 3. 生成可视化图表...\n")
  
  p1 <- DimPlot(seu, group.by = cluster_col, label = TRUE, raster = FALSE) + 
        NoLegend() + ggtitle(glue("Clusters ({cluster_col})"))
  
  p2 <- DimPlot(seu, group.by = col_name, label = TRUE, repel = TRUE, raster = FALSE) + 
        ggtitle("Corrected Annotation")
  
  ggsave(glue("{plot_dir}/Annotation_Brain_Fix.pdf"), p1 | p2, width = 16, height = 8)
  
  # 保存 CSV (带安全检查)
  export_df <- data.frame(Cluster = rownames(pred), Label = pred$labels)
  if ("pruned.labels" %in% colnames(pred)) {
    export_df$Pruned <- pred$pruned.labels
  } else if (!is.null(pred$pruned) && length(pred$pruned) == nrow(export_df)) {
    export_df$Pruned <- pred$pruned
  }
  
  write.csv(export_df, glue("{outs_dir}/SingleR_annotation_map.csv"), row.names=FALSE)
  
  cat(glue(" -> 结果已保存至 {outs_dir}\n"))
  
  return(seu)
}



# =============================================================================
# 模块 1: 数据库解析 (适配 CellMarker DB 格式)
# =============================================================================

#' 加载并清洗 CellMarker DB CSV 文件
#' 
#' @param file_path CellMarker 文件路径
#' @param species 目标物种 (例如 "Human" 或 "Mouse")
#' @param tissue 目标组织 (例如 "Liver", "Blood", "Brain")。如果为 NULL，则使用该物种下所有组织。
#' @return list(markers = list(...), parents = list(...))
load_and_process_db <- function(file_path, species = "Human", tissue = NULL) {
  
  message(glue(">>> 正在加载参考数据库: {basename(file_path)}"))
  message(glue("    筛选条件: Species = {species}, Tissue = {ifelse(is.null(tissue), 'ALL', tissue)}"))
  
  # 1. 读取数据
  db <- data.table::fread(file_path, data.table = FALSE, na.strings = c("null", "NA", ""))
  
  # 2. 筛选物种
  if (!"species" %in% colnames(db)) stop("错误: CSV中找不到 'species' 列")
  db <- db[db$species == species, ]
  
  if (nrow(db) == 0) stop(glue("错误: 未找到物种 '{species}' 的数据，请检查拼写。"))
  
  # 3. 筛选组织 (如果指定)
  # 支持模糊匹配或多组织 (例如 tissue = c("Blood", "Bone marrow"))
  if (!is.null(tissue)) {
    if (!"tissue_type" %in% colnames(db)) stop("错误: CSV中找不到 'tissue_type' 列")
    
    # 转换为小写进行比对，提高容错
    db_tissue_lower <- tolower(db$tissue_type)
    target_tissue_lower <- tolower(tissue)
    
    # 筛选包含目标组织的行
    db <- db[db_tissue_lower %in% target_tissue_lower, ]
    
    if (nrow(db) == 0) {
      # 如果没找到，打印一些可用的组织供参考
      available <- head(unique(db_tissue_lower), 10)
      stop(glue("错误: 未找到组织 '{paste(tissue, collapse=',')}' 的数据。\n数据库中该物种的可用组织示例: {paste(available, collapse=', ')}..."))
    }
  }
  
  # 4. 提取 Marker 和 Parent 信息
  # CellMarker DB 结构: 
  # cell_name -> 具体细胞类型 (作为主要的 Predicted_CellType)
  # cell_type -> 大类/状态 (如 Normal cell, Cancer cell) (作为 Predicted_Parent)
  # Symbol    -> Marker 基因
  
  # 清洗基因名：去除空值，转大写，去空格
  db <- db[!is.na(db$Symbol) & db$Symbol != "", ]
  db$Symbol <- toupper(trimws(db$Symbol))
  
  # 构建 Marker 列表 (List of Vectors)
  # 因为是长宽表(Long format)，我们需要聚合
  marker_list <- split(db$Symbol, db$cell_name)
  
  # 对每个细胞类型的基因去重
  marker_list <- lapply(marker_list, unique)
  
  # 过滤掉 Marker 太少的类型 (例如少于3个基因的，打分不准)
  marker_list <- marker_list[sapply(marker_list, length) >= 3]
  
  # 构建 Parent 映射表 (Cell Name -> Cell Type)
  # 注意：一个 cell_name 可能对应多个 cell_type (极少情况)，我们取第一个非空的
  unique_map <- unique(db[, c("cell_name", "cell_type")])
  # 处理多对一的情况，去重
  unique_map <- unique_map[!duplicated(unique_map$cell_name), ]
  
  parent_map <- setNames(unique_map$cell_type, unique_map$cell_name)
  
  message(glue("    >>> 加载完成。包含 {length(marker_list)} 种细胞类型。"))
  
  return(list(markers = marker_list, parents = parent_map))
}

# =============================================================================
# 模块 2: 核心计算引擎 (保持不变 - 适配 Seurat V5)
# =============================================================================

#' 计算打分所需的中间矩阵
calculate_matrices <- function(seu, marker_list, cluster_col) {
  
  if (!cluster_col %in% colnames(seu@meta.data)) {
    stop(paste("错误：Metadata 中找不到聚类列:", cluster_col))
  }
  Idents(seu) <- seu@meta.data[[cluster_col]]
  
  # 获取真实的 Cluster ID
  real_clusters <- levels(Idents(seu))
  
  # 1. 计算 Pseudo-bulk (LogNormalized data)
  # 兼容性处理：Seurat V5 使用 layer="data"
  tryCatch({
    avg_list <- AverageExpression(seu, assays = "RNA", layer = "data", verbose = FALSE)
  }, error = function(e) {
    # 如果是旧版 Seurat 或 layer 不存在，尝试 slot
    avg_list <- AverageExpression(seu, assays = "RNA", slot = "data", verbose = FALSE)
  })
  
  cluster_avg <- avg_list$RNA
  
  # 修复 Seurat V5 可能加 "g" 前缀的问题
  if (ncol(cluster_avg) == length(real_clusters)) {
    colnames(cluster_avg) <- real_clusters
  } else {
    colnames(cluster_avg) <- sub("^g", "", colnames(cluster_avg))
  }
  
  # 2. 准备 Marker 基因列表
  all_marker_genes <- unique(unlist(marker_list))
  seurat_genes_upper <- toupper(rownames(seu))
  valid_markers <- intersect(all_marker_genes, seurat_genes_upper)
  
  if (length(valid_markers) == 0) return(NULL)
  
  # 建立基因名映射
  gene_map <- data.frame(orig = rownames(seu), upper = seurat_genes_upper)
  gene_map <- gene_map[gene_map$upper %in% valid_markers, ]
  # 去重，防止多个原始基因对应同一个大写 Symbol (极罕见)
  gene_map <- gene_map[!duplicated(gene_map$upper), ]
  
  # 3. 计算 Percent Expressed Matrix
  cluster_pct <- matrix(0, nrow = length(valid_markers), ncol = length(real_clusters))
  rownames(cluster_pct) <- valid_markers
  colnames(cluster_pct) <- real_clusters 
  
  counts <- GetAssayData(seu, layer = "counts")[gene_map$orig, ]
  
  for(i in seq_along(real_clusters)) {
    cls <- real_clusters[i]
    cells_in_clust <- WhichCells(seu, idents = cls)
    if(length(cells_in_clust) > 0) {
      mat_sub <- counts[, cells_in_clust, drop=FALSE]
      cluster_pct[, cls] <- rowMeans(mat_sub > 0)
    }
  }
  
  # 4. 计算 Z-score Matrix
  mat_exp <- cluster_avg
  # 匹配行名
  match_idx <- match(valid_markers, toupper(rownames(cluster_avg)))
  mat_exp <- mat_exp[match_idx, , drop=FALSE]
  rownames(mat_exp) <- valid_markers
  
  mat_z <- t(scale(t(mat_exp)))
  mat_z[is.na(mat_z)] <- 0 
  
  return(list(z_score = mat_z, pct = cluster_pct, valid_markers = valid_markers))
}

# =============================================================================
# 模块 3: 智能注释主函数 (接口更新)
# =============================================================================

#' 自动注释主函数
#' @param seu Seurat 对象
#' @param marker_db_file CSV路径
#' @param cluster_col 聚类分辨率列名
#' @param species 目标物种 ("Human"/"Mouse")
#' @param tissue 目标组织 (可选)
#' @param min_score 综合得分阈值
#' @param min_pct 关键 Marker 平均表达比例阈值
auto_annotate_robust <- function(seu, marker_db_file, 
                                 cluster_col = "RNA_snn_res.1",
                                 species = "Human",     # 新增参数
                                 tissue = NULL,         # 新增参数
                                 min_score = 0.15,      
                                 min_pct = 0.15,        
                                 max_mito = 25,         
                                 min_features = 200) {
  
  message(paste0("\n=== 开始自动注释: ", Project(seu), " ==="))
  
  # 1. 准备数据库 (支持传路径或已处理的列表)
  if (is.list(marker_db_file) && "markers" %in% names(marker_db_file)) {
    # 如果传入的是已经处理好的列表，直接用 (注意：这种情况下 species/tissue 筛选已在外部完成)
    db_info <- marker_db_file
    message(" -> 使用预加载的 Marker 列表")
  } else {
    # 如果传入的是文件路径，则根据参数进行加载和筛选
    db_info <- load_and_process_db(marker_db_file, species = species, tissue = tissue)
  }
  
  marker_list <- db_info$markers
  parent_map <- db_info$parents
  
  if (length(marker_list) == 0) {
    warning("筛选后的 Marker 列表为空，请检查 Species/Tissue 参数！")
    return(seu)
  }
  
  # 2. QC 预筛选
  message(" -> [1/4] QC 检测...")
  if (!"percent.mt" %in% colnames(seu@meta.data)) {
    mt_pattern <- if(any(grepl("^MT-", rownames(seu)))) "^MT-" else "^mt-"
    if(any(grepl(mt_pattern, rownames(seu)))) {
      seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = mt_pattern)
    } else { seu$percent.mt <- 0 }
  }
  if (!"nFeature_RNA" %in% colnames(seu@meta.data)) {
    seu$nFeature_RNA <- colSums(seu@assays$RNA@counts > 0)
  }
  
  qc_df <- seu@meta.data %>%
    group_by(!!sym(cluster_col)) %>%
    summarise(Mean_nFeature = mean(nFeature_RNA), Mean_Mito = mean(percent.mt)) %>% 
    as.data.frame()
  rownames(qc_df) <- qc_df[,1]
  
  # 3. 计算矩阵
  message(" -> [2/4] 计算特征矩阵...")
  mats <- calculate_matrices(seu, marker_list, cluster_col)
  
  if (is.null(mats)) {
    warning("无法在数据中匹配到任何 Marker 基因，跳过注释。")
    return(seu)
  }
  
  # 4. 循环打分与判定
  message(" -> [3/4] 智能打分与判定...")
  clusters <- colnames(mats$z_score)
  annot_res <- data.frame(
    Cluster = clusters, 
    Predicted_CellType = NA, 
    Predicted_Parent = NA,
    Score = NA,
    Match_Pct = NA,
    stringsAsFactors = FALSE
  )
  
  for(i in seq_along(clusters)) {
    cls <- clusters[i]
    
    # A. Low Quality 判定
    if (qc_df[cls, "Mean_nFeature"] < min_features || qc_df[cls, "Mean_Mito"] > max_mito) {
      annot_res$Predicted_CellType[i] <- paste0("Low_Quality_", cls)
      annot_res$Predicted_Parent[i] <- "Low_Quality"
      annot_res$Score[i] <- 0
      next 
    }
    
    # B. 计算所有类型得分
    n_types <- length(marker_list)
    temp_scores <- numeric(n_types)
    temp_pcts <- numeric(n_types)
    names(temp_scores) <- names(marker_list)
    names(temp_pcts) <- names(marker_list)
    
    for (ctype in names(marker_list)) {
      mks <- marker_list[[ctype]]
      targets <- intersect(mks, mats$valid_markers)
      
      if (length(targets) >= 3) {
        z_vals <- mats$z_score[targets, cls]
        pct_vals <- mats$pct[targets, cls]
        # 得分 = Z-score均值 * 表达比例均值
        temp_scores[ctype] <- mean(z_vals) * mean(pct_vals)
        temp_pcts[ctype] <- mean(pct_vals)
      } else {
        temp_scores[ctype] <- -1
        temp_pcts[ctype] <- 0
      }
    }
    
    # C. 最佳匹配与 Unknown 判定
    best_idx <- which.max(temp_scores)
    best_score <- temp_scores[best_idx]
    best_type <- names(temp_scores)[best_idx]
    best_match_pct <- temp_pcts[best_idx]
    
    annot_res$Score[i] <- best_score
    annot_res$Match_Pct[i] <- best_match_pct
    
    if (best_score < min_score || best_match_pct < min_pct) {
      annot_res$Predicted_CellType[i] <- paste0("Unknown_", cls)
      annot_res$Predicted_Parent[i] <- paste0("Unknown_", cls)
    } else {
      annot_res$Predicted_CellType[i] <- best_type
      p <- parent_map[[best_type]]
      annot_res$Predicted_Parent[i] <- ifelse(is.null(p), best_type, p)
    }
  }
  
  # 5. 映射回 Seurat 对象
  message(" -> [4/4] 写入 Metadata...")
  map_type <- annot_res$Predicted_CellType; names(map_type) <- annot_res$Cluster
  map_parent <- annot_res$Predicted_Parent; names(map_parent) <- annot_res$Cluster
  map_score <- annot_res$Score; names(map_score) <- annot_res$Cluster
  
  seu$predicted_celltype <- unname(map_type[as.character(seu@meta.data[[cluster_col]])])
  seu$predicted_parent <- unname(map_parent[as.character(seu@meta.data[[cluster_col]])])
  seu$predicted_score <- unname(map_score[as.character(seu@meta.data[[cluster_col]])])
  
  return(seu)
}


# =============================================================================
# LLM 注释结果校验与修正函数
# =============================================================================

# 定义校验函数 (如果之前没定义过)
validate_and_assign_ai_annotation <- function(seu, 
                                              ai_vector, 
                                              cluster_col = "RNA_snn_res.1",
                                              allowed_parents = c(
                                                "T cell", "B cell", "Plasma cell", "NK cell", 
                                                "Monocyte", "Macrophage", "Dendritic cell", 
                                                "Neutrophil", "Mast cell", "Megakaryocyte/Platelet", 
                                                "Erythrocyte", "Stem/Progenitor cell (Hematopoietic)",
                                                
                                                "Fibroblast", "Endothelial cell", "Pericyte", 
                                                "Smooth muscle cell", "Cardiomyocyte", "Skeletal muscle cell", 
                                                "Adipocyte", "Chondrocyte", "Osteoblast/Osteoclast", "Mesothelial cell",
                                                
                                                "Epithelial cell", "Hepatocyte", "Keratinocyte", 
                                                "Secretory cell", "Ciliated cell",
                                                
                                                "Neuron", "Glia",
                                                
                                                "Germ cell", "Trophoblast", "Stem/Progenitor cell (Non-hematopoietic)",
                                                "Unclassified"
                                              )) {
  
  message(">>> 开始校验 AI 注释结果...")
  
  # 1. 基础检查
  current_ids <- as.character(seu@meta.data[[cluster_col]])
  cluster_levels <- levels(seu@meta.data[[cluster_col]])
  
  # 检查是否覆盖所有 Cluster
  # 注意：这里我们取交集检查，防止AI漏掉某些Cluster
  missing_clusters <- setdiff(cluster_levels, names(ai_vector))
  if(length(missing_clusters) > 0) {
    stop(paste("错误: AI 生成的向量缺少以下 Cluster 的注释:", paste(missing_clusters, collapse=", ")))
  }
  
  # 映射全名
  full_labels <- ai_vector[current_ids]
  
  # 2. 拆分 CellType 和 Parent (正则)
  # 提取括号内 -> Parent
  extracted_parents <- gsub(".*\\((.*)\\)$", "\\1", full_labels)
  # 提取括号前 -> CellType (去空格)
  extracted_celltypes <- gsub("\\s*\\(.*\\)$", "", full_labels)
  
  # 3. 处理 Unknown / Low_quality
  special_mask <- grepl("Unknown_|Low_quality_", full_labels)
  
  if (any(special_mask)) {
    extracted_parents[special_mask] <- "Unclassified"
    # 保持原始名称 (如 Unknown_7)
    extracted_celltypes[special_mask] <- full_labels[special_mask] 
  }
  
  # 4. 强制标准化校验 Parent
  clean_parents <- extracted_parents
  invalid_parents <- clean_parents[!clean_parents %in% allowed_parents]
  
  if(length(invalid_parents) > 0) {
    warning_msg <- paste0(
      "\n[警告] AI 输出了标准列表之外的 Parent 名称:\n", 
      paste(unique(invalid_parents), collapse = ", "), 
      "\n -> 已自动归类为 'Unclassified'。"
    )
    warning(warning_msg)
    clean_parents[!clean_parents %in% allowed_parents] <- "Unclassified"
  }
  
  # 5. 写入 Seurat 对象 (【核心修复】：增加 unname)
  # Seurat 赋值时，如果向量带名字且名字不是细胞Barcode，会报错 No cell overlap
  # unname() 移除名字，仅按顺序赋值，解决此报错
  
  seu$AI_Annotation_Full <- unname(full_labels)
  seu$AI_CellType <- unname(extracted_celltypes)
  seu$AI_Parent <- unname(clean_parents)
  
  message(">>> 校验完成。注释统计如下 (Parent):")
  print(table(seu$AI_Parent))
  
  return(seu)
}
