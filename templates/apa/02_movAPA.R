#!/usr/bin/env Rscript

# =============================================================================
# movAPA 通用分析流程
# 支持命令行参数传递，适用于不同数据集和细胞类型
# =============================================================================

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

# ==============================================================================
# 1. 加载参数解析包
# ==============================================================================
if (!requireNamespace("optparse", quietly = TRUE)) {
  stop("Error: 'optparse' package is missing. Please install it in your library path.")
}

suppressPackageStartupMessages({
  library(optparse)
})

parse_bool_env <- function(value, default = FALSE) {
  if (is.null(value) || length(value) == 0 || is.na(value) || !nzchar(trimws(value))) {
    return(default)
  }
  tolower(trimws(value)) %in% c("1", "true", "t", "yes", "y")
}

# =============================================================================
# 定义命令行参数
# =============================================================================
option_list <- list(
  make_option(c("--lib_path"), type="character", default=NULL,
              help="自定义R库路径 (已在预处理阶段使用) [default: %default]"),
  
  make_option(c("-d", "--dataset"), type="character", default="GSE106543",
              help="数据集编号 [default: %default]"),
  
  make_option(c("-w", "--workdir"), type="character", 
              default="/s1/SHARE/03_scHDAPA/analysis",
              help="工作目录根路径 [default: %default]"),
  
  make_option(c("-r", "--renv"), type="character",
              default="/s1/SHARE/01_software/R_442_SeuratV5/library",
              help="R环境路径 (用于后续设置) [default: %default]"),
  
  make_option(c("-c", "--celltype"), type="character", default="all",
              help="细胞类型筛选，多个用逗号分隔，'all'表示所有 [default: %default]"),
  
  make_option(c("-l", "--label"), type="character", default="all",
              help="样本标签筛选 (label_1或label_2)，格式: label_name:value1,value2 [default: %default]"),
  
  make_option(c("--qc_min_cells"), type="integer", default=3,
              help="PA位点最少检测细胞数 [default: %default]"),
  
  make_option(c("--qc_min_sites"), type="integer", default=200,
              help="细胞最少检测PA位点数 [default: %default]"),
  
  make_option(c("--ref_annodb"), type="character",
              default="",
              help="参考BED路径。生产流程使用 PolyASite v3.0，不是 PolyA_DB。留空则跳过 [default: 跳过]"),
  
  make_option(c("--ext_3utr"), type="integer", default=2000,
              help="3'UTR延伸长度 [default: %default]"),
  
  make_option(c("--pd_min_dist"), type="integer", default=50,
              help="P/D位点最小距离 (bp) [default: %default]"),
  
  make_option(c("--pd_max_dist"), type="integer", default=10000,
              help="P/D位点最大距离 (bp) [default: %default]"),
  
  make_option(c("--pd_min_ratio"), type="numeric", default=0.1,
              help="P/D位点最小表达比例 [default: %default]"),
  
  make_option(c("--tot_pactag"), type="integer", default=20,
              help="DEPAC分析最小PAC tag数 [default: %default]"),
  
  make_option(c("--min_sum_pat"), type="integer", default=50,
              help="DEPAC分析最小总PAT数 [default: %default]"),
  
  make_option(c("--depac_padj"), type="numeric", default=0.05,
              help="DEPAC分析校正后p值阈值 [default: %default]"),
  
  make_option(c("--depac_value"), type="numeric", default=1,
              help="DEPAC分析效应值阈值 [default: %default]"),
  
  make_option(c("--rud_low_threshold"), type="numeric", default=0.5,
              help="RUD分析低阈值 [default: %default]"),
  
  make_option(c("--rud_high_threshold"), type="numeric", default=0.5,
              help="RUD分析高阈值 [default: %default]"),
  
  make_option(c("--skip_depac"), action="store_true", default=FALSE,
              help="跳过DEPAC差异分析 [default: %default]"),
  
  make_option(c("--skip_rud"), action="store_true", default=FALSE,
              help="跳过RUD细胞类型特异性分析 [default: %default]"),

  make_option(c("--skip_seurat_apa_assay"), action="store_true",
              default=parse_bool_env(Sys.getenv("SKIP_SEURAT_APA_ASSAY", unset = ""), FALSE),
              help="跳过把 smartRUD/PolyACounts 写入 Seurat assay，适用于超大对象 [default: %default]"),
  
  make_option(c("--output_prefix"), type="character", default="",
              help="输出文件前缀，留空则使用dataset名称 [default: %default]")
)

opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

# 设置输出文件前缀
if(opt$output_prefix == "") {
  opt$output_prefix <- opt$dataset
}

# =============================================================================
# 打印参数配置
# =============================================================================
cat("=============================================================================\n")
cat("movAPA 通用分析流程启动\n")
cat("=============================================================================\n")
cat("参数配置:\n")
cat(sprintf("  数据集: %s\n", opt$dataset))
cat(sprintf("  工作目录: %s\n", opt$workdir))
cat(sprintf("  细胞类型筛选: %s\n", opt$celltype))
cat(sprintf("  样本标签筛选: %s\n", opt$label))
cat(sprintf("  QC最少细胞数: %d\n", opt$qc_min_cells))
cat(sprintf("  QC最少位点数: %d\n", opt$qc_min_sites))
cat(sprintf("  输出前缀: %s\n", opt$output_prefix))
cat("=============================================================================\n\n")

# =============================================================================
# 设置R环境和加载包
# =============================================================================
message(">>> 配置R环境...")
.libPaths(c(opt$renv, .libPaths()))

message(">>> 加载必需的R包...")
suppressPackageStartupMessages({
  library(ggplot2)
  library(reshape2)
  library(ggsci)
  library(movAPA)
  library(umap)
  library(knitr)
  library(qs)
  library(tidyverse)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(Seurat)
  library(glue)
  library(pheatmap)
})

# =============================================================================
# 设置工作目录和路径
# =============================================================================
dataset_number <- opt$dataset
wd <- glue("{opt$workdir}/{dataset_number}/scripts/apa")

# 创建工作目录（如果不存在）
if(!dir.exists(wd)) {
  dir.create(wd, recursive = TRUE)
  message(glue("创建工作目录: {wd}"))
}

setwd(wd)
message(glue("当前工作目录: {getwd()}"))

# 定义输出目录
output_dir_apa <- glue("{opt$workdir}/{dataset_number}/outputs/apa")
figures_dir_apa <- glue("{opt$workdir}/{dataset_number}/figures/apa")
output_dir_rna <- glue("{opt$workdir}/{dataset_number}/outputs/rna")
figures_dir_rna <- glue("{opt$workdir}/{dataset_number}/figures/rna")

# 创建输出目录
for(dir_path in c(output_dir_apa, figures_dir_apa, output_dir_rna, figures_dir_rna)) {
  if(!dir.exists(dir_path)) {
    dir.create(dir_path, recursive = TRUE)
    message(glue("创建目录: {dir_path}"))
  }
}

# =============================================================================
# PART 1: 加载数据并同步 Seurat 和 PACds
# =============================================================================
message("\n=============================================================================")
message("PART 1: 加载数据并同步 Seurat 和 PACds")
message("=============================================================================\n")

# 动态查找匹配的PACds文件
pacds_filename_pattern <- glue("merged_PACds_{dataset_number}_.*\\.qs$")
pacds_files <- list.files(output_dir_apa, pattern = pacds_filename_pattern, full.names = TRUE)

if(length(pacds_files) == 0) {
  stop(glue("未找到匹配的PACds文件: {pacds_filename_pattern}"))
} else if(length(pacds_files) > 1) {
  warning(glue("找到多个匹配的PACds文件，使用第一个: {basename(pacds_files[1])}"))
}

message(glue(">>> 读取 PACds 文件: {basename(pacds_files[1])}"))
PACds <- qread(pacds_files[1])

cat("PACds 维度:\n")
cat(sprintf("  Counts: %d x %d\n", nrow(PACds@counts), ncol(PACds@counts)))
cat(sprintf("  Anno: %d x %d\n", nrow(PACds@anno), ncol(PACds@anno)))

head(PACds@anno, 10)

# 读入完成注释的seurat对象
seu_path <- glue("{output_dir_rna}/seu_annotated_AI_{dataset_number}.qs")

if(!file.exists(seu_path)) {
  stop(glue("未找到 Seurat 对象: {seu_path}"))
}

message(glue(">>> 读取 Seurat 对象: {basename(seu_path)}"))
seu <- qread(seu_path)
cat(sprintf("Seurat 维度: %d x %d\n", nrow(seu), ncol(seu)))

# 同步 Seurat 和 PACds 细胞维度
message(">>> 同步 Seurat 和 PACds 细胞维度...")

# 1. 确定交集细胞并排序
common_cell <- intersect(colnames(PACds@counts), colnames(seu))
cat(glue("GSE_ID: {dataset_number} | Common cells found: {length(common_cell)}\n"))

if(length(common_cell) == 0) {
  stop("No common cells between RNA and APA!")
}

# 2. 同步 Seurat (确保顺序)
seu <- seu[, common_cell]

# 3. 同步 PACds 细胞维度 (Counts 列 和 colData 行)
PACds@counts  <- PACds@counts[, common_cell]
PACds@colData <- PACds@colData[common_cell, , drop = FALSE]

# 4. 【关键步骤】将 RNA 的 AI 注释信息传递给 APA 模态
PACds@colData$AI_CellType <- seu$AI_CellType
PACds@colData$AI_Parent   <- seu$AI_Parent
for (extra_col in c("raw_barcode", "raw_Cell")) {
  if (extra_col %in% colnames(seu@meta.data)) {
    PACds@colData[[extra_col]] <- seu@meta.data[[extra_col]]
  }
}

# 5. 验证同步性
if(all(colnames(seu) == colnames(PACds@counts)) && 
   all(colnames(PACds@counts) == rownames(PACds@colData))) {
  success_msg <- glue("Successfully synchronized! Cells: {ncol(PACds@counts)}, PACs: {nrow(PACds@counts)}")
  message(success_msg)
} else {
  warning("Cell order mismatch detected! Please check Barcode alignment.")
}

# 验证
cat("\n同步后维度:\n")
cat(sprintf("  Seurat: %d x %d\n", nrow(seu), ncol(seu)))
cat(sprintf("  PACds Counts: %d x %d\n", nrow(PACds@counts), ncol(PACds@counts)))
cat(sprintf("  PACds colData: %d rows\n", nrow(PACds@colData)))

# 保存PACds对象
output_file <- glue("{output_dir_apa}/Final_AllCelltype_PACs_Before_qc_{opt$output_prefix}.qs")
qsave(PACds, output_file)
message(glue(">>> 保存文件: {basename(output_file)}"))

# 保存取完交集的RNA模态的Seurat对象
output_file <- glue("{output_dir_rna}/seu_intersect_annotated_AI_{opt$output_prefix}.qs")
qsave(seu, output_file)
message(glue(">>> 保存文件: {basename(output_file)}"))

# =============================================================================
# PART 2: PACds 过滤与质量控制 (QC)
# =============================================================================
message("\n=============================================================================")
message("PART 2: PACds 过滤与质量控制 (QC)")
message("=============================================================================\n")

# 1. 提取计数矩阵
count_matrix <- PACds@counts

# 2. 过滤策略：
# (1) 过滤覆盖度低的 PA 位点 (Sites): 至少在指定个细胞中有表达
sites_per_cell <- rowSums(count_matrix > 0)
sites_to_keep <- sites_per_cell >= opt$qc_min_cells
filtered_matrix_step1 <- count_matrix[sites_to_keep, ]

# (2) 过滤低质量细胞 (Cells): 至少检测到指定个 PA 位点
cells_per_site_filtered <- colSums(filtered_matrix_step1 > 0)
cells_to_keep <- cells_per_site_filtered >= opt$qc_min_sites
filtered_matrix_final <- filtered_matrix_step1[, cells_to_keep]

cat(glue("QC前维度: {nrow(count_matrix)} x {ncol(count_matrix)}\n"))
cat(glue("QC后维度: {nrow(filtered_matrix_final)} x {ncol(filtered_matrix_final)}\n"))

PACds@counts <- filtered_matrix_final
PACds@anno <- PACds@anno[rownames(filtered_matrix_final), ]
PACds@colData <- PACds@colData[colnames(filtered_matrix_final), , drop = FALSE]

ts <- seu[, colnames(PACds@counts)]
rm(seu)

# =============================================================================
# PART 3: 移除 Internal Priming (IP) 并进行注释
# =============================================================================
message("\n=============================================================================")
message("PART 3: 移除 Internal Priming (IP) 并进行注释")
message("=============================================================================\n")

# 1. 移除 IP (Internal Priming)
message(">>> 移除 Internal Priming...")
bsgenome <- BSgenome.Hsapiens.UCSC.hg38

PACdsIP <- removePACdsIP(PACds,
                         bsgenome,
                         returnBoth = TRUE,
                         up = -10,
                         dn = 10,
                         conA = 6,
                         sepA = 7)

# 2. Reference-BED annotation. Production passes PolyASite v3.0, not PolyA_DB.
if(opt$ref_annodb != "" && file.exists(opt$ref_annodb)){
  message(glue(">>> 使用参考 BED 注释 (production: PolyASite v3.0): {basename(opt$ref_annodb)}"))
  
  # 读取 annodb 文件并添加列名
  annodb <- read.table(opt$ref_annodb, header = FALSE)
  colnames(annodb) <- c("chr", "coord", "strand")
  
  # 转换为 PACds 对象
  annodb <- readPACds(annodb, colDataFile = NULL)
  
  ## find overlapping IPs
  # 检查 IP PACds 是否有 UPA_start/UPA_end 列（某些数据集可能缺失）
  ip_anno <- PACdsIP$ip@anno
  if ("UPA_start" %in% colnames(ip_anno) && "UPA_end" %in% colnames(ip_anno)) {
    ip_qry_mode <- "region"
  } else {
    message("  注意: IP PACds 缺少 UPA_start/UPA_end 列，改用 point 模式匹配")
    ip_qry_mode <- "point"
  }
  
  IP.ovp <- findOvpPACds(qryPACds = PACdsIP$ip,
                         sbjPACds = annodb,
                         d = 50,
                         qryMode = ip_qry_mode,
                         sbjMode = "point",
                         returnNonOvp = TRUE)
  
  # 合并真实的 PACs 和 重叠的 IPs
  anno <- rbind(PACdsIP$real@anno, IP.ovp$ovp@anno)
  count <- rbind(PACdsIP$real@counts, IP.ovp$ovp@counts)
  
  # 重建 PACds 对象
  PACds <- createPACdataset(counts = count, anno = anno)
  
  cat(glue(">>> 参考 BED 挽回 (production: PolyASite v3.0): {nrow(IP.ovp$ovp@anno)} 个 IP 位点被保留\n"))
  
} else {
  if(opt$ref_annodb != "" && !file.exists(opt$ref_annodb)){
    warning(glue("指定的 annodb 文件不存在: {opt$ref_annodb}"))
  }
  message(">>> 跳过参考 BED 注释（未提供参考文件或文件不存在；生产文件为 PolyASite v3.0）")
  PACds <- PACdsIP$real
}

# 恢复 colData
common_cells_step2 <- intersect(colnames(PACds@counts), rownames(ts@meta.data))
PACds@counts <- PACds@counts[, common_cells_step2]
PACds@colData <- ts@meta.data[common_cells_step2, ]

# 3. 基因组注释 (TxDb)
message(">>> 进行 TxDb 基因组注释...")
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
PACds <- annotatePAC(PACds, txdb)

PACds <- ext3UTRPACds(PACds, opt$ext_3utr) 

# 保存注释后的中间结果
output_file <- glue("{output_dir_apa}/Final_AllCelltype_PACs_After_Annotation_{opt$output_prefix}.qs")
qsave(PACds, output_file)
message(glue(">>> 保存文件: {basename(output_file)}"))

# =============================================================================
# PART 3.1: 筛选 3'UTR 区域并映射 Gene Symbol
# =============================================================================
message(">>> 筛选 3'UTR 区域并映射 Gene Symbol...")

# 1. 仅保留 3'UTR 区域
PACds <- PACds[PACds@anno$ftr == "3UTR"]

# 2. 映射 Entrez ID 到 Gene Symbol
PACds@anno$GeneSymbol <- mapIds(
  x = org.Hs.eg.db,
  keys = PACds@anno$gene,
  column = "SYMBOL",
  keytype = "ENTREZID",
  multiVals = "first"
)
PACds@anno$GeneSymbol <- unlist(PACds@anno$GeneSymbol)

PACds <- PACds[!is.na(PACds@anno$GeneSymbol), ]

# 3. 与 Seurat 对象 (ts) 的基因取交集
common_gene <- intersect(rownames(ts), unique(PACds@anno$GeneSymbol))
PACds@anno <- PACds@anno[PACds@anno$GeneSymbol %in% common_gene, ]
PACds@counts <- PACds@counts[rownames(PACds@anno), ]

# 4. 重命名 PAC ID
PACds <- get3UTRAPAds(PACds, sortPA = TRUE, choose2PA = NULL)

new_name <- paste(PACds@anno$GeneSymbol, PACds@anno$strand, PACds@anno$coord, PACds@anno$pdWhich, sep = "_")
if(any(duplicated(new_name))){
  warning("发现重复的 PAC ID,添加后缀...")
  new_name[duplicated(new_name)] <- paste0(new_name[duplicated(new_name)], ".dup")
}
rownames(PACds@counts) <- new_name
rownames(PACds@anno) <- new_name
scAPAtrapds3UTR <- PACds

scAPAtrapds3UTR@colData <- ts@meta.data
if(!"celltype" %in% colnames(scAPAtrapds3UTR@colData)){
  scAPAtrapds3UTR@colData$celltype <- scAPAtrapds3UTR@colData$AI_CellType
}

# 保存
output_file <- glue("{output_dir_apa}/AllCellType_scAPAtrapds3UTR_All_{opt$output_prefix}.qs")
qsave(scAPAtrapds3UTR, output_file)
message(glue(">>> 保存文件: {basename(output_file)}"))

output_file <- glue("{output_dir_rna}/Final_AllCelltype_final_Seurat_{opt$output_prefix}.qs")
qsave(ts, output_file)
message(glue(">>> 保存文件: {basename(output_file)}"))

message(glue(">>> 数据预处理完成！\nPACds: {nrow(scAPAtrapds3UTR@counts)} PACs, {ncol(scAPAtrapds3UTR@counts)} Cells"))

# =============================================================================
# PART 3.2: 识别 Proximal 和 Distal PAC 位点
# =============================================================================
message(">>> 识别 Proximal 和 Distal PAC 位点...")

# 【关键步骤】必须先运行 get3UTRAPApd 来识别每个基因的 P/D 位点
scAPAtrapds3UTR <- get3UTRAPApd(scAPAtrapds3UTR,
                                minDist = opt$pd_min_dist,
                                maxDist = opt$pd_max_dist,
                                minRatio = opt$pd_min_ratio,
                                fixDistal = FALSE)

cat(glue(">>> 识别完成！包含 P/D 信息的 PAC 数量: {sum(!is.na(scAPAtrapds3UTR@anno$pdWhich))}\n"))

# 更新 PAC ID（包含 P/D 信息）
scAPAtrapds3UTR@anno$gene <- scAPAtrapds3UTR@anno$GeneSymbol
rownames(scAPAtrapds3UTR@anno) <- rownames(scAPAtrapds3UTR@counts)

new_name_pd <- paste(scAPAtrapds3UTR@anno$GeneSymbol, 
                     scAPAtrapds3UTR@anno$strand, 
                     scAPAtrapds3UTR@anno$coord, 
                     scAPAtrapds3UTR@anno$pdWhich, 
                     sep = "_")

if(any(duplicated(new_name_pd))){
  warning("发现重复的 PAC ID (含P/D信息),添加后缀...")
  new_name_pd[duplicated(new_name_pd)] <- paste0(new_name_pd[duplicated(new_name_pd)], ".dup")
}

rownames(scAPAtrapds3UTR@counts) <- new_name_pd
rownames(scAPAtrapds3UTR@anno) <- new_name_pd

# 保存包含 P/D 信息的对象
output_file <- glue("{output_dir_apa}/AllCellType_scAPAtrapds3UTR_PD_{opt$output_prefix}.qs")
qsave(scAPAtrapds3UTR, output_file)
message(glue(">>> 保存文件: {basename(output_file)}"))

# =============================================================================
# PART 3.3: 计算 smartRUD 和 PolyA Counts
# =============================================================================
message(">>> 计算 smartRUD 和 PolyA Counts...")

smartRUD <- movAPAindex(scAPAtrapds3UTR, method = "smartRUD", choose2PA = "PD")
PolyACounts <- scAPAtrapds3UTR@counts

output_file <- glue("{output_dir_apa}/AllCellType_smartRUD_{opt$output_prefix}.qs")
qsave(smartRUD, output_file)
message(glue(">>> 保存文件: {basename(output_file)}"))

output_file <- glue("{output_dir_apa}/AllCellType_PolyACounts_{opt$output_prefix}.qs")
qsave(PolyACounts, output_file)
message(glue(">>> 保存文件: {basename(output_file)}"))

# =============================================================================
# PART 3.4: 将 APA 结果存入 Seurat 对象
# =============================================================================
message(">>> 将 APA 结果存入 Seurat 对象...")

common_cell_final <- intersect(colnames(ts), colnames(smartRUD))
ts <- ts[, common_cell_final]
smartRUD <- smartRUD[, common_cell_final]
PolyACounts <- PolyACounts[, common_cell_final]

final_seurat_path <- glue("{output_dir_apa}/AllCellType_smartRUD_PolyA_Counts_{opt$output_prefix}.qs")
if (opt$skip_seurat_apa_assay) {
  message(">>> 跳过 Seurat APA assay 写入；smartRUD/PolyACounts 已作为独立 qs 保存")
  ts$APA_assay_external <- TRUE
  ts$APA_smartRUD_file <- glue("AllCellType_smartRUD_{opt$output_prefix}.qs")
  ts$APA_PolyACounts_file <- glue("AllCellType_PolyACounts_{opt$output_prefix}.qs")
  if ("RNA" %in% Assays(ts)) DefaultAssay(ts) <- "RNA"
} else {
  ts[["scAPAtrap_PDUI"]] <- CreateAssayObject(counts = smartRUD)
  ts[["scAPAtrap_PolyA_Counts"]] <- CreateAssayObject(counts = PolyACounts)
  DefaultAssay(ts) <- "scAPAtrap_PDUI"
}
qsave(ts, final_seurat_path)
message(glue(">>> 分析完成，最终对象已保存至: {basename(final_seurat_path)}"))

# =============================================================================
# PART 4: DEPAC 差异分析 (可选)
# =============================================================================
if(!opt$skip_depac) {
  message("\n=============================================================================")
  message("PART 4: DEPAC 差异分析")
  message("=============================================================================\n")

  tryCatch({
    scAPAtrapds3UTR_Norm <- normalizePACds(scAPAtrapds3UTR, method = "TPM")
    scAPAtrapds3UTR_Flt <- subsetPACds(scAPAtrapds3UTR_Norm,
                                       totPACtag = opt$tot_pactag,
                                       noIntergenic = TRUE,
                                       verbose = TRUE)

    DEPAC <- movDEPAC(scAPAtrapds3UTR_Flt,
                      method = "chisq",
                      group = "celltype",
                      minSumPAT = opt$min_sum_pat,
                      chisqPadjust = TRUE)

    DEPACStat <- movStat(object = DEPAC,
                         padjThd = opt$depac_padj,
                         valueThd = opt$depac_value)

    print(DEPACStat$nsig)

    output_file <- glue("{output_dir_apa}/DEPAC_Result_Celltype_{opt$output_prefix}.qs")
    qsave(DEPAC, output_file)
    message(glue(">>> 保存文件: {basename(output_file)}"))

  }, error = function(e) {
    warning("DEPAC 分析出错，跳过: ", e$message)
  })
} else {
  message(">>> 跳过 DEPAC 分析 (--skip_depac)")
}

# =============================================================================
# PART 5: 细胞类型特异性 RUD 分析 (可选)
# =============================================================================
if(!opt$skip_rud) {
  message("\n=============================================================================")
  message("PART 5: 细胞类型特异性 RUD 分析")
  message("=============================================================================\n")
  
  # 重新加载数据
  scAPAtrapds3UTR_path <- glue("{output_dir_apa}/AllCellType_scAPAtrapds3UTR_All_{opt$output_prefix}.qs")
  scAPAtrapds3UTR <- qread(scAPAtrapds3UTR_path)
  
  # 更新基因注释
  scAPAtrapds3UTR@anno$gene <- scAPAtrapds3UTR@anno$GeneSymbol
  rownames(scAPAtrapds3UTR@anno) <- rownames(scAPAtrapds3UTR@counts)
  
  # 显示细胞分组信息
  cat(">>> 细胞类型分布:\n")
  print(table(scAPAtrapds3UTR@colData$celltype))
  
  if("label_1" %in% colnames(scAPAtrapds3UTR@colData)) {
    cat("\n>>> Label_1 分布:\n")
    print(table(scAPAtrapds3UTR@colData$label_1))
  }
  
  if("label_2" %in% colnames(scAPAtrapds3UTR@colData)) {
    cat("\n>>> Label_2 分布:\n")
    print(table(scAPAtrapds3UTR@colData$label_2))
  }
  
  # 筛选细胞类型
  if(opt$celltype != "all") {
    celltypes <- unlist(strsplit(opt$celltype, ","))
    message(glue(">>> 筛选细胞类型: {paste(celltypes, collapse=', ')}"))
    scAPAtrapds3UTR@colData <- scAPAtrapds3UTR@colData[scAPAtrapds3UTR@colData$celltype %in% celltypes, ]
  }
  
  # 筛选样本标签
  if(opt$label != "all") {
    label_parts <- unlist(strsplit(opt$label, ":"))
    if(length(label_parts) == 2) {
      label_col <- label_parts[1]  # e.g., "label_2"
      label_values <- unlist(strsplit(label_parts[2], ","))
      
      if(label_col %in% colnames(scAPAtrapds3UTR@colData)) {
        message(glue(">>> 筛选 {label_col}: {paste(label_values, collapse=', ')}"))
        scAPAtrapds3UTR@colData <- scAPAtrapds3UTR@colData[
          scAPAtrapds3UTR@colData[[label_col]] %in% label_values, 
        ]
      } else {
        warning(glue("标签列 {label_col} 不存在，跳过标签筛选"))
      }
    }
  }
  
  # 同步 counts 矩阵
  scAPAtrapds3UTR@counts <- scAPAtrapds3UTR@counts[
    , colnames(scAPAtrapds3UTR@counts) %in% rownames(scAPAtrapds3UTR@colData)
  ]
  
  cat(glue(">>> 筛选后细胞数: {ncol(scAPAtrapds3UTR@counts)}\n"))
  
  # 按细胞类型合并样本
  ds2 <- subsetPACds(scAPAtrapds3UTR, group = "celltype", pool = TRUE)
  counts_data <- as.data.frame(ds2@counts)
  
  # 定义 RUD 计算函数
  calculateRUD <- function(counts_data) {
    # 1. 筛选成对基因
    gene_names <- sub("[+-].*", "", rownames(counts_data))
    gene_counts <- table(gene_names)
    paired_genes <- names(gene_counts[gene_counts == 2])
    filtered_data <- counts_data[gene_names %in% paired_genes, ]
    
    cat("筛选: 保留", nrow(filtered_data), "/", nrow(counts_data), "行\n")
    
    # 2. 计算 RUD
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
    
    cat("RUD 计算完成:", nrow(RUD), "基因\n")
    
    return(as.data.frame(RUD))
  }
  
  # 计算 RUD
  gpi2 <- calculateRUD(counts_data)
  
  # 移除含有 NA 的行
  gpi2 <- gpi2[rowSums(is.na(gpi2)) == 0, ]
  
  # 按 RUD 均值排序
  gpi2 <- gpi2[order(rowMeans(abs(gpi2)), decreasing = TRUE), ]
  
  cat(glue("最终 RUD 矩阵维度: {nrow(gpi2)} genes x {ncol(gpi2)} cell types\n"))
  
  # 保存结果
  output_file <- glue("{output_dir_apa}/scAPAtrap_counts_{opt$output_prefix}.csv")
  write.csv(ds2@counts, output_file)
  message(glue(">>> 保存文件: {basename(output_file)}"))
  
  output_file <- glue("{output_dir_apa}/scAPAtrap_RUD_{opt$output_prefix}.csv")
  write.csv(gpi2, output_file)
  message(glue(">>> 保存文件: {basename(output_file)}"))

  # =============================================================================
  # PART 5.0: 导出 GPI 累积分布曲线所需 CSV (供前端 plotCummPAindex 联动)
  #   列: study_id, comparison, gene, cell_type, gpi_value
  # =============================================================================
  message(">>> 导出 GPI 累积分布 CSV...")

  db_output_dir_gpi <- glue("{opt$workdir}/{dataset_number}/outputs/database")
  if(!dir.exists(db_output_dir_gpi)) dir.create(db_output_dir_gpi, recursive = TRUE)

  # 辅助: 将 RUD 宽格式转为长格式
  rud_to_long <- function(rud_mat, comp_label, gran_label) {
    if (is.null(rud_mat) || length(dim(rud_mat)) != 2 || nrow(rud_mat) == 0 || ncol(rud_mat) == 0) {
      return(data.frame())
    }
    rud_mat$gene <- rownames(rud_mat)
    tidyr::pivot_longer(rud_mat, -gene,
                        names_to  = "cell_type",
                        values_to = "gpi_value") %>%
      dplyr::mutate(study_id    = opt$output_prefix,
                    comparison  = comp_label,
                    granularity = gran_label) %>%
      dplyr::select(study_id, comparison, granularity, gene, cell_type, gpi_value)
  }

  # 辅助: 对给定 PACds 按 celltype 列 pool 后计算 RUD
  calc_rud_for_pacds <- function(pacds_obj, ct_col) {
    tryCatch({
      if (!ct_col %in% colnames(pacds_obj@colData)) return(data.frame())
      pacds_obj@colData$celltype <- pacds_obj@colData[[ct_col]]
      pacds_obj@colData$celltype <- as.character(pacds_obj@colData$celltype)
      keep <- !is.na(pacds_obj@colData$celltype) & nzchar(pacds_obj@colData$celltype)
      if (sum(keep) < 20 || length(unique(pacds_obj@colData$celltype[keep])) < 1) return(data.frame())
      keep_cells <- rownames(pacds_obj@colData)[keep]
      keep_cells <- intersect(keep_cells, colnames(pacds_obj@counts))
      pacds_obj@counts <- pacds_obj@counts[, keep_cells, drop = FALSE]
      pacds_obj@colData <- pacds_obj@colData[keep_cells, , drop = FALSE]
      ds_tmp  <- subsetPACds(pacds_obj, group = "celltype", pool = TRUE)
      counts_tmp <- as.data.frame(ds_tmp@counts)
      if (length(dim(counts_tmp)) != 2 || nrow(counts_tmp) == 0 || ncol(counts_tmp) == 0) return(data.frame())
      rud_tmp <- calculateRUD(counts_tmp)
      if (is.null(rud_tmp) || length(dim(rud_tmp)) != 2 || nrow(rud_tmp) == 0) return(data.frame())
      rud_tmp[rowSums(is.na(rud_tmp)) == 0, , drop = FALSE]
    }, error = function(e) {
      message(glue("  GPI/RUD 跳过 {ct_col}: {e$message}"))
      data.frame()
    })
  }

  disease_col_gpi <- "std_Disease_State"
  has_disease_gpi <- disease_col_gpi %in% colnames(scAPAtrapds3UTR@colData) &&
                     length(unique(na.omit(scAPAtrapds3UTR@colData[[disease_col_gpi]]))) >= 2

  gpi_csv_list <- list()

  if(has_disease_gpi) {
    disease_states_gpi <- unique(scAPAtrapds3UTR@colData[[disease_col_gpi]])
    ctrl_pat_gpi <- "^(normal|control|healthy|ctrl|wt|wild.?type)$"
    ctrl_cands_gpi <- disease_states_gpi[grepl(ctrl_pat_gpi, disease_states_gpi, ignore.case = TRUE)]
    cond_pairs_gpi <- lapply(combn(disease_states_gpi, 2, simplify = FALSE), function(p) {
      if (p[1] %in% ctrl_cands_gpi) c(p[2], p[1]) else p
    })

    for(pair in cond_pairs_gpi) {
      comp_label <- glue("{pair[1]}_vs_{pair[2]}")
      pair_cells <- rownames(scAPAtrapds3UTR@colData)[
        scAPAtrapds3UTR@colData[[disease_col_gpi]] %in% pair
      ]
      pair_cells <- intersect(pair_cells, colnames(scAPAtrapds3UTR@counts))
      if(length(pair_cells) < 20) next

      pacds_gpi <- scAPAtrapds3UTR
      pacds_gpi@counts  <- pacds_gpi@counts[, pair_cells]
      pacds_gpi@colData <- pacds_gpi@colData[pair_cells, , drop = FALSE]

      # child (AI_CellType)
      rud_child <- calc_rud_for_pacds(pacds_gpi, "AI_CellType")
      if(nrow(rud_child) > 0)
        gpi_csv_list[[glue("{comp_label}_child")]] <- rud_to_long(rud_child, comp_label, "child")

      # parent (AI_Parent)
      rud_parent <- calc_rud_for_pacds(pacds_gpi, "AI_Parent")
      if(nrow(rud_parent) > 0)
        gpi_csv_list[[glue("{comp_label}_parent")]] <- rud_to_long(rud_parent, comp_label, "parent")
    }
  } else {
    # 单分组 fallback: comparison = "All"，直接用已计算的 gpi2（child 粒度）
    if(nrow(gpi2) > 0)
      gpi_csv_list[["All_child"]] <- rud_to_long(gpi2, "All", "child")

    # parent 粒度重新计算
    rud_parent_all <- calc_rud_for_pacds(scAPAtrapds3UTR, "AI_Parent")
    if(nrow(rud_parent_all) > 0)
      gpi_csv_list[["All_parent"]] <- rud_to_long(rud_parent_all, "All", "parent")
  }

  if(length(gpi_csv_list) > 0) {
    gpi_csv <- do.call(rbind, gpi_csv_list)
    out_gpi <- glue("{db_output_dir_gpi}/{opt$output_prefix}_gpi_distribution.csv")
    write.csv(gpi_csv, out_gpi, row.names = FALSE, quote = TRUE)
    message(glue(">>> 保存 CSV: {basename(out_gpi)} ({nrow(gpi_csv)} 行)"))
  }

  # =============================================================================
  # PART 5.1: 细胞类型特异性 Proximal/Distal PAS 分析
  # =============================================================================
  message(">>> 开始细胞类型特异性 PAS 分析...")

  # 创建输出目录
  pas_output_dir <- glue("{figures_dir_apa}/Proximal_Distal_{opt$output_prefix}")
  if(!dir.exists(pas_output_dir)) dir.create(pas_output_dir, recursive = TRUE)

  htCol <- c("#bd0026", "white", "#08519c")

  # 定义阈值分析函数
  analyze_specific_threshold <- function(df, low_threshold = 0.2, high_threshold = 0.2, mode = "proximal") {
    results <- list()
    for (col in colnames(df)) {
      other_cols <- setdiff(colnames(df), col)
      if(mode == "proximal") {
        specific_rows <- df[df[[col]] < low_threshold &
                              apply(df[other_cols], 1, function(x) all(x > high_threshold, na.rm = TRUE)), ]
      } else {
        specific_rows <- df[df[[col]] > high_threshold &
                              apply(df[other_cols], 1, function(x) all(x < low_threshold, na.rm = TRUE)), ]
      }
      results[[col]] <- list(count = nrow(specific_rows), rows = rownames(specific_rows), data = specific_rows)
    }
    return(results)
  }

  # 辅助: 对一个 RUD 矩阵做 Proximal/Distal 分析，返回 combined_df_final (已 z-score)
  run_pas_analysis <- function(rud_mat, comp_label, out_dir_sub) {
    if(!dir.exists(out_dir_sub)) dir.create(out_dir_sub, recursive = TRUE)

    ap <- analyze_specific_threshold(rud_mat, opt$rud_low_threshold, opt$rud_high_threshold, "proximal")
    ad <- analyze_specific_threshold(rud_mat, opt$rud_low_threshold, opt$rud_high_threshold, "distal")

    prox_list <- lapply(names(ap), function(ct) ap[[ct]]$data)
    dist_list <- lapply(names(ad), function(ct) ad[[ct]]$data)

    # 过滤出有数据的元素，防止全部为空时 do.call(rbind, ...) 返回 NULL
    prox_valid <- prox_list[sapply(prox_list, function(x) !is.null(x) && nrow(x) > 0)]
    dist_valid <- dist_list[sapply(dist_list, function(x) !is.null(x) && nrow(x) > 0)]
    df_prox <- if (length(prox_valid) > 0) do.call(rbind, prox_valid) else data.frame()
    df_dist <- if (length(dist_valid) > 0) do.call(rbind, dist_valid) else data.frame()

    if(nrow(df_prox) > 0) {
      df_prox <- as.data.frame(t(scale(t(df_prox))))
      qsave(df_prox, glue("{out_dir_sub}/Proximal_Final_{comp_label}.qs"))
      pdf(glue("{out_dir_sub}/Proximal_heatmap_{comp_label}.pdf"), height = 7, width = 5)
      pheatmap(df_prox, color = colorRampPalette(htCol)(100),
               cluster_rows = FALSE, cluster_cols = FALSE,
               show_rownames = FALSE, show_colnames = TRUE,
               breaks = seq(-2, 2, length.out = 101),
               main = glue("Proximal PAS - {comp_label}"),
               fontsize = 10, fontsize_col = 10, border_color = NA, scale = "none")
      dev.off()
    }

    if(nrow(df_dist) > 0) {
      df_dist <- as.data.frame(t(scale(t(df_dist))))
      qsave(df_dist, glue("{out_dir_sub}/Distal_Final_{comp_label}.qs"))
      pdf(glue("{out_dir_sub}/Distal_heatmap_{comp_label}.pdf"), height = 7, width = 5)
      pheatmap(df_dist, color = colorRampPalette(htCol)(100),
               cluster_rows = FALSE, cluster_cols = FALSE,
               show_rownames = FALSE, show_colnames = TRUE,
               breaks = seq(-2, 2, length.out = 101),
               main = glue("Distal PAS - {comp_label}"),
               fontsize = 10, fontsize_col = 10, border_color = NA, scale = "none")
      dev.off()
    }

    if(nrow(df_prox) > 0 && nrow(df_dist) > 0) {
      df_final <- rbind(df_prox, df_dist)
      pdf(glue("{out_dir_sub}/Combined_final_{comp_label}.pdf"), height = 7, width = 5)
      pheatmap(df_final, color = colorRampPalette(htCol)(100),
               cluster_rows = FALSE, cluster_cols = FALSE,
               show_rownames = FALSE, show_colnames = TRUE,
               breaks = seq(-2, 2, length.out = 101),
               main = glue("Cell Type-Specific PAS - {comp_label}"),
               fontsize = 10, fontsize_col = 10, border_color = NA, scale = "none")
      dev.off()
      return(list(proximal = df_prox, distal = df_dist, combined = df_final))
    }
    return(NULL)
  }

  # 检查是否有 disease_col 且多于1个分组
  disease_col_rud <- "std_Disease_State"
  has_disease_rud <- disease_col_rud %in% colnames(scAPAtrapds3UTR@colData) &&
                     length(unique(scAPAtrapds3UTR@colData[[disease_col_rud]])) >= 2

  csv_all_comparisons <- list()  # 收集所有 comparison 的长格式数据

  if(has_disease_rud) {
    # 按 disease_col 两两比较，每个 comparison 取两组合并细胞计算 RUD
    disease_states_rud <- unique(scAPAtrapds3UTR@colData[[disease_col_rud]])
    ctrl_pat_rud <- "^(normal|control|healthy|ctrl|wt|wild.?type)$"
    ctrl_cands_rud <- disease_states_rud[grepl(ctrl_pat_rud, disease_states_rud, ignore.case = TRUE)]
    cond_pairs_rud <- lapply(combn(disease_states_rud, 2, simplify = FALSE), function(p) {
      if (p[1] %in% ctrl_cands_rud) c(p[2], p[1]) else p
    })
    message(glue(">>> 按 {disease_col_rud} 分组，共 {length(cond_pairs_rud)} 对比较"))

    for(pair in cond_pairs_rud) {
      comp_label <- glue("{pair[1]}_vs_{pair[2]}")
      message(glue(">>> 处理 comparison: {comp_label}"))

      pair_cells <- rownames(scAPAtrapds3UTR@colData)[
        scAPAtrapds3UTR@colData[[disease_col_rud]] %in% pair
      ]
      pair_cells <- intersect(pair_cells, colnames(scAPAtrapds3UTR@counts))
      if(length(pair_cells) < 20) { message(glue("  跳过: 细胞数太少")); next }

      pacds_sub <- scAPAtrapds3UTR
      pacds_sub@counts  <- pacds_sub@counts[, pair_cells]
      pacds_sub@colData <- pacds_sub@colData[pair_cells, , drop = FALSE]

      # child 粒度 (AI_CellType)
      pacds_sub_child <- pacds_sub
      pacds_sub_child@colData$celltype <- pacds_sub_child@colData$AI_CellType
      ds_child  <- subsetPACds(pacds_sub_child, group = "celltype", pool = TRUE)
      rud_child <- calculateRUD(as.data.frame(ds_child@counts))
      rud_child <- rud_child[rowSums(is.na(rud_child)) == 0, ]

      # parent 粒度 (AI_Parent)
      pacds_sub_parent <- pacds_sub
      pacds_sub_parent@colData$celltype <- pacds_sub_parent@colData$AI_Parent
      ds_parent  <- subsetPACds(pacds_sub_parent, group = "celltype", pool = TRUE)
      rud_parent <- calculateRUD(as.data.frame(ds_parent@counts))
      rud_parent <- rud_parent[rowSums(is.na(rud_parent)) == 0, ]

      to_long <- function(df, pas_type_val, gran_label) {
        df$gene <- rownames(df)
        tidyr::pivot_longer(df, -gene, names_to = "cell_type", values_to = "z_score") %>%
          dplyr::mutate(comparison = comp_label, pas_type = pas_type_val,
                        study_id = opt$output_prefix, granularity = gran_label)
      }

      if(nrow(rud_child) > 0) {
        rud_child <- rud_child[order(rowMeans(abs(rud_child)), decreasing = TRUE), ]
        res_child <- run_pas_analysis(rud_child, comp_label, pas_output_dir)
        if(!is.null(res_child)) {
          csv_all_comparisons[[glue("{comp_label}_child_proximal")]] <- to_long(res_child$proximal, "Proximal", "child")
          csv_all_comparisons[[glue("{comp_label}_child_distal")]]   <- to_long(res_child$distal,   "Distal",   "child")
        }
      }
      if(nrow(rud_parent) > 0) {
        rud_parent <- rud_parent[order(rowMeans(abs(rud_parent)), decreasing = TRUE), ]
        res_parent <- run_pas_analysis(rud_parent, comp_label, pas_output_dir)
        if(!is.null(res_parent)) {
          csv_all_comparisons[[glue("{comp_label}_parent_proximal")]] <- to_long(res_parent$proximal, "Proximal", "parent")
          csv_all_comparisons[[glue("{comp_label}_parent_distal")]]   <- to_long(res_parent$distal,   "Distal",   "parent")
        }
      }
    }
  } else {
    # Fallback: 单分组，child + parent 各算一遍，comparison = All
    message(">>> 单分组 fallback: 使用全部细胞计算 RUD，comparison = All")
    comp_label <- "All"

    to_long <- function(df, pas_type_val, gran_label) {
      df$gene <- rownames(df)
      tidyr::pivot_longer(df, -gene, names_to = "cell_type", values_to = "z_score") %>%
        dplyr::mutate(comparison = comp_label, pas_type = pas_type_val,
                      study_id = opt$output_prefix, granularity = gran_label)
    }

    # child (gpi2 已是 AI_CellType 粒度)
    res_child <- run_pas_analysis(gpi2, comp_label, pas_output_dir)
    if(!is.null(res_child)) {
      csv_all_comparisons[["All_child_proximal"]] <- to_long(res_child$proximal, "Proximal", "child")
      csv_all_comparisons[["All_child_distal"]]   <- to_long(res_child$distal,   "Distal",   "child")
    }

    # parent (重新计算)
    scAPAtrapds3UTR_parent <- scAPAtrapds3UTR
    scAPAtrapds3UTR_parent@colData$celltype <- scAPAtrapds3UTR_parent@colData$AI_Parent
    ds_parent_all  <- subsetPACds(scAPAtrapds3UTR_parent, group = "celltype", pool = TRUE)
    rud_parent_all <- calculateRUD(as.data.frame(ds_parent_all@counts))
    rud_parent_all <- rud_parent_all[rowSums(is.na(rud_parent_all)) == 0, ]
    if(nrow(rud_parent_all) > 0) {
      rud_parent_all <- rud_parent_all[order(rowMeans(abs(rud_parent_all)), decreasing = TRUE), ]
      res_parent <- run_pas_analysis(rud_parent_all, comp_label, pas_output_dir)
      if(!is.null(res_parent)) {
        csv_all_comparisons[["All_parent_proximal"]] <- to_long(res_parent$proximal, "Proximal", "parent")
        csv_all_comparisons[["All_parent_distal"]]   <- to_long(res_parent$distal,   "Distal",   "parent")
      }
    }
  }

  build_pas_heatmap_from_gpi <- function(gpi_df, top_n = 100) {
    req <- c("study_id", "comparison", "granularity", "gene", "cell_type", "gpi_value")
    if(is.null(gpi_df) || nrow(gpi_df) == 0 || !all(req %in% colnames(gpi_df))) {
      return(data.frame())
    }

    gpi_df <- gpi_df %>%
      dplyr::filter(!is.na(gpi_value), !is.na(gene), !is.na(cell_type))
    if(nrow(gpi_df) == 0) return(data.frame())

    split_key <- interaction(gpi_df$comparison, gpi_df$granularity, drop = TRUE, sep = "|||")
    heatmap_list <- lapply(split(gpi_df, split_key), function(df) {
      comp <- unique(df$comparison)[1]
      gran <- unique(df$granularity)[1]

      wide <- df %>%
        dplyr::group_by(gene, cell_type) %>%
        dplyr::summarise(gpi_value = mean(gpi_value, na.rm = TRUE), .groups = "drop") %>%
        tidyr::pivot_wider(names_from = cell_type, values_from = gpi_value)
      if(nrow(wide) == 0 || ncol(wide) <= 1) return(NULL)

      mat_df <- as.data.frame(wide, check.names = FALSE)
      rownames(mat_df) <- mat_df$gene
      mat_df$gene <- NULL
      mat <- as.matrix(mat_df)
      storage.mode(mat) <- "numeric"
      keep <- rowSums(!is.na(mat)) > 0
      mat <- mat[keep, , drop = FALSE]
      if(nrow(mat) == 0 || ncol(mat) == 0) return(NULL)

      row_fill <- rowMeans(mat, na.rm = TRUE)
      for(i in seq_len(nrow(mat))) {
        mat[i, is.na(mat[i, ])] <- row_fill[i]
      }

      score <- apply(mat, 1, sd, na.rm = TRUE)
      score[is.na(score)] <- 0
      mat <- mat[order(score, decreasing = TRUE), , drop = FALSE]
      mat <- mat[seq_len(min(top_n, nrow(mat))), , drop = FALSE]

      z <- t(scale(t(mat)))
      if(!is.matrix(z) || length(dim(z)) != 2) {
        z <- matrix(z, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
      } else {
        dimnames(z) <- dimnames(mat)
      }
      z[is.na(z)] <- 0

      to_long <- function(zmat, pas_type, sign = 1) {
        z_df <- as.data.frame(zmat * sign, check.names = FALSE)
        z_df$gene <- rownames(zmat)
        tidyr::pivot_longer(z_df, -gene, names_to = "cell_type", values_to = "z_score") %>%
          dplyr::mutate(
            study_id = opt$output_prefix,
            modality = "APA",
            comparison = comp,
            granularity = gran,
            pas_type = pas_type,
            pct_expressed = NA_real_
          )
      }

      dplyr::bind_rows(
        to_long(z, "Distal", 1),
        to_long(z, "Proximal", -1)
      )
    })

    dplyr::bind_rows(heatmap_list)
  }

  if(length(csv_all_comparisons) == 0 && exists("gpi_csv") && nrow(gpi_csv) > 0) {
    fallback_heatmap <- build_pas_heatmap_from_gpi(gpi_csv)
    if(nrow(fallback_heatmap) > 0) {
      csv_all_comparisons[["gpi_fallback"]] <- fallback_heatmap
      message(glue(">>> PAS heatmap 阈值筛选无结果，已从 gpi_distribution 生成 fallback ({nrow(fallback_heatmap)} 行)"))
    }
  }

  # 保存 CSV（供前端联动）
  if(length(csv_all_comparisons) > 0) {
    db_output_dir <- glue("{opt$workdir}/{dataset_number}/outputs/database")
    if(!dir.exists(db_output_dir)) dir.create(db_output_dir, recursive = TRUE)

    pas_heatmap_csv <- do.call(rbind, csv_all_comparisons) %>%
      dplyr::mutate(modality = "APA", pct_expressed = NA_real_) %>%
      dplyr::select(study_id, modality, comparison, granularity, pas_type,
                    cell_type, gene, z_score, pct_expressed)

    out_csv <- glue("{db_output_dir}/{opt$output_prefix}_pas_heatmap.csv")
    write.csv(pas_heatmap_csv, out_csv, row.names = FALSE, quote = TRUE)
    message(glue(">>> 保存 CSV: {basename(out_csv)} ({nrow(pas_heatmap_csv)} 行)"))
  }

  message(">>> 细胞类型特异性 PAS 分析完成！")
  
} else {
  message(">>> 跳过 RUD 分析 (--skip_rud)")
}

# =============================================================================
# 完成
# =============================================================================
message("\n=============================================================================")
message("movAPA 通用分析流程完成!")
message("=============================================================================\n")
message(glue("数据集: {opt$dataset}"))
message(glue("输出前缀: {opt$output_prefix}"))
message(glue("输出目录: {output_dir_apa}"))
message("=============================================================================\n")
