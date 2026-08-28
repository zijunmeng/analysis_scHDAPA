#! /usr/bin/Rscript
# 05_rna_annotation_llm.R
# LLM 细胞亚群自动注释流程 (ellmer + GLM-5)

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
  stop("Error: 'optparse' package is missing.")
}
library(optparse)

# ==============================================================================
# 2. 定义参数
# ==============================================================================
option_list <- list(
  make_option(c("--lib_path"), type = "character", default = NULL, help = "Custom R library path"),
  make_option(c("--work_dir"), type = "character", default = NULL, help = "Working directory"),
  make_option(c("-i", "--input_file"), type = "character", help = "Path to input qs file (seu_clustered.qs)"),
  make_option(c("-d", "--dataset"), type = "character", help = "Dataset ID (e.g. GSE106543)"),
  make_option(c("-o", "--out_dir"), type = "character", default = "../../outputs/rna", help = "Output directory"),
  make_option(c("-p", "--plot_dir"), type = "character", default = "../../figures/rna", help = "Plot directory"),
  make_option(c("--api_key_file"), type = "character", default = "/s1/SHARE/03_scHDAPA/refs/api_keys/glm5_api.txt", help = "Path to LLM API key/config file"),
  make_option(c("--base_url"), type = "character", default = NULL, help = "OpenAI-compatible API base URL"),
  make_option(c("--prompt_file"), type = "character", default = "/s1/SHARE/03_scHDAPA/refs/rna/自动化注释提示词v42.md", help = "Path to prompt template"),
  make_option(c("--metadata_base"), type = "character", default = "/s1/SHARE/03_scHDAPA/summary/metadata", help = "Metadata base directory"),
  make_option(c("--cluster_res"), type = "character", default = "RNA_snn_res.1", help = "Clustering resolution column"),
  make_option(c("--model"), type = "character", default = NULL, help = "LLM model name"),
  make_option(c("--max_tokens"), type = "integer", default = 4096L, help = "Max output tokens"),
  make_option(c("--utils_path"), type = "character", default = "../utils/utils.R", help = "Path to utils.R")
)

opt <- parse_args(OptionParser(option_list = option_list))

# ==============================================================================
# 3. 设置工作目录与加载业务包
# ==============================================================================
if (!is.null(opt$work_dir)) {
  if (!dir.exists(opt$work_dir)) stop(sprintf("Working directory not found: %s", opt$work_dir))
  setwd(opt$work_dir)
  cat(sprintf("[Info] Working directory set to: %s\n", getwd()))
}

if (file.exists(opt$utils_path)) {
  source(opt$utils_path)
} else {
  stop(sprintf("Utils file not found at: %s", opt$utils_path))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(qs)
  library(glue)
  library(ggplot2)
  library(ellmer)
  library(jsonlite)
})

# ==============================================================================
# 4. 提取参数
# ==============================================================================
dataset_number    <- opt$dataset
outs_dir          <- opt$out_dir
plots_dir         <- opt$plot_dir
target_cluster_col <- opt$cluster_res
metadata_base     <- opt$metadata_base

if (!dir.exists(outs_dir)) dir.create(outs_dir, recursive = TRUE)
if (!dir.exists(plots_dir)) dir.create(plots_dir, recursive = TRUE)

# ==============================================================================
# 5. 读取 LLM API 配置
# ==============================================================================
if (!file.exists(opt$api_key_file)) {
  stop(glue("错误: 未找到 API Key 文件 '{opt$api_key_file}'"))
}

read_llm_config <- function(path) {
  lines <- trimws(readLines(path, warn = FALSE))
  lines <- lines[nzchar(lines) & !grepl("^#", lines)]
  if (length(lines) == 0) stop(glue("错误: API 配置文件为空: {path}"))

  cfg <- list()
  kv_lines <- grep("^[A-Za-z0-9_.-]+\\s*=", lines, value = TRUE)

  if (length(kv_lines) == 0) {
    cfg$api_key <- lines[1]
    return(cfg)
  }

  for (line in kv_lines) {
    parts <- strsplit(line, "=", fixed = TRUE)[[1]]
    key <- trimws(parts[1])
    value <- trimws(paste(parts[-1], collapse = "="))
    value <- sub("^['\"]", "", value)
    value <- sub("['\"]$", "", value)
    cfg[[key]] <- value
  }

  if (is.null(cfg$api_key) || !nzchar(cfg$api_key)) {
    stop(glue("错误: API 配置文件缺少 api_key: {path}"))
  }

  cfg
}

pick_first_nonempty <- function(...) {
  values <- list(...)
  for (value in values) {
    if (!is.null(value) && length(value) > 0 && !is.na(value[1]) && nzchar(trimws(value[1]))) {
      return(trimws(value[1]))
    }
  }
  NULL
}

llm_config <- read_llm_config(opt$api_key_file)
api_key <- llm_config$api_key
api_base_url <- pick_first_nonempty(
  opt$base_url,
  Sys.getenv("LLM_BASE_URL", unset = ""),
  llm_config$base_url,
  "https://open.bigmodel.cn/api/paas/v4"
)
api_model <- pick_first_nonempty(
  opt$model,
  Sys.getenv("LLM_MODEL", unset = ""),
  llm_config$model,
  "glm-5"
)
api_provider <- pick_first_nonempty(llm_config$model_provider, "OpenAI-compatible")
llm_fallback_mode <- tolower(trimws(Sys.getenv("LLM_FALLBACK_MODE", unset = "none")))
if (!llm_fallback_mode %in% c("none", "heuristic")) llm_fallback_mode <- "none"

message(glue(">>> LLM API 配置已加载: provider={api_provider}, model={api_model}, base_url={api_base_url}"))

# ==============================================================================
# 6. 获取 Disease, Tissue, Summary
# ==============================================================================
selected_columns_file <- Sys.getenv("SELECTED_COLUMNS_FILE", unset = "")
if (selected_columns_file == "") {
  selected_columns_file <- glue("{metadata_base}/outputs/gse_list_selected_columns.csv")
}
selected_cols <- read.csv(selected_columns_file, stringsAsFactors = FALSE)
match_row <- selected_cols[selected_cols$Accession == dataset_number, ]
if (nrow(match_row) == 0) {
  stop(glue("错误: 在 {selected_columns_file} 中未找到 {dataset_number}"))
}
dataset_summary <- match_row$Summary[1]
if (is.na(dataset_summary) || dataset_summary == "NA") dataset_summary <- ""
if (nchar(dataset_summary) > 500) {
  dataset_summary <- substr(dataset_summary, 1, 500)
  dataset_summary <- paste0(dataset_summary, "...")
}
message(glue(">>> Summary 已获取 ({nchar(dataset_summary)} 字符)"))

extracted_gse <- read.csv(glue("{metadata_base}/inputs/extracted_gse_data.csv"),
                          stringsAsFactors = FALSE)
match_ext <- extracted_gse[extracted_gse$GSE_ID == dataset_number, ]
if (nrow(match_ext) == 0) {
  warning(glue("警告: 在 extracted_gse_data.csv 中未找到 {dataset_number}，Disease/Tissue 将使用 'Unknown'"))
  dataset_disease <- "Unknown"
  dataset_tissue  <- "Unknown"
} else {
  dataset_disease <- ifelse(is.na(match_ext$Disease[1]) | match_ext$Disease[1] == "",
                            "Unknown", match_ext$Disease[1])
  dataset_tissue  <- ifelse(is.na(match_ext$Tissue[1]) | match_ext$Tissue[1] == "",
                            "Unknown", match_ext$Tissue[1])
}
message(glue(">>> Disease: {dataset_disease} | Tissue: {dataset_tissue}"))

# ==============================================================================
# 7. 加载 Seurat 对象 & 整合标准化 metadata
# ==============================================================================
seu_clustered <- qread(opt$input_file)
message(glue(">>> 已加载 Seurat 对象: {opt$input_file}"))

message(">>> 正在整合标准化 metadata 到 Seurat 对象...")
std_meta_file <- glue("{metadata_base}/outputs/standardized_gse_metadata_merged.csv")
std_meta <- read.csv(std_meta_file, stringsAsFactors = FALSE)

std_meta_sub <- std_meta[std_meta$GSE_ID == dataset_number, ]
message(glue(">>> standardized_gse_metadata_merged.csv 中 {dataset_number} 共有 {nrow(std_meta_sub)} 个样本"))

cell_sample_from_name <- if (any(grepl("#", colnames(seu_clustered)))) {
  sub("#.*$", "", colnames(seu_clustered))
} else {
  as.character(seu_clustered$orig.ident)
}

seu_samples <- unique(as.character(seu_clustered$orig.ident))
cell_samples <- unique(cell_sample_from_name)
meta_samples <- unique(std_meta_sub$GSM_ID)

cell_gsm <- as.character(seu_clustered$orig.ident)
common_samples <- intersect(seu_samples, meta_samples)

if (any(grepl("#", colnames(seu_clustered)))) {
  prefix_overlap <- length(intersect(cell_samples, meta_samples))
  orig_overlap <- length(intersect(seu_samples, meta_samples))
  if (prefix_overlap > 0 && prefix_overlap >= orig_overlap) {
    message(">>> 检测到 barcode 前缀样本更可靠，优先使用 cell barcode 前缀作为 orig.ident")
    cell_gsm <- cell_sample_from_name
    seu_clustered$orig.ident <- cell_gsm
    seu_samples <- unique(as.character(seu_clustered$orig.ident))
    common_samples <- intersect(seu_samples, meta_samples)
  }
}

if (length(common_samples) == 0 && length(intersect(cell_samples, meta_samples)) > 0) {
  message(">>> orig.ident 与 metadata 无交集，改用 cell barcode 前缀匹配 metadata")
  cell_gsm <- cell_sample_from_name
  seu_clustered$orig.ident <- cell_gsm
  common_samples <- intersect(cell_samples, meta_samples)
}

only_in_seu <- setdiff(unique(cell_gsm), meta_samples)
only_in_meta <- setdiff(meta_samples, unique(cell_gsm))

message(glue(">>> Seurat 对象样本数(orig.ident): {length(seu_samples)}"))
message(glue(">>> Seurat 对象样本数(cell前缀): {length(cell_samples)}"))
message(glue(">>> Metadata 样本数: {length(meta_samples)}"))
message(glue(">>> 共有样本数: {length(common_samples)}"))

if (length(only_in_seu) > 0) {
  warning(glue("以下样本在 Seurat 中存在但 metadata 中缺失: {paste(only_in_seu, collapse = ', ')}"))
}
if (length(only_in_meta) > 0) {
  warning(glue("以下样本在 metadata 中存在但 Seurat 中缺失: {paste(only_in_meta, collapse = ', ')}"))
}
meta_lookup <- std_meta_sub[!duplicated(std_meta_sub$GSM_ID), ]
rownames(meta_lookup) <- meta_lookup$GSM_ID

if (length(common_samples) == 0) {
  sample_ids <- sort(unique(cell_sample_from_name))

  if (length(sample_ids) == nrow(meta_lookup) && length(sample_ids) > 0) {
    warning("Seurat 样本名与 GSM_ID 无交集，但样本数量一致；按排序顺序建立临时映射")
    meta_lookup <- meta_lookup[seq_along(sample_ids), , drop = FALSE]
    rownames(meta_lookup) <- sample_ids
    cell_gsm <- cell_sample_from_name
    seu_clustered$orig.ident <- cell_gsm
  } else {
    warning("Seurat 样本名与 metadata 无法一一匹配；使用数据集级别 metadata 填充所有细胞")
    dataset_source <- ifelse(nrow(std_meta_sub) > 0 && any(nzchar(std_meta_sub$Source)),
                             std_meta_sub$Source[nzchar(std_meta_sub$Source)][1], dataset_tissue)
    dataset_tissue2 <- ifelse(nrow(std_meta_sub) > 0 && any(nzchar(std_meta_sub$Tissue)),
                              std_meta_sub$Tissue[nzchar(std_meta_sub$Tissue)][1], dataset_tissue)
    dataset_disease2 <- ifelse(nrow(std_meta_sub) > 0 && any(nzchar(std_meta_sub$Disease_State)),
                               std_meta_sub$Disease_State[nzchar(std_meta_sub$Disease_State)][1], dataset_disease)
    meta_lookup <- data.frame(
      GSE_ID = dataset_number,
      GSM_ID = unique(cell_gsm),
      Source = dataset_source,
      Tissue = dataset_tissue2,
      Disease_State = dataset_disease2,
      stringsAsFactors = FALSE
    )
    rownames(meta_lookup) <- meta_lookup$GSM_ID
  }
}

seu_clustered$std_Source        <- meta_lookup[cell_gsm, "Source"]
seu_clustered$std_Tissue        <- meta_lookup[cell_gsm, "Tissue"]
seu_clustered$std_Disease_State <- meta_lookup[cell_gsm, "Disease_State"]

message(">>> Metadata 整合完成，各字段统计:")
print(table(seu_clustered$std_Tissue, useNA = "ifany"))
print(table(seu_clustered$std_Disease_State, useNA = "ifany"))
print(table(seu_clustered$std_Source, useNA = "ifany"))

# ==============================================================================
# 7.5 Helper functions (annotation repair & rescue)
# ==============================================================================
allowed_parents <- c(
  "T cell", "B cell", "Plasma cell", "NK cell", "Innate lymphoid cell",
  "Monocyte", "Macrophage", "Dendritic cell", "Neutrophil", "Eosinophil",
  "Basophil", "Mast cell", "Megakaryocyte/Platelet", "Erythrocyte",
  "Stem/Progenitor cell (Hematopoietic)", "Fibroblast", "Endothelial cell",
  "Pericyte", "Smooth muscle cell", "Cardiomyocyte", "Skeletal muscle cell",
  "Adipocyte", "Chondrocyte", "Osteoblast/Osteoclast", "Mesothelial cell",
  "Epithelial cell", "Hepatocyte", "Keratinocyte", "Secretory cell",
  "Ciliated cell", "Neuroendocrine cell", "Melanocyte", "Steroidogenic cell",
  "Neuron", "Glia", "Germ cell", "Trophoblast",
  "Stem/Progenitor cell (Non-hematopoietic)", "Unclassified"
)

get_tissue_addendum <- function(tissue, summary_text = "") {
  txt <- tolower(paste(tissue, summary_text))
  out <- c(
    "Additional strict rules for this dataset:",
    "- Unclassified is the last resort. If AI_CellType already implies a valid lineage, AI_Parent must not be Unclassified.",
    "- Plasmacytoid dendritic cell requires at least 2 of: CLEC4C, IL3RA, TCF4, GZMB, IRF7, SERPINF1, IFITM1, JCHAIN.",
    "- If CD79A, CD79B, MS4A1, CD74, BANK1, HVCN1 dominate and pDC markers are weak, prefer B cell."
  )
  if (grepl("kidney|renal|neph", txt)) {
    out <- c(out, "",
      "Kidney / developmental kidney addendum:",
      "- Cap mesenchyme cell / nephron progenitor cell -> Stem/Progenitor cell (Non-hematopoietic).",
      "- Renal vesicle cell -> usually Stem/Progenitor cell (Non-hematopoietic); use Epithelial cell only when a mature epithelial/tubular program clearly dominates.",
      "- Podocyte / proximal tubule / distal tubule / loop of Henle / collecting duct -> Epithelial cell.",
      "- Juxtaglomerular cell -> Smooth muscle cell.",
      "- Mesangial cell -> Pericyte.",
      "- Do NOT use Unclassified for cap mesenchyme, nephron progenitor, renal vesicle, podocyte, tubule, loop of Henle, collecting duct or juxtaglomerular lineages."
    )
  }
  paste(out, collapse = "\n")
}

parse_marker_genes <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character(0))
  parts <- trimws(unlist(strsplit(x, ";")))
  sub("\\[.*$", "", parts)
}

count_hits <- function(genes, gene_set) sum(gene_set %in% genes)

infer_parent_from_celltype <- function(celltype) {
  if (is.na(celltype) || !nzchar(trimws(celltype))) return(NA_character_)
  ct <- tolower(trimws(celltype))
  if (grepl("cap mesenchyme|nephron progenitor|renal vesicle", ct)) return("Stem/Progenitor cell (Non-hematopoietic)")
  if (grepl("podocyte|proximal tubule|distal tubule|collecting duct|loop of henle|cholangiocyte|ductal|enterocyte|ciliated|club cell|goblet|paneth|urothelial|epithelial", ct)) return("Epithelial cell")
  if (grepl("juxtaglomerular|smooth muscle", ct)) return("Smooth muscle cell")
  if (grepl("mesangial|pericyte", ct)) return("Pericyte")
  if (grepl("fibroblast|myofibroblast|caf", ct)) return("Fibroblast")
  if (grepl("endothelial|lsec", ct)) return("Endothelial cell")
  if (grepl("plasmacytoid dendritic|\\bpdc\\b|dendritic", ct)) return("Dendritic cell")
  if (grepl("macrophage|kupffer", ct)) return("Macrophage")
  if (grepl("monocyte", ct)) return("Monocyte")
  if (grepl("plasma cell|plasmablast", ct)) return("Plasma cell")
  if (grepl("b cell", ct)) return("B cell")
  if (grepl("\\bnk\\b", ct)) return("NK cell")
  if (grepl("gamma-delta t|regulatory t|cd4|cd8|t cell", ct)) return("T cell")
  NA_character_
}

repair_annotation_table <- function(ann_df, llm_data) {
  marker_map <- setNames(lapply(llm_data$Top20_Marker_Genes, parse_marker_genes), llm_data$Cluster_ID)
  ann_df$AI_Parent  <- trimws(ann_df$AI_Parent)
  ann_df$AI_CellType <- trimws(ann_df$AI_CellType)
  for (i in seq_len(nrow(ann_df))) {
    cl    <- as.character(ann_df$cluster[i])
    genes <- marker_map[[cl]]
    if (!(ann_df$AI_Parent[i] %in% allowed_parents)) ann_df$AI_Parent[i] <- "Unclassified"
    inferred <- infer_parent_from_celltype(ann_df$AI_CellType[i])
    if (ann_df$AI_Parent[i] == "Unclassified" && !is.na(inferred)) ann_df$AI_Parent[i] <- inferred
    pdc_hits <- count_hits(genes, c("CLEC4C","IL3RA","TCF4","GZMB","IRF7","SERPINF1","IFITM1","JCHAIN"))
    b_hits   <- count_hits(genes, c("CD79A","CD79B","MS4A1","CD74","BANK1","HVCN1","CD37"))
    if (grepl("plasmacytoid dendritic|\\bpdc\\b", ann_df$AI_CellType[i], ignore.case = TRUE) &&
        pdc_hits < 2 && b_hits >= 2) {
      ann_df$AI_Parent[i]   <- "B cell"
      ann_df$AI_CellType[i] <- "Unspecified B cell"
    }
  }
  ann_df
}

fill_missing_annotations <- function(ann_df, llm_data) {
  marker_map <- setNames(lapply(llm_data$Top20_Marker_Genes, parse_marker_genes), llm_data$Cluster_ID)
  missing_parent <- is.na(ann_df$AI_Parent) | !nzchar(ann_df$AI_Parent)
  missing_celltype <- is.na(ann_df$AI_CellType) | !nzchar(ann_df$AI_CellType)

  for (i in seq_len(nrow(ann_df))) {
    cl <- as.character(ann_df$cluster[i])
    genes <- marker_map[[cl]]

    if (missing_parent[i]) {
      inferred <- infer_parent_from_celltype(ann_df$AI_CellType[i])
      ann_df$AI_Parent[i] <- if (!is.na(inferred)) inferred else "Unclassified"
    }

    if (missing_celltype[i]) {
      top_gene <- if (length(genes) > 0) genes[1] else NA_character_
      ann_df$AI_CellType[i] <- if (!is.na(top_gene) && nzchar(top_gene)) {
        paste0("Unknown_", cl, "_", top_gene)
      } else {
        paste0("Unknown_", cl)
      }
    }
  }

  ann_df
}

complete_annotation_table <- function(annotation, llm_data) {
  extract_field <- function(x, field) {
    if (!is.null(x[[field]])) as.character(x[[field]]) else NA_character_
  }

  llm_clusters <- if (is.null(annotation$cluster_annotations)) character(0) else names(annotation$cluster_annotations)
  all_clusters <- as.character(llm_data$Cluster_ID)

  ann_df <- data.frame(
    cluster = all_clusters,
    AI_Parent = NA_character_,
    AI_CellType = NA_character_,
    stringsAsFactors = FALSE
  )

  if (length(llm_clusters) > 0) {
    parsed_df <- data.frame(
      cluster = llm_clusters,
      AI_Parent = vapply(annotation$cluster_annotations, extract_field, character(1), field = "AI_Parent"),
      AI_CellType = vapply(annotation$cluster_annotations, extract_field, character(1), field = "AI_CellType"),
      stringsAsFactors = FALSE
    )
    parsed_df <- parsed_df[!duplicated(parsed_df$cluster), , drop = FALSE]
    idx <- match(parsed_df$cluster, ann_df$cluster)
    ok <- !is.na(idx)
    ann_df$AI_Parent[idx[ok]] <- parsed_df$AI_Parent[ok]
    ann_df$AI_CellType[idx[ok]] <- parsed_df$AI_CellType[ok]
  }

  ann_df <- fill_missing_annotations(ann_df, llm_data)
  ann_df <- repair_annotation_table(ann_df, llm_data)
  ann_df <- fill_missing_annotations(ann_df, llm_data)
  ann_df
}

rescue_proliferating_parent <- function(seu_obj, ann_df, cluster_col) {
  target <- ann_df$cluster[
    ann_df$AI_Parent == "Unclassified" &
    grepl("^Proliferating", ann_df$AI_CellType, ignore.case = TRUE)]
  if (length(target) == 0) return(ann_df)
  avg_expr <- AverageExpression(seu_obj, assays = "RNA", group.by = cluster_col, slot = "data")$RNA
  # 保护：avg_expr 必须是矩阵且至少有2列才能计算相关性
  if (!is.matrix(avg_expr) || ncol(avg_expr) < 2) return(ann_df)
  cor_mat  <- suppressWarnings(cor(avg_expr, method = "spearman"))
  for (cl in target) {
    if (!(cl %in% colnames(cor_mat))) next
    refs <- ann_df[ann_df$cluster != cl & ann_df$AI_Parent != "Unclassified", , drop = FALSE]
    if (nrow(refs) == 0) next
    sims     <- cor_mat[cl, as.character(refs$cluster)]
    best_idx <- which.max(sims)
    if (length(best_idx) == 1 && is.finite(sims[best_idx]) && sims[best_idx] > 0.35) {
      ann_df$AI_Parent[ann_df$cluster == cl] <- refs$AI_Parent[best_idx]
      if (tolower(ann_df$AI_CellType[ann_df$cluster == cl]) == "proliferating cell")
        ann_df$AI_CellType[ann_df$cluster == cl] <- paste("Proliferating", refs$AI_CellType[best_idx])
    }
  }
  ann_df
}

# ==============================================================================
# 8. FindAllMarkers (Cluster Level) + 生成 LLM 输入
# ==============================================================================
DefaultAssay(seu_clustered) <- "RNA"
Idents(seu_clustered) <- seu_clustered@meta.data[[target_cluster_col]]

message(">>> 正在进行第一次 FindAllMarkers (Cluster Level)...")
start_time <- Sys.time()
cluster_markers <- FindAllMarkers(
  seu_clustered, only.pos = TRUE, min.pct = 0.10,
  logfc.threshold = 0.15, verbose = FALSE
)
message(glue(">>> Cluster Markers 计算完成，耗时: {round(difftime(Sys.time(), start_time, units = 'mins'), 2)} 分钟"))

noise_genes_pattern <- "^ENSG|^[0-9]|^LOC|^LINC|^AC[0-9]|^AL[0-9]|^AP[0-9]|^MT-|^RPS|^RPL|^HB[AB]"

qc_stats <- seu_clustered@meta.data %>%
  dplyr::group_by(Cluster = !!sym(target_cluster_col)) %>%
  dplyr::summarise(
    Cell_Count = n(),
    Mean_nGene = round(mean(nFeature_RNA), 0),
    Mean_Mito_Pct = round(mean(percent.mt), 2),
    .groups = "drop"
  )

llm_data <- cluster_markers %>%
  dplyr::filter(!grepl(noise_genes_pattern, gene)) %>%
  dplyr::mutate(
    delta_pct    = pct.1 - pct.2,
    marker_score = avg_log2FC * pmax(delta_pct, 0.05)
  ) %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = marker_score, n = 20, with_ties = FALSE) %>%
  dplyr::mutate(
    Marker_Stats = sprintf("%s[log2FC=%.2f|pct1=%.2f|pct2=%.2f]", gene, avg_log2FC, pct.1, pct.2)
  ) %>%
  dplyr::summarise(Top20_Marker_Genes = paste(Marker_Stats, collapse = "; "), .groups = "drop") %>%
  dplyr::left_join(qc_stats, by = c("cluster" = "Cluster")) %>%
  dplyr::rename(Cluster_ID = cluster) %>%
  dplyr::select(Cluster_ID, Cell_Count, Mean_nGene, Mean_Mito_Pct, Top20_Marker_Genes)

write.csv(llm_data, glue("{outs_dir}/markers_for_llm_{dataset_number}.csv"), row.names = FALSE)
message(glue(">>> LLM 待注释文件已导出至: {outs_dir}/markers_for_llm_{dataset_number}.csv"))

# ==============================================================================
# 9. 调用 GLM API 进行自动注释 (ellmer + JSON)
# ==============================================================================
prompt_template_file <- opt$prompt_file
if (!file.exists(prompt_template_file)) {
  stop(glue("错误: 未找到提示词文件 '{prompt_template_file}'"))
}
system_prompt <- paste(readLines(prompt_template_file, warn = FALSE), collapse = "\n")
system_prompt <- gsub("\\[e\\.g\\., Liver\\]", glue("[{dataset_tissue}]"), system_prompt)
system_prompt <- gsub("\\[e\\.g\\., Hepatocellular Carcinoma\\]", glue("[{dataset_disease}]"), system_prompt)

# 替换 prompt 末尾 Output Requirement 为 JSON-only 格式
system_prompt <- sub(
  "12\\. Output Requirement[\\s\\S]*$",
  paste(
    "12. Output Requirement",
    "Return ONLY one valid JSON object with this structure:",
    '{"cluster_annotations": {"0": {"AI_Parent": "B cell", "AI_CellType": "Memory B cell"}}}',
    "Do not wrap the JSON in markdown code fences.",
    "Do not output explanations or extra text.",
    sep = "\n"
  ),
  system_prompt, perl = TRUE
)

# 追加组织特异性规则
system_prompt <- paste(system_prompt, "", get_tissue_addendum(dataset_tissue, dataset_summary), sep = "\n\n")

message(glue(">>> 提示词已填充: Species=Human, Tissue={dataset_tissue}, Disease={dataset_disease}"))

csv_content <- paste(capture.output(write.csv(llm_data, row.names = FALSE)), collapse = "\n")

summary_context <- ""
if (nchar(dataset_summary) > 0) {
  summary_context <- paste("Study Background (from GEO):", dataset_summary, "", sep = "\n")
}

json_instruction <- paste(
  "Return ONLY one valid JSON object.",
  'Required schema: {"cluster_annotations": {"0": {"AI_Parent": "B cell", "AI_CellType": "Memory B cell"}}}',
  "Use cluster IDs exactly as provided.",
  "AI_Parent must be one exact allowed MajorType string.",
  "No markdown code fences. No comments. No explanations.",
  sep = "\n"
)

user_message <- paste(
  summary_context,
  "Please annotate the following single-cell RNA-seq clusters:",
  "", csv_content, "", json_instruction,
  sep = "\n"
)

message(glue(">>> 正在使用 ellmer 调用 {api_model} API 进行自动注释..."))
api_start_time <- Sys.time()

# 设置 ellmer 超时为 10 分钟 (默认 300 秒对长 prompt 不够)
options(ellmer_timeout_s = 600)

max_retries <- 3
api_response <- NULL
annotation <- NULL
api_failure_reason <- NA_character_
fallback_used <- FALSE

for (attempt in seq_len(max_retries)) {
  message(glue(">>> API 请求 (尝试 {attempt}/{max_retries}), model={api_model}"))
  
  api_response <- tryCatch({
    chat <- chat_openai_compatible(
      base_url      = api_base_url,
      model         = api_model,
      credentials   = function() api_key,
      system_prompt = system_prompt,
      params        = params(max_tokens = opt$max_tokens),
      api_args      = list(response_format = list(type = "json_object"))
    )
    chat$chat(user_message)
  }, error = function(e) {
    api_failure_reason <<- e$message
    warning(glue("API 调用出错 (尝试 {attempt}/{max_retries}): {e$message}"))
    NULL
  })
  
  if (!is.null(api_response) && nzchar(trimws(api_response))) {
    message(glue(">>> API 响应长度: {nchar(api_response)} 字符"))
    annotation <- tryCatch(
      jsonlite::fromJSON(api_response, simplifyVector = FALSE),
      error = function(e) {
        warning(glue("JSON 解析失败 (尝试 {attempt}/{max_retries}): {e$message}"))
        NULL
      }
    )
    if (!is.null(annotation) && !is.null(annotation$cluster_annotations)) {
      break
    }
    warning(glue("API 返回缺少 cluster_annotations 或结构不完整 (尝试 {attempt}/{max_retries})"))
  }
  
  if (attempt == max_retries) {
    api_failure_reason <- pick_first_nonempty(
      api_failure_reason,
      "API 多次返回空内容、非法 JSON 或缺少 cluster_annotations"
    )
    if (llm_fallback_mode == "heuristic") {
      fallback_used <- TRUE
      message(glue(">>> API 失败，启用 heuristic fallback: {api_failure_reason}"))
      annotation <- list(cluster_annotations = list())
      api_response <- "{}"
      break
    }
    fail_status_file <- glue("{outs_dir}/annotation_status_{dataset_number}.txt")
    writeLines(
      c(
        "status=FAILED",
        glue("reason={api_failure_reason}"),
        glue("model={api_model}"),
        glue("base_url={api_base_url}")
      ),
      fail_status_file
    )
    stop(glue(
      "API 多次返回空内容、非法 JSON 或缺少 cluster_annotations，请检查输入长度或 API 配额。失败原因: {api_failure_reason}"
    ))
  }
  warning(glue("API 返回空内容 (尝试 {attempt}/{max_retries})"))
  Sys.sleep(2^attempt)
}

message(glue(">>> API 调用成功，耗时: {round(difftime(Sys.time(), api_start_time, units = 'secs'), 1)} 秒，正在解析结果..."))
if (!fallback_used) {
  writeLines(api_response, glue("{outs_dir}/api_response_{dataset_number}.json"))
}

# ==============================================================================
# 10. 解析 JSON & 应用注释
# ==============================================================================
if (is.null(annotation$cluster_annotations)) {
  stop("错误: API 返回 JSON 中缺少 cluster_annotations")
}

ann_df <- complete_annotation_table(annotation, llm_data)
ann_df <- rescue_proliferating_parent(seu_clustered, ann_df, target_cluster_col)
ann_df$annotation_method <- if (fallback_used) "HEURISTIC_FALLBACK" else "LLM"

write.csv(ann_df, glue("{outs_dir}/cluster_annotation_table_{dataset_number}.csv"), row.names = FALSE)
message(">>> AI 注释修正后结果:")
print(ann_df)

cell_cluster <- as.character(seu_clustered@meta.data[[target_cluster_col]])
seu_clustered$AI_Parent   <- ann_df$AI_Parent[match(cell_cluster, ann_df$cluster)]
seu_clustered$AI_CellType <- ann_df$AI_CellType[match(cell_cluster, ann_df$cluster)]
seu_clustered$annotation_method <- ann_df$annotation_method[match(cell_cluster, ann_df$cluster)]

if (any(is.na(seu_clustered$AI_Parent)) || any(is.na(seu_clustered$AI_CellType))) {
  stop("错误: 有 cluster 未被成功映射到 AI 注释")
}

message(">>> 注释结果统计:")
print(table(seu_clustered$AI_Parent))
print(table(seu_clustered$AI_CellType))

qsave(seu_clustered, glue("{outs_dir}/seu_annotated_AI_{dataset_number}.qs"))
message(glue(">>> 注释对象已保存至: {outs_dir}/seu_annotated_AI_{dataset_number}.qs"))

if (fallback_used) {
  fail_status_file <- glue("{outs_dir}/annotation_status_{dataset_number}.txt")
  writeLines(
    c(
      "status=FALLBACK",
      glue("reason={api_failure_reason}"),
      glue("model={api_model}"),
      glue("base_url={api_base_url}"),
      "mode=heuristic"
    ),
    fail_status_file
  )
  message(glue(">>> 已写入 fallback 状态: {fail_status_file}"))
}

# ==============================================================================
# 11. CellType Level Markers + 可视化
# ==============================================================================
Idents(seu_clustered) <- "AI_CellType"

message(">>> 正在进行第二次 FindAllMarkers (CellType Level)...")
start_time <- Sys.time()
celltype_markers <- FindAllMarkers(
  seu_clustered, only.pos = TRUE, min.pct = 0.25,
  logfc.threshold = 0.25, verbose = FALSE
)
message(glue(">>> CellType Markers 计算完成，耗时: {round(difftime(Sys.time(), start_time, units = 'mins'), 2)} 分钟"))

alphabetical_levels <- sort(unique(as.character(seu_clustered$AI_CellType)))
seu_clustered$AI_CellType <- factor(seu_clustered$AI_CellType, levels = alphabetical_levels)
Idents(seu_clustered) <- "AI_CellType"

valid_top2_genes <- celltype_markers %>%
  dplyr::filter(!grepl(noise_genes_pattern, gene)) %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 2, wt = avg_log2FC) %>%
  dplyr::arrange(factor(cluster, levels = alphabetical_levels)) %>%
  dplyr::pull(gene) %>%
  unique() %>%
  intersect(rownames(seu_clustered))

dotplot_data <- DotPlot(seu_clustered, features = valid_top2_genes, cluster.idents = FALSE)$data

df_for_plotjs <- dotplot_data %>%
  dplyr::select(
    CellType = id, Gene = features.plot,
    PercentExpressed = pct.exp, AverageExpressionScaled = avg.exp.scaled
  ) %>%
  dplyr::mutate(CellTypeOrder = as.numeric(CellType))

write.csv(df_for_plotjs, glue("{outs_dir}/dotplot_data_for_plotjs_{dataset_number}.csv"), row.names = FALSE)

# 统一 schema 输出（child 粒度）
db_dir <- sub("/rna$", "/database", outs_dir)
if (!dir.exists(db_dir)) dir.create(db_dir, recursive = TRUE)

rna_heatmap_child <- df_for_plotjs %>%
  dplyr::transmute(
    study_id      = dataset_number,
    modality      = "RNA",
    comparison    = "All",
    granularity   = "child",
    pas_type      = NA_character_,
    cell_type     = CellType,
    gene          = Gene,
    z_score       = AverageExpressionScaled,
    pct_expressed = PercentExpressed
  )

write.csv(rna_heatmap_child, glue("{db_dir}/{dataset_number}_rna_dotplot.csv"), row.names = FALSE)

p_dot <- DotPlot(seu_clustered, features = valid_top2_genes, cols = c("lightgrey", "#E64B35FF")) +
  RotatedAxis() +
  scale_y_discrete(limits = rev) +
  labs(title = glue("Top Markers: {dataset_number}"), y = "Cell Type") +
  theme(panel.border = element_rect(fill = NA, color = "black", linewidth = 1))

ggsave(glue("{plots_dir}/{dataset_number}_top2_markers_dotplot.pdf"), p_dot, width = 10, height = 6)

# --- AI_Parent Level: Top 5 Markers DotPlot ---
Idents(seu_clustered) <- "AI_Parent"

message(">>> 正在进行 FindAllMarkers (AI_Parent Level)...")
start_time <- Sys.time()
parent_markers <- FindAllMarkers(
  seu_clustered, only.pos = TRUE, min.pct = 0.25,
  logfc.threshold = 0.25, verbose = FALSE
)
message(glue(">>> AI_Parent Markers 计算完成，耗时: {round(difftime(Sys.time(), start_time, units = 'mins'), 2)} 分钟"))

parent_levels <- sort(unique(as.character(seu_clustered$AI_Parent)))
seu_clustered$AI_Parent <- factor(seu_clustered$AI_Parent, levels = parent_levels)
Idents(seu_clustered) <- "AI_Parent"

valid_top5_parent_genes <- parent_markers %>%
  dplyr::filter(!grepl(noise_genes_pattern, gene)) %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 5, wt = avg_log2FC) %>%
  dplyr::arrange(factor(cluster, levels = parent_levels)) %>%
  dplyr::pull(gene) %>%
  unique() %>%
  intersect(rownames(seu_clustered))

p_dot_parent <- DotPlot(seu_clustered, features = valid_top5_parent_genes, cols = c("lightgrey", "#E64B35FF")) +
  RotatedAxis() +
  scale_y_discrete(limits = rev) +
  labs(title = glue("Top 5 Markers by Parent Category: {dataset_number}"), y = "Parent Category") +
  theme(panel.border = element_rect(fill = NA, color = "black", linewidth = 1))

ggsave(glue("{plots_dir}/{dataset_number}_top5_parent_markers_dotplot.pdf"), p_dot_parent, width = 12, height = 6)
message(glue(">>> AI_Parent DotPlot 已保存: {plots_dir}/{dataset_number}_top5_parent_markers_dotplot.pdf"))

# parent 粒度统一 schema 输出，追加到 rna_dotplot.csv
dotplot_parent_data <- DotPlot(seu_clustered, features = valid_top5_parent_genes, cluster.idents = FALSE)$data
rna_heatmap_parent <- dotplot_parent_data %>%
  dplyr::transmute(
    study_id      = dataset_number,
    modality      = "RNA",
    comparison    = "All",
    granularity   = "parent",
    pas_type      = NA_character_,
    cell_type     = as.character(id),
    gene          = as.character(features.plot),
    z_score       = avg.exp.scaled,
    pct_expressed = pct.exp
  )

# 追加到已有的 child 粒度文件
rna_dotplot_file <- glue("{db_dir}/{dataset_number}_rna_dotplot.csv")
if (file.exists(rna_dotplot_file)) {
  existing <- read.csv(rna_dotplot_file, stringsAsFactors = FALSE)
  write.csv(rbind(existing, rna_heatmap_parent), rna_dotplot_file, row.names = FALSE)
} else {
  write.csv(rna_heatmap_parent, rna_dotplot_file, row.names = FALSE)
}
message(glue(">>> RNA dotplot (parent) 已追加到: {rna_dotplot_file}"))

# 恢复 Idents 为 AI_CellType
Idents(seu_clustered) <- "AI_CellType"

# ==============================================================================
# 12. 注释后 UMAP 可视化
# ==============================================================================
p_umap_celltype <- DimPlot(seu_clustered, reduction = "umap", group.by = "AI_CellType",
                           label = TRUE, repel = TRUE, label.size = 3) +
  labs(title = glue("{dataset_number} - Cell Type (AI Annotation)")) +
  theme(legend.position = "right")

ggsave(glue("{plots_dir}/{dataset_number}_UMAP_AI_CellType.pdf"), p_umap_celltype, width = 12, height = 8)

p_umap_parent <- DimPlot(seu_clustered, reduction = "umap", group.by = "AI_Parent",
                         label = TRUE, repel = TRUE, label.size = 4) +
  labs(title = glue("{dataset_number} - Parent Category (AI Annotation)")) +
  theme(legend.position = "right")

ggsave(glue("{plots_dir}/{dataset_number}_UMAP_AI_Parent.pdf"), p_umap_parent, width = 10, height = 8)

message(glue(">>> UMAP 图已保存: {plots_dir}/{dataset_number}_UMAP_AI_CellType.pdf"))
message(glue(">>> UMAP 图已保存: {plots_dir}/{dataset_number}_UMAP_AI_Parent.pdf"))

message(glue(">>> 可视化数据和预览图已保存在 {outs_dir} 和 {plots_dir}"))
message(">>> 自动化注释流程完成！")
