#!/usr/bin/env Rscript
#===============================================================================
# bd_rhapsody STARsolo mtx -> 标准 10x v3 h5 转换 + rda 链接
#   源: /nas23/lab/Mingki/new_1/<GSE>/results/bd_rhapsody/<GSM>/
#         Solo.out/GeneFull/filtered/{matrix.mtx,barcodes.tsv,features.tsv}
#         APA.notails.onestep/scAPAtrapData.rda
#   目标: /s1/SHARE/03_scHDAPA/raw_data/<GSE>/<GSM>/
#         <GSM>_filtered_feature_bc_matrix.h5
#         barcode_map.csv  (safe barcode used in Seurat -> original BD barcode)
#         APA.notails.onestep/scAPAtrapData.rda  (symlink)
#
# 用法: Rscript bd_mtx_to_h5.R <GSE_ID>
#===============================================================================
.libPaths("/s1/SHARE/01_software/R_442_SeuratV5/library")
suppressMessages({
  library(Matrix)
  library(hdf5r)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("用法: Rscript bd_mtx_to_h5.R <GSE_ID>")
GSE <- args[1]

SRC_ROOT <- "/nas23/lab/Mingki/new_1"
TGT_ROOT <- "/s1/SHARE/03_scHDAPA/raw_data"
GENOME   <- "GRCh38"   # bd 数据均为人类 ENSG
SAMPLE_GROUPING_FILE <- "/s1/SHARE/03_scHDAPA/summary/metadata/outputs/sample_grouping_info_nas23_new1_12_20260614.csv"

bd_dir <- file.path(SRC_ROOT, GSE, "results", "bd_rhapsody")
if (!dir.exists(bd_dir)) stop(paste("源目录不存在:", bd_dir))

gsm_dirs <- list.dirs(bd_dir, recursive = FALSE)
gsm_dirs <- gsm_dirs[grepl("/GSM", gsm_dirs)]
cat(sprintf("[%s] 发现 %d 个 GSM\n", GSE, length(gsm_dirs)))

allowed_gsms_from_metadata <- function(gse) {
  if (!file.exists(SAMPLE_GROUPING_FILE)) return(NULL)
  meta <- read.csv(SAMPLE_GROUPING_FILE, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("GSE_ID", "GSM_ID") %in% colnames(meta))) return(NULL)
  meta <- meta[meta$GSE_ID == gse, , drop = FALSE]
  if (nrow(meta) == 0) return(NULL)

  text_cols <- intersect(c("char_library_type", "title", "description"), colnames(meta))
  if (length(text_cols) == 0) return(NULL)
  lib_text <- apply(meta[, text_cols, drop = FALSE], 1, function(x) paste(x, collapse = " "))
  lib_text <- tolower(lib_text)

  keep <- grepl("\\bmrna\\b|\\brna\\b|transcript|gene expression", lib_text)
  drop <- grepl("\\badt\\b|antibody-derived|\\bsto\\b|sequence tag", lib_text)
  keep <- keep & !drop

  if (!any(keep)) return(NULL)
  meta$GSM_ID[keep]
}

allowed_gsms <- allowed_gsms_from_metadata(GSE)
if (!is.null(allowed_gsms)) {
  before_n <- length(gsm_dirs)
  gsm_dirs <- gsm_dirs[basename(gsm_dirs) %in% allowed_gsms]
  cat(sprintf(
    "[%s] sample grouping 指定转录组库 %d/%d 个 GSM: %s\n",
    GSE, length(gsm_dirs), before_n, paste(basename(gsm_dirs), collapse = ",")
  ))
}

write_10x_h5 <- function(mat, ids, names_, h5_path) {
  # mat: dgCMatrix, genes x cells
  if (file.exists(h5_path)) file.remove(h5_path)
  h5 <- H5File$new(h5_path, mode = "w")
  on.exit(h5$close_all(), add = TRUE)
  g <- h5$create_group("matrix")
  g[["barcodes"]] <- colnames(mat)
  g[["data"]]     <- as.integer(mat@x)
  g[["indices"]]  <- as.integer(mat@i)      # 0-based row idx (dgCMatrix)
  g[["indptr"]]   <- as.integer(mat@p)      # 0-based col ptr
  g[["shape"]]    <- as.integer(dim(mat))   # c(nGenes, nCells)
  fg <- g$create_group("features")
  ng <- nrow(mat)
  fg[["id"]]           <- ids
  fg[["name"]]         <- names_
  fg[["feature_type"]] <- rep("Gene Expression", ng)
  fg[["genome"]]       <- rep(GENOME, ng)
  fg[["_all_tag_keys"]] <- "genome"
}

ok <- 0; fail <- 0
for (gd in gsm_dirs) {
  gsm <- basename(gd)
  filt <- file.path(gd, "Solo.out", "GeneFull", "filtered")
  mtx_f <- file.path(filt, "matrix.mtx")
  bc_f  <- file.path(filt, "barcodes.tsv")
  ft_f  <- file.path(filt, "features.tsv")
  rda_src <- file.path(gd, "APA.notails.onestep", "scAPAtrapData.rda")

  if (!all(file.exists(c(mtx_f, bc_f, ft_f)))) {
    cat(sprintf("  [跳过] %s: 缺 mtx/barcodes/features\n", gsm)); fail <- fail + 1; next
  }

  tgt_gsm_dir <- file.path(TGT_ROOT, GSE, gsm)
  dir.create(tgt_gsm_dir, recursive = TRUE, showWarnings = FALSE)
  h5_path <- file.path(tgt_gsm_dir, paste0(gsm, "_filtered_feature_bc_matrix.h5"))

  res <- tryCatch({
    mat <- readMM(mtx_f)                       # genes x cells (dgTMatrix)
    mat <- as(mat, "CsparseMatrix")            # -> dgCMatrix
    bc  <- readLines(bc_f)
    ft  <- read.delim(ft_f, header = FALSE, stringsAsFactors = FALSE)
    if (ncol(ft) < 2) ft$V2 <- ft$V1
    stopifnot(nrow(mat) == nrow(ft), ncol(mat) == length(bc))

    # Seurat derives orig.ident from cell names using "_" as a delimiter.
    # BD Rhapsody barcodes often contain multiple "_" components, so store a
    # safe barcode in the H5 while preserving the original barcode for BAM CB
    # tag matching during BigWig generation.
    raw_bc <- bc
    safe_bc <- gsub("_", "-", raw_bc, fixed = TRUE)
    if (anyDuplicated(safe_bc)) {
      stop("Sanitized barcode collision detected after '_' -> '-' conversion")
    }
    colnames(mat) <- safe_bc
    write_10x_h5(mat, ids = ft$V1, names_ = ft$V2, h5_path = h5_path)

    barcode_map <- data.frame(
      GSM_ID = gsm,
      raw_barcode = raw_bc,
      safe_barcode = safe_bc,
      raw_Cell = paste0(gsm, "#", raw_bc),
      safe_Cell = paste0(gsm, "#", safe_bc),
      stringsAsFactors = FALSE
    )
    write.csv(
      barcode_map,
      file.path(tgt_gsm_dir, "barcode_map.csv"),
      row.names = FALSE,
      quote = TRUE
    )

    # 链接 rda
    if (file.exists(rda_src)) {
      tgt_rda_dir <- file.path(tgt_gsm_dir, "APA.notails.onestep")
      dir.create(tgt_rda_dir, recursive = TRUE, showWarnings = FALSE)
      tgt_rda <- file.path(tgt_rda_dir, "scAPAtrapData.rda")
      if (file.exists(tgt_rda) || file.symlink(rda_src, tgt_rda)) {} else
        file.copy(rda_src, tgt_rda, overwrite = TRUE)
    }
    TRUE
  }, error = function(e) { cat(sprintf("  [失败] %s: %s\n", gsm, conditionMessage(e))); FALSE })

  if (isTRUE(res)) {
    cat(sprintf("  [成功] %s  (%d genes x %d cells)\n", gsm, nrow(readMM(mtx_f)), length(readLines(bc_f))))
    ok <- ok + 1
  } else fail <- fail + 1
}
cat(sprintf("[%s] 完成: 成功 %d, 失败/跳过 %d\n", GSE, ok, fail))
