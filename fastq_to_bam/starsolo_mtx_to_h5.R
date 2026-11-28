#!/usr/bin/env Rscript
#===============================================================================
# STARsolo non-10x mtx -> standard 10x v3 h5 + raw barcode map
#
# Source layout:
#   <SRC_ROOT>/<GSE>/results/{dropseq,bd_rhapsody}/<GSM>/
#     Solo.out/<MATRIX_SUBDIR>/{matrix.mtx,barcodes.tsv,features.tsv}
#     APA.notails.onestep/scAPAtrapData.rda
#
# Target layout:
#   <TGT_ROOT>/<GSE>/<GSM>/
#     <GSM>_filtered_feature_bc_matrix.h5
#     barcode_map.csv
#     APA.notails.onestep/scAPAtrapData.rda
#
# barcode_map.csv is written for every sample. For Drop-seq raw == safe; for BD
# Rhapsody underscores are converted to "-" for Seurat while raw_barcode is kept
# for BAM CB tag matching.
#===============================================================================
.libPaths("/s1/SHARE/01_software/R_442_SeuratV5/library")
suppressMessages({
  library(Matrix)
  library(hdf5r)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript starsolo_mtx_to_h5.R <GSE_ID> [SRC_ROOT] [TGT_ROOT] [MATRIX_SUBDIR]")
}

GSE <- args[1]
SRC_ROOT <- ifelse(length(args) >= 2, args[2], Sys.getenv("SRC_ROOT", "/nas32/lab/Mingki/apadata/new"))
TGT_ROOT <- ifelse(length(args) >= 3, args[3], Sys.getenv("TGT_ROOT", "/s1/SHARE/03_scHDAPA/raw_data"))
MATRIX_SUBDIR <- ifelse(length(args) >= 4, args[4], Sys.getenv("MATRIX_SUBDIR", "Gene/filtered"))
GENOME <- Sys.getenv("GENOME", "GRCh38")

gse_results_dir <- file.path(SRC_ROOT, GSE, "results")
if (!dir.exists(gse_results_dir)) stop(paste("results directory not found:", gse_results_dir))

sample_dirs <- list.dirs(gse_results_dir, recursive = FALSE, full.names = TRUE)
sample_dirs <- unlist(lapply(sample_dirs, function(platform_dir) {
  list.dirs(platform_dir, recursive = FALSE, full.names = TRUE)
}), use.names = FALSE)
sample_dirs <- sample_dirs[grepl("/GSM", sample_dirs)]
sample_dirs <- sort(sample_dirs)
cat(sprintf("[%s] found %d GSM sample directories\n", GSE, length(sample_dirs)))

write_10x_h5 <- function(mat, ids, names_, h5_path) {
  if (file.exists(h5_path)) file.remove(h5_path)
  h5 <- H5File$new(h5_path, mode = "w")
  on.exit(h5$close_all(), add = TRUE)

  g <- h5$create_group("matrix")
  g[["barcodes"]] <- colnames(mat)
  g[["data"]] <- as.integer(mat@x)
  g[["indices"]] <- as.integer(mat@i)
  g[["indptr"]] <- as.integer(mat@p)
  g[["shape"]] <- as.integer(dim(mat))

  fg <- g$create_group("features")
  ng <- nrow(mat)
  fg[["id"]] <- ids
  fg[["name"]] <- names_
  fg[["feature_type"]] <- rep("Gene Expression", ng)
  fg[["genome"]] <- rep(GENOME, ng)
  fg[["_all_tag_keys"]] <- "genome"
}

ok <- 0
fail <- 0
for (sample_dir in sample_dirs) {
  gsm <- basename(sample_dir)
  filt <- file.path(sample_dir, "Solo.out", MATRIX_SUBDIR)
  mtx_f <- file.path(filt, "matrix.mtx")
  bc_f <- file.path(filt, "barcodes.tsv")
  ft_f <- file.path(filt, "features.tsv")
  rda_src <- file.path(sample_dir, "APA.notails.onestep", "scAPAtrapData.rda")

  if (!all(file.exists(c(mtx_f, bc_f, ft_f)))) {
    cat(sprintf("  [skip] %s: missing mtx/barcodes/features under %s\n", gsm, filt))
    fail <- fail + 1
    next
  }

  tgt_gsm_dir <- file.path(TGT_ROOT, GSE, gsm)
  dir.create(tgt_gsm_dir, recursive = TRUE, showWarnings = FALSE)
  h5_path <- file.path(tgt_gsm_dir, paste0(gsm, "_filtered_feature_bc_matrix.h5"))

  res <- tryCatch({
    mat <- readMM(mtx_f)
    mat <- as(mat, "CsparseMatrix")
    bc <- readLines(bc_f)
    ft <- read.delim(ft_f, header = FALSE, stringsAsFactors = FALSE)
    if (ncol(ft) < 2) ft$V2 <- ft$V1
    stopifnot(nrow(mat) == nrow(ft), ncol(mat) == length(bc))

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

    if (file.exists(rda_src)) {
      tgt_rda_dir <- file.path(tgt_gsm_dir, "APA.notails.onestep")
      dir.create(tgt_rda_dir, recursive = TRUE, showWarnings = FALSE)
      tgt_rda <- file.path(tgt_rda_dir, "scAPAtrapData.rda")
      if (file.exists(tgt_rda)) {
        file.remove(tgt_rda)
      }
      if (!file.symlink(rda_src, tgt_rda)) {
        file.copy(rda_src, tgt_rda, overwrite = TRUE)
      }
    }
    TRUE
  }, error = function(e) {
    cat(sprintf("  [fail] %s: %s\n", gsm, conditionMessage(e)))
    FALSE
  })

  if (isTRUE(res)) {
    cat(sprintf("  [ok] %s (%d genes x %d cells; %s)\n", gsm, nrow(readMM(mtx_f)), length(readLines(bc_f)), MATRIX_SUBDIR))
    ok <- ok + 1
  } else {
    fail <- fail + 1
  }
}

cat(sprintf("[%s] done: ok=%d failed/skipped=%d\n", GSE, ok, fail))
if (ok == 0) quit(status = 1)
