#!/usr/bin/env Rscript

raw_args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  idx <- which(raw_args == flag)
  if (length(idx) == 0 || idx[1] == length(raw_args)) return(default)
  raw_args[idx[1] + 1]
}

lib_path <- get_arg("--lib_path", "/s1/SHARE/01_software/R_442_SeuratV5/library")
.libPaths(c(lib_path, .libPaths()))

suppressPackageStartupMessages({
  library(qs)
  library(Matrix)
  library(SeuratObject)
  library(hdf5r)
})

project_root <- get_arg("--project-root", "/s1/SHARE/03_scHDAPA")
gse <- get_arg("--gse", "GSE253462")
write_h5 <- tolower(get_arg("--write-h5", "1")) %in% c("1", "true", "yes", "y")

analysis_root <- file.path(project_root, "analysis")
analysis_db <- file.path(analysis_root, gse, "outputs", "database")
analysis_apa <- file.path(analysis_root, gse, "outputs", "apa")
analysis_rna <- file.path(analysis_root, gse, "outputs", "rna")
summary_root <- file.path(project_root, "summary", "database", gse)
summary_h5_dir <- file.path(summary_root, "multimodal_h5")

dir.create(analysis_db, recursive = TRUE, showWarnings = FALSE)
dir.create(summary_h5_dir, recursive = TRUE, showWarnings = FALSE)

poly_file <- file.path(analysis_apa, paste0("AllCellType_PolyACounts_", gse, ".qs"))
seu_file <- file.path(analysis_rna, paste0("seu_annotated_AI_", gse, ".qs"))

if (!file.exists(poly_file)) stop("PolyA count object not found: ", poly_file)
if (!file.exists(seu_file)) stop("RNA Seurat object not found: ", seu_file)

message(">>> Loading PolyA count matrix: ", poly_file)
poly <- qs::qread(poly_file)
poly <- as(poly, "dgCMatrix")
message(">>> PolyA matrix: ", nrow(poly), " features x ", ncol(poly), " cells; nnz=", length(poly@x))

parse_feature <- function(x) {
  m <- regexec("^(.*)_[+-]_[0-9]+_([PD])$", x)
  hit <- regmatches(x, m)
  gene <- vapply(hit, function(z) if (length(z) >= 3) z[2] else NA_character_, character(1))
  pas <- vapply(hit, function(z) if (length(z) >= 3) z[3] else NA_character_, character(1))
  data.frame(gene = gene, pas = pas, stringsAsFactors = FALSE)
}

feature_info <- parse_feature(rownames(poly))
keep <- !is.na(feature_info$gene) & feature_info$pas %in% c("P", "D")
if (!any(keep)) stop("No parseable P/D PolyA features in ", poly_file)
feature_info <- feature_info[keep, , drop = FALSE]
poly <- poly[keep, , drop = FALSE]

genes <- sort(unique(feature_info$gene))
message(">>> Parsed genes with P/D features: ", length(genes))

build_gene_matrix <- function(target_pas) {
  idx <- which(feature_info$pas == target_pas)
  if (length(idx) == 0) {
    return(Matrix::Matrix(0, nrow = length(genes), ncol = ncol(poly), sparse = TRUE,
                          dimnames = list(genes, colnames(poly))))
  }
  mapper <- Matrix::sparseMatrix(
    i = idx,
    j = match(feature_info$gene[idx], genes),
    x = 1,
    dims = c(nrow(poly), length(genes))
  )
  out <- Matrix::t(mapper) %*% poly
  rownames(out) <- genes
  colnames(out) <- colnames(poly)
  as(out, "dgCMatrix")
}

message(">>> Aggregating P/D counts to gene level")
p_mat <- build_gene_matrix("P")
d_mat <- build_gene_matrix("D")
rm(poly)
gc(verbose = FALSE)

message(">>> Loading RNA Seurat metadata: ", seu_file)
seu <- qs::qread(seu_file)
if (!inherits(seu, "Seurat")) stop("Object is not Seurat: ", seu_file)

common_cells <- intersect(colnames(p_mat), rownames(seu@meta.data))
if (length(common_cells) == 0) stop("No common cells between PolyA counts and Seurat metadata")
message(">>> Common APA-valid cells: ", length(common_cells))

p_mat <- p_mat[, common_cells, drop = FALSE]
d_mat <- d_mat[, common_cells, drop = FALSE]
meta <- seu@meta.data[common_cells, , drop = FALSE]

required_meta <- c("AI_CellType", "AI_Parent")
missing_meta <- setdiff(required_meta, colnames(meta))
if (length(missing_meta) > 0) {
  stop("Missing metadata columns: ", paste(missing_meta, collapse = ", "))
}

safe_value <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == ""] <- "Unknown"
  x
}

meta$AI_CellType <- safe_value(meta$AI_CellType)
meta$AI_Parent <- safe_value(meta$AI_Parent)

disease_col <- "std_Disease_State"
has_disease <- disease_col %in% colnames(meta) &&
  length(unique(na.omit(meta[[disease_col]]))) >= 2

if (has_disease) {
  disease_states <- sort(unique(na.omit(as.character(meta[[disease_col]]))))
  ctrl_pat <- "^(normal|control|healthy|ctrl|wt|wild.?type)$"
  ctrl_cands <- disease_states[grepl(ctrl_pat, disease_states, ignore.case = TRUE)]
  cond_pairs <- combn(disease_states, 2, simplify = FALSE)
  cond_pairs <- lapply(cond_pairs, function(p) {
    if (p[2] %in% ctrl_cands && !p[1] %in% ctrl_cands) c(p[1], p[2])
    else if (p[1] %in% ctrl_cands && !p[2] %in% ctrl_cands) c(p[2], p[1])
    else c(p[1], p[2])
  })
  comp_labels <- vapply(cond_pairs, function(p) paste0(p[1], "_vs_", p[2]), character(1))
} else {
  cond_pairs <- list(NULL)
  comp_labels <- "All"
}

calc_pseudobulk_gpi <- function(cell_ids) {
  cell_ids <- intersect(cell_ids, colnames(p_mat))
  if (length(cell_ids) == 0) return(NULL)
  p_sum <- Matrix::rowSums(p_mat[, cell_ids, drop = FALSE])
  d_sum <- Matrix::rowSums(d_mat[, cell_ids, drop = FALSE])
  denom <- p_sum + d_sum
  keep_gene <- denom > 0
  if (!any(keep_gene)) return(NULL)
  data.frame(
    gene = rownames(p_mat)[keep_gene],
    gpi_value = as.numeric(d_sum[keep_gene] / denom[keep_gene]),
    stringsAsFactors = FALSE
  )
}

message(">>> Building top-level gpi_distribution from external PolyA counts")
gpi_rows <- list()
for (ci in seq_along(comp_labels)) {
  comp <- comp_labels[ci]
  pair_cells <- if (has_disease) {
    rownames(meta)[as.character(meta[[disease_col]]) %in% cond_pairs[[ci]]]
  } else {
    rownames(meta)
  }

  for (gran in c("child", "parent")) {
    ct_col <- if (gran == "child") "AI_CellType" else "AI_Parent"
    cell_types <- sort(unique(meta[[ct_col]]))
    for (ct in cell_types) {
      ct_cells <- rownames(meta)[meta[[ct_col]] == ct]
      ct_cells <- intersect(ct_cells, pair_cells)
      if (length(ct_cells) < 5) next
      one <- calc_pseudobulk_gpi(ct_cells)
      if (is.null(one) || nrow(one) == 0) next
      one$study_id <- gse
      one$comparison <- comp
      one$granularity <- gran
      one$cell_type <- ct
      one <- one[, c("study_id", "comparison", "granularity", "gene", "cell_type", "gpi_value")]
      gpi_rows[[length(gpi_rows) + 1]] <- one
    }
  }
}

if (length(gpi_rows) == 0) stop("No gpi_distribution rows generated")
gpi_df <- do.call(rbind, gpi_rows)
gpi_file <- file.path(analysis_db, paste0(gse, "_gpi_distribution.csv"))
write.csv(gpi_df, gpi_file, row.names = FALSE, quote = TRUE)
message(">>> Wrote ", gpi_file, " rows=", nrow(gpi_df))

write_chr <- function(group, name, values) {
  values <- as.character(values)
  values[is.na(values)] <- ""
  group$create_dataset(name, robj = values, dtype = hdf5r::h5types$H5T_STRING$new(size = Inf), gzip_level = 4)
}

write_num <- function(group, name, values) {
  group$create_dataset(name, robj = values, gzip_level = 4)
}

write_csr <- function(group, mat) {
  mat <- as(mat, "dgCMatrix")
  mat_t <- as(Matrix::t(mat), "RsparseMatrix")
  xgrp <- group$create_group("X_csr")
  write_num(xgrp, "data", mat_t@x)
  write_num(xgrp, "indices", mat_t@j)
  write_num(xgrp, "indptr", mat_t@p)
  xgrp$create_attr("shape", as.integer(dim(mat_t)))
  invisible(NULL)
}

get_layer_matrix <- function(seu, assay = "RNA", layer = "counts") {
  if (!assay %in% names(seu@assays)) assay <- names(seu@assays)[1]
  mat <- tryCatch(
    SeuratObject::LayerData(seu, assay = assay, layer = layer),
    error = function(e) NULL
  )
  if (is.null(mat)) {
    mat <- tryCatch(
      SeuratObject::GetAssayData(seu, assay = assay, layer = layer),
      error = function(e) NULL
    )
  }
  if (is.null(mat)) {
    mat <- tryCatch(
      SeuratObject::GetAssayData(seu, assay = assay, slot = layer),
      error = function(e) NULL
    )
  }
  if (is.null(mat)) stop("Cannot extract assay matrix: assay=", assay, " layer=", layer)
  as(mat, "dgCMatrix")
}

build_pdui_sparse <- function(p_mat, d_mat) {
  message(">>> Building sparse PDUI matrix from P/D counts")
  ds <- Matrix::summary(d_mat)
  if (nrow(ds) == 0) {
    return(Matrix::Matrix(0, nrow = nrow(d_mat), ncol = ncol(d_mat), sparse = TRUE,
                          dimnames = dimnames(d_mat)))
  }
  p_vals <- as.numeric(p_mat[cbind(ds$i, ds$j)])
  denom <- p_vals + ds$x
  vals <- ds$x / denom
  keep <- is.finite(vals) & vals > 0
  out <- Matrix::sparseMatrix(
    i = ds$i[keep],
    j = ds$j[keep],
    x = vals[keep],
    dims = dim(d_mat),
    dimnames = dimnames(d_mat)
  )
  as(out, "dgCMatrix")
}

write_multimodal_h5 <- function() {
  h5_tmp <- file.path(summary_h5_dir, paste0(gse, "_scHDAPA_multimodal.tmp.", Sys.getpid(), ".h5"))
  h5_out <- file.path(summary_h5_dir, paste0(gse, "_scHDAPA_multimodal.h5"))
  if (file.exists(h5_tmp)) unlink(h5_tmp)

  message(">>> Opening H5 temp file: ", h5_tmp)
  h5 <- hdf5r::H5File$new(h5_tmp, mode = "w")
  closed <- FALSE
  on.exit({
    if (!closed) {
      try(h5$close_all(), silent = TRUE)
    }
  }, add = TRUE)
  h5$create_attr("format", "scHDAPA_multimodal_h5")
  h5$create_attr("format_version", "20260625_GSE253462_external_APA")
  h5$create_attr("source_qs", seu_file)
  h5$create_attr("note", "GSE253462 APA modalities were rebuilt from external PolyA P/D count matrix without inserting APA assay into Seurat.")

  message(">>> Writing obs metadata")
  obs_grp <- h5$create_group("obs")
  metadata <- data.frame(cell_barcode = rownames(meta), meta, check.names = FALSE)
  keep_cols <- vapply(metadata, function(x) is.atomic(x) || is.factor(x), logical(1))
  metadata <- metadata[, keep_cols, drop = FALSE]
  write_chr(obs_grp, "columns", colnames(metadata))
  for (col in colnames(metadata)) {
    write_chr(obs_grp, col, metadata[[col]])
  }

  message(">>> Writing obsm reductions")
  obsm_grp <- h5$create_group("obsm")
  for (red in names(seu@reductions)) {
    emb <- seu@reductions[[red]]@cell.embeddings
    if (!all(common_cells %in% rownames(emb))) {
      message(">>> Skip obsm reduction with incomplete cell coverage: ", red)
      next
    }
    emb <- emb[common_cells, , drop = FALSE]
    grp <- obsm_grp$create_group(red)
    write_num(grp, "data", matrix(as.numeric(emb), nrow = nrow(emb), ncol = ncol(emb), dimnames = NULL))
    write_chr(grp, "columns", colnames(emb))
  }

  mod_root <- h5$create_group("modalities")
  manifest <- data.frame(
    source = character(),
    assay = character(),
    n_features = integer(),
    n_cells = integer(),
    nnz = numeric(),
    stringsAsFactors = FALSE
  )

  write_modality <- function(name, mat, source_label) {
    mat <- as(mat, "dgCMatrix")
    message(">>> Writing modality: ", name, " matrix=", nrow(mat), "x", ncol(mat), " nnz=", length(mat@x))
    grp <- mod_root$create_group(name)
    grp$create_attr("n_obs", as.integer(ncol(mat)))
    grp$create_attr("n_vars", as.integer(nrow(mat)))
    grp$create_attr("nnz", as.numeric(length(mat@x)))
    write_csr(grp, mat)
    write_chr(grp, "obs_names", colnames(mat))
    write_chr(grp, "var_names", rownames(mat))
    manifest <<- rbind(
      manifest,
      data.frame(
        source = source_label,
        assay = name,
        n_features = nrow(mat),
        n_cells = ncol(mat),
        nnz = length(mat@x),
        stringsAsFactors = FALSE
      )
    )
    invisible(NULL)
  }

  rna_mat <- get_layer_matrix(seu, assay = "RNA", layer = "counts")
  if (!all(common_cells %in% colnames(rna_mat))) {
    stop("RNA matrix is missing common APA-valid cells; refusing to write inconsistent H5")
  }
  rna_mat <- rna_mat[, common_cells, drop = FALSE]
  write_modality("RNA", rna_mat, seu_file)
  rm(rna_mat)
  gc(verbose = FALSE)

  message(">>> Re-loading original PolyA count matrix for scAPAtrap_PolyA_Counts modality")
  poly_counts <- qs::qread(poly_file)
  poly_counts <- as(poly_counts, "dgCMatrix")
  poly_counts <- poly_counts[, common_cells, drop = FALSE]
  write_modality("scAPAtrap_PolyA_Counts", poly_counts, poly_file)
  rm(poly_counts)
  gc(verbose = FALSE)

  pdui_mat <- build_pdui_sparse(p_mat, d_mat)
  write_modality("scAPAtrap_PDUI", pdui_mat, poly_file)
  rm(pdui_mat)
  gc(verbose = FALSE)

  man_grp <- h5$create_group("manifest")
  write_chr(man_grp, "columns", colnames(manifest))
  for (col in colnames(manifest)) write_chr(man_grp, col, manifest[[col]])

  h5$close_all()
  closed <- TRUE
  if (file.exists(h5_out)) unlink(h5_out)
  ok <- file.rename(h5_tmp, h5_out)
  if (!ok) {
    file.copy(h5_tmp, h5_out, overwrite = TRUE)
    unlink(h5_tmp)
  }
  message(">>> Wrote H5: ", h5_out)
}

if (write_h5) {
  write_multimodal_h5()
} else {
  message(">>> Skip H5 writing because --write-h5 is false")
}

message(">>> GSE253462 large-object repair script finished")
