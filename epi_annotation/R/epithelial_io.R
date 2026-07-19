get_epithelial_barcodes <- function(sample_id, course_dir) {
  meta_file <- file.path(course_dir, sample_id, "metadata.tsv")
  qs_file <- file.path(course_dir, sample_id, "seurat_object.qs")

  if (file.exists(meta_file)) {
    meta <- read.delim(meta_file, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"celltype_level1" %in% colnames(meta)) {
      stop("celltype_level1 not found in ", meta_file,
        ". Run 01-NP_manual_annotation_course.R first.")
    }
    bc_col <- if ("barcode" %in% colnames(meta)) "barcode" else NULL
    if (is.null(bc_col)) {
      stop("barcode column not found in ", meta_file)
    }
    epithelial <- meta$barcode[meta$celltype_level1 == "Epithelial"]
    return(unique(epithelial))
  }

  if (file.exists(qs_file)) {
    seu_full <- qs::qread(qs_file)
    if (!"celltype_level1" %in% colnames(seu_full@meta.data)) {
      stop("celltype_level1 not found in ", qs_file,
        ". Run 01-NP_manual_annotation_course.R first.")
    }
    epithelial <- rownames(seu_full@meta.data)[
      as.character(seu_full$celltype_level1) == "Epithelial"
    ]
    return(unique(epithelial))
  }

  stop("Cannot find metadata for ", sample_id, " under ", course_dir)
}

load_epithelial_seurat <- function(
    sample_id,
    condition = NA_character_,
    input_dir,
    course_dir,
    min_cells = 50) {
  epithelial_barcodes <- get_epithelial_barcodes(sample_id, course_dir)
  if (!length(epithelial_barcodes)) {
    message("No Epithelial cells for ", sample_id)
    return(NULL)
  }

  counts_file <- file.path(input_dir, sample_id, "counts.mtx.gz")
  features_file <- file.path(input_dir, sample_id, "features.tsv.gz")
  barcodes_file <- file.path(input_dir, sample_id, "metadata.tsv.gz")

  counts <- Matrix::readMM(counts_file)
  features <- read.table(features_file, header = FALSE, sep = "\t")
  barcodes <- read.table(barcodes_file,
    header = TRUE, sep = "\t", row.names = 1
  )

  rownames(counts) <- make.unique(features$V2)
  colnames(counts) <- rownames(barcodes)

  keep <- intersect(epithelial_barcodes, colnames(counts))
  if (!length(keep)) {
    stop("No overlapping barcodes between epithelial list and counts for ", sample_id)
  }
  if (length(keep) < length(epithelial_barcodes)) {
    message("Warning: ", length(epithelial_barcodes) - length(keep),
      " epithelial barcodes missing from raw counts.")
  }

  counts <- counts[, keep, drop = FALSE]
  barcodes <- barcodes[keep, , drop = FALSE]

  seu <- CreateSeuratObject(
    counts = counts,
    meta.data = barcodes
  )
  rm(counts, features, barcodes)
  gc()

  seu$sample_id <- sample_id
  if (!is.na(condition)) {
    seu$condition <- condition
  }

  seu$is_HQ <- FALSE
  seu$is_HQ[seu$n_genes >= 500 & seu$mito_frac <= 0.1] <- TRUE
  if ("nuclear_frac" %in% colnames(seu@meta.data)) {
    seu$is_HQ[seu$is_HQ & seu$nuclear_frac >= 0.1] <- TRUE
  }

  n_before <- ncol(seu)
  seu <- subset(seu, is_HQ == TRUE)
  message("QC: ", n_before, " -> ", ncol(seu), " epithelial cells")

  if (ncol(seu) < min_cells) {
    message("Too few epithelial cells after QC (", ncol(seu), "), skipping.")
    return(NULL)
  }

  seu
}

read_epithelial_markers <- function(markers_file) {
  markers <- read.table(markers_file,
    header = TRUE, sep = "\t", stringsAsFactors = FALSE
  )
  if ("epithelial_subtype" %in% colnames(markers) && !"cell_type" %in% colnames(markers)) {
    markers$cell_type <- markers$epithelial_subtype
  }
  markers
}

find_marker_roc_auc <- function(seu, markers) {
  Idents(seu) <- "seurat_clusters"
  marker_genes <- intersect(unique(markers$gene), rownames(seu))
  auc_df <- do.call(rbind, lapply(levels(Idents(seu)), function(cl) {
    fm <- FindMarkers(
      seu,
      ident.1 = cl,
      features = marker_genes,
      min.pct = 0,
      only.pos = FALSE,
      logfc.threshold = 0,
      test.use = "roc",
      verbose = FALSE
    )
    if (nrow(fm) == 0) {
      return(NULL)
    }
    fm$gene <- rownames(fm)
    fm$cluster <- cl
    fm
  }))
  if (is.null(auc_df) || nrow(auc_df) == 0) {
    stop("No marker AUC results; check markers and clustering.")
  }

  auc_df_wider <- auc_df %>%
    tidyr::pivot_wider(
      id_cols = gene,
      names_from = cluster,
      values_from = myAUC
    )
  auc_mat <- as.matrix(auc_df_wider[, -1])
  rownames(auc_mat) <- auc_df_wider$gene

  expr_df_wider <- auc_df %>%
    tidyr::pivot_wider(
      id_cols = gene,
      names_from = cluster,
      values_from = pct.1
    )
  expr_mat <- as.matrix(expr_df_wider[, -1])
  rownames(expr_mat) <- expr_df_wider$gene

  list(auc_mat = auc_mat, expr_mat = expr_mat)
}

apply_epithelial_snapseed <- function(seu, markers, score_cutoff = 0.7) {
  mats <- find_marker_roc_auc(seu, markers)
  out <- snapseed_annotate(
    mats$auc_mat,
    mats$expr_mat,
    markers,
    auc_weight = 0.8,
    expr_weight = 0.2
  )
  out$class[out$score < score_cutoff] <- "Unknown"
  seu$epithelial_subtype_marker_pred <- plyr::mapvalues(
    x = seu$seurat_clusters,
    from = out$cluster,
    to = out$class
  )
  list(seu = seu, snapseed_out = out)
}
