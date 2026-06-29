setwd("scripts")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(magrittr)
  library(dplyr)
})
source("../R/auto_resolution.R")
source("../R/snapseed_annotate.R")

## NP_fastq per-sample auto annotation (≈ sc06/02-annotation/05-HS_PBMC_auto_run.R).
## Reads raw matrix + QC metadata, clusters HQ cells with auto_resolution,
## predicts cell types with NP_known_markers.tsv, and writes objects for 03-integration.

input_dir <- "../../data/raw_matrix/NP_fastq/"
qc_dir <- "../../results/qc/"
output_dir <- Sys.getenv(
  "NP_AUTO_SCREEN_OUTPUT_DIR",
  unset = "../../results/annotation/NP_all_samples_auto_screen/"
)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

sample_ids <- c("Control1", "Control2", "Control3", "NP1", "NP2", "NP3", "NP4", "NP5", "NP6")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0 && nzchar(args[1])) {
  sample_ids <- unlist(strsplit(args[1], ",", fixed = TRUE))
}

is_gzip_file <- function(path) {
  magic <- readBin(path, what = "raw", n = 2)
  identical(magic, as.raw(c(0x1f, 0x8b)))
}

open_text <- function(path) {
  if (is_gzip_file(path)) {
    gzfile(path, open = "rt")
  } else {
    file(path, open = "rt")
  }
}

read_table_auto <- function(path, header = FALSE, row.names = NULL) {
  con <- open_text(path)
  on.exit(close(con))
  read.table(
    con,
    header = header,
    sep = "\t",
    row.names = row.names,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
}

read_mtx_auto <- function(path) {
  con <- open_text(path)
  on.exit(close(con))
  Matrix::readMM(con)
}

safe_median <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  median(x, na.rm = TRUE)
}

write_empty_result <- function(sample_id, status, message_text) {
  data.frame(
    sample_id = sample_id,
    status = status,
    message = message_text,
    stringsAsFactors = FALSE
  )
}

markers <- read.table("../data/NP_known_markers.tsv",
  header = TRUE, sep = "\t",
  stringsAsFactors = FALSE
)

process_sample <- function(sample_id) {
  message("[", Sys.time(), "] Start sample: ", sample_id)
  counts_file <- file.path(input_dir, sample_id, "matrix.mtx.gz")
  features_file <- file.path(input_dir, sample_id, "features.tsv.gz")
  barcodes_file <- file.path(input_dir, sample_id, "barcodes.tsv.gz")
  qc_metadata_file <- file.path(qc_dir, sample_id, "cell_qc_metadata.tsv.gz")
  out_dir <- file.path(output_dir, sample_id)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  counts <- read_mtx_auto(counts_file)
  features <- read_table_auto(features_file, header = FALSE)
  barcodes <- read_table_auto(barcodes_file, header = FALSE)
  barcodes_meta <- read_table_auto(qc_metadata_file, header = TRUE, row.names = 1)

  if (nrow(features) != nrow(counts)) stop("Feature rows do not match count matrix rows.")
  if (nrow(barcodes) != ncol(counts)) stop("Barcode rows do not match count matrix columns.")

  rownames(counts) <- make.unique(features$V2)
  colnames(counts) <- barcodes$V1
  missing_meta <- setdiff(colnames(counts), rownames(barcodes_meta))
  if (length(missing_meta) > 0) {
    stop("QC metadata is missing barcodes: ", paste(head(missing_meta), collapse = ", "))
  }
  barcodes_meta <- barcodes_meta[colnames(counts), , drop = FALSE]

  raw_cells <- ncol(counts)
  seu <- CreateSeuratObject(counts = counts, meta.data = barcodes_meta)
  rm(counts, features, barcodes, barcodes_meta)
  gc()

  if (!"is_HQ" %in% colnames(seu@meta.data)) {
    seu$is_HQ <- seu$n_genes >= 500 & seu$mito_frac <= 0.25
  }
  if (!is.logical(seu$is_HQ)) {
    seu$is_HQ <- toupper(as.character(seu$is_HQ)) == "TRUE"
  }
  hq_cells <- sum(seu$is_HQ, na.rm = TRUE)
  hq_rate <- hq_cells / raw_cells
  seu <- subset(seu, is_HQ == TRUE)

  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)

  cc_cols <- c("s_score", "g2m_score")
  has_cc_scores <- all(cc_cols %in% colnames(seu@meta.data)) &&
    all(vapply(cc_cols, function(col) any(is.finite(seu@meta.data[[col]])), logical(1)))
  if (has_cc_scores) {
    seu <- ScaleData(seu, vars.to.regress = cc_cols, verbose = FALSE)
  } else {
    seu <- CellCycleScoring(
      seu,
      s.features = cc.genes.updated.2019$s.genes,
      g2m.features = cc.genes.updated.2019$g2m.genes
    )
    seu <- ScaleData(seu, vars.to.regress = c("S.Score", "G2M.Score"), verbose = FALSE)
  }

  npcs <- 30
  seu <- RunPCA(seu, npcs = 50, verbose = FALSE)
  seu <- RunUMAP(seu, dims = 1:npcs, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = 1:npcs, k.param = 10, verbose = FALSE)

  resolutions <- seq(0.1, 1, 0.1)
  result <- auto_resolution(
    object = seu,
    graph.name = "RNA_snn",
    resolutions = resolutions,
    n_subsamples = 50,
    use_null_correction = FALSE,
    verbose = FALSE,
    return_details = TRUE
  )
  best_resolution <- result$best_resolution
  seu <- result$object

  p <- ggplot(result$scores, aes(x = factor(resolution), y = stability_real)) +
    geom_col(fill = "skyblue") +
    geom_errorbar(
      aes(ymin = stability_real - std_real, ymax = stability_real + std_real),
      width = 0.05
    ) +
    labs(x = "Resolution", y = "Stability") +
    theme_linedraw()
  ggsave(
    file.path(out_dir, "auto_resolution_score.png"), p,
    width = 4, height = 2, units = "in", dpi = 300, bg = "white"
  )
  message("Best resolution: ", best_resolution)

  seu <- FindClusters(seu, resolution = best_resolution, verbose = FALSE)
  seu$seurat_clusters <- seu$auto_resolution_clusters
  Idents(seu) <- "seurat_clusters"

  p <- DimPlot(seu, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
  ggsave(
    file.path(out_dir, paste0("umap_clusters_res_", best_resolution, ".png")), p,
    width = 8, height = 6, units = "in", dpi = 300, bg = "white"
  )

  markers_found <- FindAllMarkers(seu, only.pos = TRUE, verbose = FALSE)
  markers_found$pct_diff <- markers_found$pct.1 - markers_found$pct.2
  markers_found$rank_metric <- markers_found$pct_diff * -log10(markers_found$p_val_adj + 1e-300)
  top_markers <- markers_found %>%
    group_by(cluster) %>%
    arrange(desc(rank_metric)) %>%
    slice_head(n = 5)
  write.table(markers_found, file.path(out_dir, "markers.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  write.table(top_markers, file.path(out_dir, "top_markers.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  sample_markers <- markers[markers$gene %in% rownames(seu), , drop = FALSE]
  Idents(seu) <- "seurat_clusters"
  seu <- NormalizeData(seu, verbose = FALSE)
  auc_df <- FindAllMarkers(seu,
    features = unique(sample_markers$gene),
    min.pct = 0,
    only.pos = FALSE,
    logfc.threshold = 0,
    test.use = "roc",
    return.thresh = 0.001,
    verbose = FALSE
  )

  auc_df_wider <- auc_df %>%
    tidyr::pivot_wider(id_cols = gene, names_from = cluster, values_from = myAUC)
  auc_mat <- as.matrix(auc_df_wider[, -1])
  rownames(auc_mat) <- auc_df_wider$gene

  expr_df_wider <- auc_df %>%
    tidyr::pivot_wider(id_cols = gene, names_from = cluster, values_from = pct.1)
  expr_mat <- as.matrix(expr_df_wider[, -1])
  rownames(expr_mat) <- expr_df_wider$gene

  pred <- snapseed_annotate(
    auc_mat,
    expr_mat,
    sample_markers,
    auc_weight = 0.8,
    expr_weight = 0.2
  )
  pred$class[pred$score < 0.7] <- "Unknown"
  seu$annotation_marker_pred <- plyr::mapvalues(
    x = as.character(seu$seurat_clusters),
    from = as.character(pred$cluster),
    to = pred$class
  )

  p <- DimPlot(seu, reduction = "umap", group.by = "annotation_marker_pred", label = TRUE)
  ggsave(file.path(out_dir, "umap_annotation_marker_pred.png"), p,
    width = 8, height = 6, units = "in", dpi = 300, bg = "white"
  )

  write.table(pred, file.path(out_dir, "annotation_marker_pred_cluster_scores.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  write.table(auc_df, file.path(out_dir, "annotation_marker_pred_roc.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  coords <- Embeddings(seu, reduction = "umap")
  colnames(coords) <- c("UMAP_1", "UMAP_2")
  seu <- AddMetaData(seu, metadata = as.data.frame(coords))

  write.table(seu@meta.data, file.path(out_dir, "metadata_with_marker_pred.tsv"),
    sep = "\t", quote = FALSE, row.names = TRUE
  )
  write.table(seu@meta.data, file.path(out_dir, "metadata.tsv"),
    sep = "\t", quote = FALSE, row.names = TRUE
  )

  seu[["RNA"]]@layers$scale.data <- NULL
  seu[["RNA"]]@layers$data <- NULL
  qs::qsave(seu, file.path(out_dir, "seurat_object_auto.qs"))

  pred_table <- table(seu$annotation_marker_pred)
  pred_classes <- names(pred_table)
  pred_classes <- pred_classes[!is.na(pred_classes) & pred_classes != "Unknown"]
  unknown_cells <- sum(seu$annotation_marker_pred == "Unknown", na.rm = TRUE)
  cluster_count <- length(unique(seu$seurat_clusters))

  summary <- data.frame(
    sample_id = sample_id,
    status = "ok",
    raw_cells = raw_cells,
    hq_cells = hq_cells,
    hq_rate = hq_rate,
    median_n_genes = safe_median(seu$n_genes),
    median_n_UMIs = safe_median(seu$n_UMIs),
    median_mito_frac = safe_median(seu$mito_frac),
    median_doublet_score = safe_median(seu$doublet_score),
    median_ambient_frac_decontx = safe_median(seu$ambient_frac_decontx),
    median_nuclear_frac = safe_median(seu$nuclear_frac),
    best_resolution = best_resolution,
    cluster_count = cluster_count,
    pred_cluster_count = nrow(pred),
    pred_unknown_clusters = sum(pred$class == "Unknown", na.rm = TRUE),
    pred_unknown_cell_fraction = unknown_cells / ncol(seu),
    pred_cell_type_count = length(pred_classes),
    pred_cell_types = paste(pred_classes, collapse = ","),
    stringsAsFactors = FALSE
  )
  write.table(summary, file.path(out_dir, "sample_auto_screen_summary.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  message("[", Sys.time(), "] Done sample: ", sample_id)
  summary
}

results <- lapply(sample_ids, function(sample_id) {
  tryCatch(
    process_sample(sample_id),
    error = function(e) {
      message("[", Sys.time(), "] Failed sample: ", sample_id, " - ", conditionMessage(e))
      write_empty_result(sample_id, "failed", conditionMessage(e))
    }
  )
})

summary_df <- bind_rows(results)
ok <- summary_df$status == "ok"
if (any(ok)) {
  ranked <- summary_df[ok, , drop = FALSE]
  ranked$quality_rank_score <- rank(-ranked$hq_rate, ties.method = "average") +
    rank(ranked$median_mito_frac, ties.method = "average") +
    rank(ranked$median_doublet_score, ties.method = "average") +
    rank(-ranked$median_n_genes, ties.method = "average")
  ranked$annotation_rank_score <- rank(-ranked$pred_cell_type_count, ties.method = "average") +
    rank(ranked$pred_unknown_cell_fraction, ties.method = "average") +
    rank(-ranked$cluster_count, ties.method = "average")
  ranked <- ranked %>% arrange(quality_rank_score, annotation_rank_score)
  summary_df <- bind_rows(ranked, summary_df[!ok, , drop = FALSE])
}

write.table(summary_df, file.path(output_dir, "all_samples_auto_screen_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

sink(file.path(output_dir, "sessionInfo.txt"))
print(sessionInfo())
sink()
