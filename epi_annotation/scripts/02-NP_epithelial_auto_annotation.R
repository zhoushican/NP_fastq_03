setwd("scripts")

## Auto epithelial subtype prediction (≈ sc06/02-annotation/02-HS_BM_auto_annotation-part1.R).

library(Seurat)
library(ggplot2)
library(magrittr)
library(dplyr)
source("../R/snapseed_annotate.R")

project_dir <- normalizePath("../..", mustWork = TRUE)
output_dir <- file.path(project_dir, "results/epi_annotation")
marker_file <- "../data/NP_epithelial_markers.tsv"

args <- commandArgs(trailingOnly = TRUE)
sample_ids <- if (length(args)) args else {
  samples <- read.delim(file.path(project_dir, "metadata/samples.tsv"), stringsAsFactors = FALSE)
  samples$sample_id
}

markers <- read.table(marker_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
if ("epithelial_subtype" %in% colnames(markers) && !"cell_type" %in% colnames(markers)) {
  markers$cell_type <- markers$epithelial_subtype
}

for (sample_id in sample_ids) {
  out_dir <- file.path(output_dir, sample_id)
  seu_file <- file.path(out_dir, "seurat_object.qs")
  if (!file.exists(seu_file)) {
    message("Skip ", sample_id, ": run 01-NP_epithelial_manual_annotation.R first.")
    next
  }

  message("=== Auto annotation: ", sample_id, " ===")
  seu <- qs::qread(seu_file)
  DefaultAssay(seu) <- "RNA"

  if (!"seurat_clusters" %in% colnames(seu@meta.data)) {
    stop("seurat_clusters missing in ", seu_file)
  }

  Idents(seu) <- "seurat_clusters"
  seu <- NormalizeData(seu, verbose = FALSE)

  sample_markers <- markers[markers$gene %in% rownames(seu), , drop = FALSE]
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
    auc_mat, expr_mat, sample_markers,
    auc_weight = 0.8, expr_weight = 0.2
  )
  pred$class[pred$score < 0.7] <- "Unknown"

  seu$epithelial_subtype_pred <- plyr::mapvalues(
    x = as.character(seu$seurat_clusters),
    from = as.character(pred$cluster),
    to = pred$class
  )

  p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_subtype_pred", label = TRUE)
  ggsave(file.path(out_dir, "umap_epithelial_subtype_pred.png"), p,
    width = 8, height = 6, units = "in", dpi = 300, bg = "white"
  )

  write.table(pred, file.path(out_dir, "epithelial_subtype_pred_scores.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  seu[["RNA"]]@layers$scale.data <- NULL
  seu[["RNA"]]@layers$data <- NULL
  qs::qsave(seu, seu_file)
  message("Updated: ", seu_file)
}

message("Done.")
