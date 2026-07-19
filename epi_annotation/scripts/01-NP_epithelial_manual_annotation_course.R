args0 <- commandArgs(trailingOnly = FALSE)
f0 <- sub("^--file=", "", args0[grep("^--file=", args0)])
if (length(f0)) setwd(dirname(normalizePath(f0[1])))
library(Matrix)
library(Seurat)
library(ggplot2)
library(magrittr)
library(dplyr)

source("../R/epithelial_io.R")

project_dir <- normalizePath("../..", mustWork = TRUE)
sample_sheet <- file.path(project_dir, "metadata/samples.tsv")
if (!file.exists(sample_sheet)) stop("Cannot find metadata/samples.tsv")

samples <- read.delim(sample_sheet, stringsAsFactors = FALSE, check.names = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  samples <- samples[samples$sample_id %in% args, , drop = FALSE]
}
if (!nrow(samples)) {
  stop("No samples to process.")
}

input_dir <- file.path(project_dir, "01-scrna-qc/data/processed")
course_dir <- file.path(project_dir, "results/annotation/NP_processed_course")
output_dir <- Sys.getenv(
  "NP_EPI_ANN_ROOT",
  file.path(project_dir, "results/epi_annotation")
)

for (si in seq_len(nrow(samples))) {
  sample_id <- samples$sample_id[si]
  message("=== ", sample_id, " (epithelial subset) ===")

  epithelial_barcodes <- get_epithelial_barcodes(sample_id, course_dir)
  if (!length(epithelial_barcodes)) {
    message("No Epithelial cells for ", sample_id, ", skipping.")
    next
  }
  message("Epithelial barcodes: ", length(epithelial_barcodes))

  counts_file <- file.path(input_dir, sample_id, "counts.mtx.gz")
  features_file <- file.path(input_dir, sample_id, "features.tsv.gz")
  barcodes_file <- file.path(input_dir, sample_id, "metadata.tsv.gz")
  out_dir <- file.path(output_dir, sample_id)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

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
  seu$condition <- samples$condition[si]

  seu$is_HQ <- FALSE
  seu$is_HQ[seu$n_genes >= 500 & seu$mito_frac <= 0.1] <- TRUE
  if ("nuclear_frac" %in% colnames(seu@meta.data)) {
    seu$is_HQ[seu$is_HQ & seu$nuclear_frac >= 0.1] <- TRUE
  }

  n_before <- ncol(seu)
  seu <- subset(seu, is_HQ == TRUE)
  message("QC: ", n_before, " -> ", ncol(seu), " epithelial cells")

  if (ncol(seu) < 50) {
    message("Too few epithelial cells after QC (", ncol(seu), "), skipping.")
    next
  }

  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
  seu <- NormalizeData(seu)
  seu <- ScaleData(seu)
  seu <- RunPCA(seu, npcs = 50)

  p <- ElbowPlot(seu, ndims = 50)
  ggsave(file.path(out_dir, "elbow_plot.png"), p,
    width = 4, height = 4, units = "in", dpi = 300,
    bg = "white"
  )

  npcs <- 30
  seu <- RunUMAP(seu, dims = 1:npcs)

  qc_metrics <- c(
    "n_genes",
    "n_UMIs",
    "mito_frac",
    "nuclear_frac",
    "doublet_score",
    "ambient_frac_decontx",
    "s_score",
    "g2m_score"
  )
  qc_metrics <- intersect(qc_metrics, colnames(seu@meta.data))

  if (length(qc_metrics) > 0) {
    p <- FeaturePlot(seu, features = qc_metrics, ncol = 4, pt.size = 0.1)
    ggsave(file.path(out_dir, "feature_plot_qc_metrics.png"), p,
      width = 16, height = 6, units = "in", dpi = 300,
      bg = "white"
    )
  }

  if (all(c("s_score", "g2m_score") %in% colnames(seu@meta.data))) {
    seu <- ScaleData(seu, vars.to.regress = c("s_score", "g2m_score"))
    seu <- RunPCA(seu, npcs = 50)
    npcs <- 30
    seu <- RunUMAP(seu, dims = 1:npcs)

    if (length(qc_metrics) > 0) {
      p <- FeaturePlot(seu, features = qc_metrics, ncol = 4, pt.size = 0.1)
      ggsave(file.path(out_dir, "feature_plot_qc_metrics_regress_out.png"), p,
        width = 16, height = 6, units = "in", dpi = 300,
        bg = "white"
      )
    }
  }

  seu <- FindNeighbors(seu, dims = 1:npcs, k.param = 10)

  resolutions <- seq(0.1, 1, 0.1)
  seu <- FindClusters(seu, resolution = resolutions)

  cluster_columns <- paste0("RNA_snn_res.", resolutions)
  p <- DimPlot(seu,
    reduction = "umap",
    group.by = cluster_columns, ncol = 5, label = T
  ) & NoLegend()
  ggsave(file.path(out_dir, "umap_clusters_resolution.png"), p,
    width = 20, height = 8, units = "in", dpi = 300,
    bg = "white"
  )

  seu$seurat_clusters <- seu$RNA_snn_res.0.4
  seu$epithelial_cluster <- as.character(seu$seurat_clusters)
  Idents(seu) <- "seurat_clusters"

  markers <- FindAllMarkers(seu, only.pos = TRUE)
  markers$pct_diff <- markers$pct.1 - markers$pct.2
  markers$rank_metric <- markers$pct_diff * -log10(markers$p_val_adj + 1e-300)
  top_markers <- markers %>%
    group_by(cluster) %>%
    arrange(desc(rank_metric)) %>%
    slice_head(n = 5)

  print(head(top_markers))
  genes_show <- unique(top_markers$gene)
  num_clusters <- unique(Idents(seu))

  source("../R/h_dotplot.R")
  p <- tryCatch(
    h_dotplot(seu,
      features = genes_show,
      cluster.idents = TRUE
    ) + RotatedAxis(),
    error = function(e) {
      message("h_dotplot failed, using DotPlot: ", conditionMessage(e))
      DotPlot(seu, features = genes_show) + RotatedAxis()
    }
  )
  ggsave(file.path(out_dir, "dot_plot_top_markers.png"), p,
    width = max(8, length(genes_show) * 0.3),
    height = max(6, length(num_clusters) * 0.4),
    units = "in", dpi = 300,
    bg = "white"
  )

  epithelial_marker_file <- "../data/NP_epithelial_markers.tsv"
  if (file.exists(epithelial_marker_file)) {
    epithelial_markers <- read.table(epithelial_marker_file,
      header = TRUE, sep = "\t", stringsAsFactors = FALSE
    )
    known_genes <- unique(epithelial_markers$gene)
    known_genes <- known_genes[known_genes %in% rownames(seu)]
    if (length(known_genes) > 0) {
      p <- DotPlot(seu, features = known_genes) + RotatedAxis()
      ggsave(file.path(out_dir, "dot_plot_epithelial_markers.png"), p,
        width = max(10, length(known_genes) * 0.22),
        height = max(6, length(num_clusters) * 0.35),
        units = "in", dpi = 300,
        bg = "white"
      )
    }
  }

  write.table(markers, file.path(out_dir, "markers.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  write.table(top_markers, file.path(out_dir, "top_markers.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  if (length(qc_metrics) > 0) {
    p <- VlnPlot(seu, features = qc_metrics, ncol = 2, pt.size = 0)
    ggsave(file.path(out_dir, "qc_metrics_per_cluster.png"), p,
      width = 8, height = 12, units = "in", dpi = 300,
      bg = "white"
    )
  }

  annotation_file <- file.path(out_dir, "annotation.txt")
  if (!file.exists(annotation_file)) {
    annotation_template <- top_markers %>%
      group_by(cluster) %>%
      summarise(top_markers = paste(gene, collapse = ","), .groups = "drop") %>%
      mutate(
        epithelial_subtype = "Unknown",
        note = ""
      ) %>%
      select(cluster, epithelial_subtype, top_markers, note)
    write.table(annotation_template, annotation_file,
      sep = "\t", quote = FALSE, row.names = FALSE
    )
    message("Annotation template written: ", annotation_file)
    message("Tip: fill annotation.txt (see Control2 reference), or run:")
    message("  python3 epi_annotation/scripts/fill_epithelial_annotation_from_markers.py ",
      normalizePath(out_dir, mustWork = FALSE))
    message("Then rerun this script for ", sample_id, ".")
    next
  }

  annotation <- read.table(annotation_file, header = TRUE, sep = "\t")
  head(annotation)

  if (!"epithelial_subtype" %in% colnames(annotation)) {
    stop("annotation.txt must contain epithelial_subtype column")
  }

  stale_cols <- c(
    "epithelial_subtype", "UMAP_1", "UMAP_2"
  )
  for (col in stale_cols) {
    if (col %in% colnames(seu@meta.data)) {
      seu[[col]] <- NULL
    }
  }

  cluster_ids <- as.character(seu$seurat_clusters)
  subtype_labels <- as.character(plyr::mapvalues(
    cluster_ids,
    from = as.character(annotation$cluster),
    to = annotation$epithelial_subtype
  ))

  seu$epithelial_subtype <- subtype_labels

  level_file <- file.path(out_dir, "epithelial_subtype_levels.txt")
  writeLines(sort(unique(subtype_labels)), level_file)
  subtype_levels <- readLines(level_file)
  seu$epithelial_subtype <- factor(seu$epithelial_subtype, levels = subtype_levels)

  p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_subtype", label = TRUE)
  ggsave(file.path(out_dir, "umap_epithelial_subtype.png"), p,
    width = 8, height = 6, units = "in", dpi = 300,
    bg = "white"
  )

  p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_cluster", label = TRUE)
  ggsave(file.path(out_dir, "umap_epithelial_cluster.png"), p,
    width = 8, height = 6, units = "in", dpi = 300,
    bg = "white"
  )

  Idents(seu) <- "epithelial_subtype"
  p <- tryCatch(
    h_dotplot(seu,
      features = genes_show,
      cluster.idents = TRUE
    ) + RotatedAxis(),
    error = function(e) {
      message("h_dotplot failed, using DotPlot: ", conditionMessage(e))
      DotPlot(seu, features = genes_show) + RotatedAxis()
    }
  )
  tryCatch(
    ggsave(file.path(out_dir, "dot_plot_top_markers_subtype.png"), p,
      width = max(8, length(genes_show) * 0.3),
      height = max(6, length(num_clusters) * 0.4),
      units = "in", dpi = 300,
      bg = "white"
    ),
    error = function(e) {
      message("dot_plot_top_markers_subtype skipped: ", conditionMessage(e))
    }
  )

  coords <- Embeddings(seu, reduction = "umap")
  colnames(coords) <- c("UMAP_1", "UMAP_2")
  coords <- as.data.frame(coords)
  seu <- AddMetaData(seu, metadata = coords)

  seu[["RNA"]]@layers$scale.data <- NULL
  seu[["RNA"]]@layers$data <- NULL
  qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))
  saveRDS(seu, file.path(out_dir, "seurat_object.rds"))

  metadata_file <- file.path(out_dir, "metadata.tsv")
  meta_out <- seu@meta.data
  factor_cols <- vapply(meta_out, is.factor, FUN.VALUE = logical(1))
  if (any(factor_cols)) {
    meta_out[factor_cols] <- lapply(meta_out[factor_cols], as.character)
  }
  meta_out$barcode <- rownames(meta_out)
  meta_out <- meta_out[, c("barcode", setdiff(colnames(meta_out), "barcode"))]
  write.table(meta_out,
    file = metadata_file,
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}

message("Done. Outputs under ", normalizePath(output_dir, mustWork = FALSE))
