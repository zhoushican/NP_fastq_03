setwd("scripts")
library(Matrix)
library(Seurat)
library(ggplot2)
library(magrittr)
library(dplyr)

## Course-style full annotation script for NP data.
## Follows sc06/02-annotation/scripts/01-HS_BM_manual_annotation.R
## Input: 01-scrna-qc/data/processed/<sample_id>/ from 03-calculate_metrics.R
## Does NOT require 05-create_filtered_seurat.R.

sample_sheet <- if (file.exists("../../metadata/samples.tsv")) {
  "../../metadata/samples.tsv"
} else {
  stop("Cannot find metadata/samples.tsv")
}
samples <- read.delim(sample_sheet, stringsAsFactors = FALSE, check.names = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  samples <- samples[samples$sample_id %in% args, , drop = FALSE]
}
if (!nrow(samples)) {
  stop("No samples to process.")
}

input_dir <- "../../01-scrna-qc/data/processed"
output_dir <- "../../results/annotation/NP_processed_course"

for (si in seq_len(nrow(samples))) {
  sample_id <- samples$sample_id[si]
  message("=== ", sample_id, " ===")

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

  head(features)
  head(barcodes)

  dim(counts)
  dim(features)
  dim(barcodes)

  rownames(counts) <- make.unique(features$V2)
  colnames(counts) <- rownames(barcodes)

  seu <- CreateSeuratObject(
    counts = counts,
    meta.data = barcodes
  )
  rm(counts, features, barcodes)
  gc()

  seu$is_HQ <- FALSE
  summary(seu$mito_frac)
  seu$is_HQ[seu$n_genes >= 500 & seu$mito_frac <= 0.1] <- TRUE
  # seu$is_HQ[seu$n_genes >= 500 & seu$nuclear_frac >= 0.1] <- TRUE

  seu <- subset(seu, is_HQ == TRUE)

  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
  seu <- NormalizeData(seu)

  seu <- ScaleData(seu)
  seu <- RunPCA(seu, npcs = 50)

  ## [检查点]选择合适的PCs
  p <- ElbowPlot(seu, ndims = 50)
  ggsave(file.path(out_dir, "elbow_plot.png"), p,
    width = 4, height = 4, units = "in", dpi = 300,
    bg = "white"
  )

  ## [决策点]选择合适的PCs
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

  ## [检查点]cell cycle effect
  if (length(qc_metrics) > 0) {
    p <- FeaturePlot(seu, features = qc_metrics, ncol = 4, pt.size = 0.1)
    ggsave(file.path(out_dir, "feature_plot_qc_metrics.png"), p,
      width = 16, height = 6, units = "in", dpi = 300,
      bg = "white"
    )
  }

  ## [决策点]是否regress out cell cycle
  if (all(c("s_score", "g2m_score") %in% colnames(seu@meta.data))) {
    seu <- ScaleData(seu, vars.to.regress = c("s_score", "g2m_score"))
    seu <- RunPCA(seu, npcs = 50)
    npcs <- 30
    seu <- RunUMAP(seu, dims = 1:npcs)

    ## [检查点]cell cycle effect是否得到矫正
    if (length(qc_metrics) > 0) {
      p <- FeaturePlot(seu, features = qc_metrics, ncol = 4, pt.size = 0.1)
      ggsave(file.path(out_dir, "feature_plot_qc_metrics_regress_out.png"), p,
        width = 16, height = 6, units = "in", dpi = 300,
        bg = "white"
      )
    }
  }

  seu <- FindNeighbors(seu, dims = 1:npcs, k.param = 10)

  ## [检查点]选择聚类分辨率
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

  ## [决策点]选择聚类结果
  seu$seurat_clusters <- seu$RNA_snn_res.0.4
  Idents(seu) <- "seurat_clusters"

  ## [专家经验]人工注释(与Google Search AI合作)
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

  known_marker_file <- "../data/NP_known_markers.tsv"
  if (file.exists(known_marker_file)) {
    known_markers <- read.table(known_marker_file,
      header = TRUE, sep = "\t", stringsAsFactors = FALSE
    )
    known_genes <- unique(known_markers$gene)
    known_genes <- known_genes[known_genes %in% rownames(seu)]
    if (length(known_genes) > 0) {
      p <- DotPlot(seu, features = known_genes) + RotatedAxis()
      ggsave(file.path(out_dir, "dot_plot_known_markers.png"), p,
        width = max(10, length(known_genes) * 0.22),
        height = max(6, length(num_clusters) * 0.35),
        units = "in", dpi = 300,
        bg = "white"
      )
    }
  }

  ## save markers
  write.table(markers, file.path(out_dir, "markers.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  write.table(top_markers, file.path(out_dir, "top_markers.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  ## qc metrics for clusters
  if (length(qc_metrics) > 0) {
    p <- VlnPlot(seu, features = qc_metrics, ncol = 2, pt.size = 0)
    ggsave(file.path(out_dir, "qc_metrics_per_cluster.png"), p,
      width = 8, height = 12, units = "in", dpi = 300,
      bg = "white"
    )
  }

  ## Annotation结果
  annotation_file <- file.path(out_dir, "annotation.txt")
  if (!file.exists(annotation_file)) {
    annotation_template <- top_markers %>%
      group_by(cluster) %>%
      summarise(top_markers = paste(gene, collapse = ","), .groups = "drop") %>%
      mutate(
        celltype_level2 = "Unknown",
        celltype_level1 = "Unknown",
        note = ""
      ) %>%
      select(cluster, celltype_level2, celltype_level1, top_markers, note)
    write.table(annotation_template, annotation_file,
      sep = "\t", quote = FALSE, row.names = FALSE
    )
    message("Annotation template written: ", annotation_file)
    message("Fill annotation.txt for ", sample_id, ", then rerun this script.")
    next
  }

  annotation <- read.table(annotation_file, header = TRUE, sep = "\t")
  head(annotation)

  ## support celltype_level2 / annotation column as level2
  if ("celltype_level2" %in% colnames(annotation)) {
    level2_col <- "celltype_level2"
  } else if ("annotation" %in% colnames(annotation)) {
    level2_col <- "annotation"
  } else {
    stop("annotation.txt must contain celltype_level2 or annotation column")
  }

  stale_cols <- c(
    "annotation", "celltype_level1", "celltype_level2",
    "celltype_level3", "UMAP_1", "UMAP_2"
  )
  for (col in stale_cols) {
    if (col %in% colnames(seu@meta.data)) {
      seu[[col]] <- NULL
    }
  }

  cluster_ids <- as.character(seu$seurat_clusters)
  level2_labels <- as.character(plyr::mapvalues(
    cluster_ids,
    from = as.character(annotation$cluster),
    to = annotation[[level2_col]]
  ))
  level1_labels <- if ("celltype_level1" %in% colnames(annotation)) {
    as.character(plyr::mapvalues(
      cluster_ids,
      from = as.character(annotation$cluster),
      to = annotation$celltype_level1
    ))
  } else {
    mapping_file <- "../data/celltype_level1_mapping.tsv"
    if (file.exists(mapping_file)) {
      level1_map <- read.table(mapping_file,
        header = TRUE, sep = "\t", stringsAsFactors = FALSE
      )
      as.character(plyr::mapvalues(
        level2_labels,
        from = level1_map$celltype_level2,
        to = level1_map$celltype_level1,
        warn_missing = FALSE
      ))
    } else {
      rep(NA_character_, length(cluster_ids))
    }
  }

  seu$celltype_level2 <- level2_labels
  seu$annotation <- level2_labels
  seu$celltype_level1 <- level1_labels
  seu$celltype_level3 <- NA_character_

  level_file <- file.path(out_dir, "annotation_levels.txt")
  writeLines(sort(unique(level2_labels)), level_file)
  annotation_levels <- readLines(level_file)
  seu$celltype_level2 <- factor(seu$celltype_level2, levels = annotation_levels)
  seu$annotation <- factor(seu$annotation, levels = annotation_levels)

  level1_file <- file.path(out_dir, "celltype_level1_levels.txt")
  writeLines(sort(unique(level1_labels)), level1_file)
  level1_levels <- readLines(level1_file)
  seu$celltype_level1 <- factor(seu$celltype_level1, levels = level1_levels)

  p <- DimPlot(seu, reduction = "umap", group.by = "annotation", label = TRUE)
  ggsave(file.path(out_dir, "umap_annotation.png"), p,
    width = 8, height = 6, units = "in", dpi = 300,
    bg = "white"
  )

  p <- DimPlot(seu, reduction = "umap", group.by = "celltype_level1", label = TRUE)
  ggsave(file.path(out_dir, "umap_celltype_level1.png"), p,
    width = 8, height = 6, units = "in", dpi = 300,
    bg = "white"
  )

  p <- DimPlot(seu, reduction = "umap", group.by = "celltype_level2", label = TRUE)
  ggsave(file.path(out_dir, "umap_celltype_level2.png"), p,
    width = 8, height = 6, units = "in", dpi = 300,
    bg = "white"
  )

  Idents(seu) <- "annotation"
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
    ggsave(file.path(out_dir, "dot_plot_top_markers_annotation.png"), p,
      width = max(8, length(genes_show) * 0.3),
      height = max(6, length(num_clusters) * 0.4),
      units = "in", dpi = 300,
      bg = "white"
    ),
    error = function(e) {
      message("dot_plot_top_markers_annotation skipped: ", conditionMessage(e))
    }
  )

  ## check LowQ cells on emptydrops diagnosis plot
  if (all(c("nuclear_frac", "n_UMIs", "annotation") %in% colnames(seu@meta.data))) {
    data_plot <- FetchData(seu, vars = c("nuclear_frac", "n_UMIs", "annotation"))
    p <- ggplot(data_plot, aes(nuclear_frac, n_UMIs)) +
      geom_point(aes(color = annotation == "LowQ"), size = 0.5) +
      scale_color_manual(values = c("grey", "red")) +
      scale_y_log10() +
      guides(color = guide_legend(override.aes = list(size = 2))) +
      theme_linedraw()
    ggsave(file.path(out_dir, "nuclear_frac_vs_n_UMIs.png"), p,
      width = 6, height = 4, units = "in", dpi = 300,
      bg = "white"
    )
  }

  ## save all results to metadata
  coords <- Embeddings(seu, reduction = "umap")
  colnames(coords) <- c("UMAP_1", "UMAP_2")
  coords <- as.data.frame(coords)
  seu <- AddMetaData(seu, metadata = coords)

  ## save files
  seu[["RNA"]]@layers$scale.data <- NULL
  seu[["RNA"]]@layers$data <- NULL
  qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))
  saveRDS(seu, file.path(out_dir, "seurat_object.rds"))

  ## save metadata (character labels; explicit barcode column for downstream tools)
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
