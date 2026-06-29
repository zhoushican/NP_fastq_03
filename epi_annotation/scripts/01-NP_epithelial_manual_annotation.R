setwd("scripts")

library(Matrix)
library(Seurat)
library(ggplot2)
library(magrittr)
library(dplyr)

## Epithelial subset re-analysis (≈ sc06/02-annotation/01-HS_BM_manual_annotation.R).
## 1) Identify epithelial barcodes from 02-annotation/01 auto screen
## 2) Rebuild Seurat from raw counts (01-scrna-qc processed)
## 3) Re-run QC / PCA / UMAP / cluster (res=0.4)
## 4) Manual epithelial_subtype annotation via annotation.txt

project_dir <- normalizePath("../..", mustWork = TRUE)
sample_sheet <- file.path(project_dir, "metadata/samples.tsv")
auto_screen_dir <- file.path(project_dir, "results/annotation/NP_all_samples_auto_screen")
seed_label_file <- file.path(project_dir, "epi_annotation/data/epithelial_seed_labels.tsv")
input_dir <- file.path(project_dir, "01-scrna-qc/data/processed")
output_dir <- file.path(project_dir, "results/epi_annotation")

samples <- read.delim(sample_sheet, stringsAsFactors = FALSE, check.names = FALSE)
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  samples <- samples[samples$sample_id %in% args, , drop = FALSE]
}
if (!nrow(samples)) {
  stop("No samples to process.")
}

epithelial_labels <- readLines(seed_label_file)
epithelial_labels <- epithelial_labels[nzchar(trimws(epithelial_labels)) & !grepl("^#", epithelial_labels)]
if (!length(epithelial_labels)) {
  stop("No epithelial seed labels found in ", seed_label_file)
}

get_epithelial_barcodes <- function(sample_id, auto_screen_dir, epithelial_labels) {
  meta_file <- file.path(auto_screen_dir, sample_id, "metadata_with_marker_pred.tsv")
  qs_file <- file.path(auto_screen_dir, sample_id, "seurat_object_auto.qs")

  if (file.exists(meta_file)) {
    meta <- read.delim(meta_file, stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
    if (!"annotation_marker_pred" %in% colnames(meta)) {
      stop("annotation_marker_pred not found in ", meta_file,
        ". Run 02-annotation/01-np_all_samples_auto_screen.R first.")
    }
    epithelial <- rownames(meta)[meta$annotation_marker_pred %in% epithelial_labels]
    return(unique(epithelial))
  }

  if (file.exists(qs_file)) {
    seu_full <- qs::qread(qs_file)
    if (!"annotation_marker_pred" %in% colnames(seu_full@meta.data)) {
      stop("annotation_marker_pred not found in ", qs_file)
    }
    epithelial <- rownames(seu_full@meta.data)[
      as.character(seu_full$annotation_marker_pred) %in% epithelial_labels
    ]
    return(unique(epithelial))
  }

  stop("Cannot find auto screen output for ", sample_id, " under ", auto_screen_dir)
}

for (si in seq_len(nrow(samples))) {
  sample_id <- samples$sample_id[si]
  message("=== ", sample_id, " (epithelial subset) ===")

  epithelial_barcodes <- get_epithelial_barcodes(sample_id, auto_screen_dir, epithelial_labels)
  if (!length(epithelial_barcodes)) {
    message("No epithelial cells for ", sample_id, ", skipping.")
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

  seu <- CreateSeuratObject(counts = counts, meta.data = barcodes)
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

  npcs <- 30
  seu <- RunUMAP(seu, dims = 1:npcs)

  if (all(c("s_score", "g2m_score") %in% colnames(seu@meta.data))) {
    seu <- ScaleData(seu, vars.to.regress = c("s_score", "g2m_score"))
    seu <- RunPCA(seu, npcs = 50)
    seu <- RunUMAP(seu, dims = 1:npcs)
  }

  seu <- FindNeighbors(seu, dims = 1:npcs, k.param = 10)
  seu <- FindClusters(seu, resolution = 0.4, verbose = FALSE)
  seu$seurat_clusters <- seu$RNA_snn_res.0.4
  seu$epithelial_cluster <- as.character(seu$seurat_clusters)
  Idents(seu) <- "seurat_clusters"

  p <- DimPlot(seu, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
  ggsave(file.path(out_dir, "umap_clusters_res_0.4.png"), p,
    width = 8, height = 6, units = "in", dpi = 300, bg = "white"
  )

  markers <- FindAllMarkers(seu, only.pos = TRUE)
  markers$pct_diff <- markers$pct.1 - markers$pct.2
  markers$rank_metric <- markers$pct_diff * -log10(markers$p_val_adj + 1e-300)
  top_markers <- markers %>%
    group_by(cluster) %>%
    arrange(desc(rank_metric)) %>%
    slice_head(n = 5)

  genes_show <- unique(top_markers$gene)
  num_clusters <- unique(Idents(seu))

  source("../R/h_dotplot.R")
  p <- tryCatch(
    h_dotplot(seu, features = genes_show, cluster.idents = TRUE) + RotatedAxis(),
    error = function(e) {
      DotPlot(seu, features = genes_show) + RotatedAxis()
    }
  )
  ggsave(file.path(out_dir, "dot_plot_top_markers.png"), p,
    width = max(8, length(genes_show) * 0.3),
    height = max(6, length(num_clusters) * 0.4),
    units = "in", dpi = 300, bg = "white"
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
        units = "in", dpi = 300, bg = "white"
      )
    }
  }

  write.table(markers, file.path(out_dir, "markers.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  write.table(top_markers, file.path(out_dir, "top_markers.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  annotation_file <- file.path(out_dir, "annotation.txt")
  if (!file.exists(annotation_file)) {
    annotation_template <- top_markers %>%
      group_by(cluster) %>%
      summarise(top_markers = paste(gene, collapse = ","), .groups = "drop") %>%
      mutate(epithelial_subtype = "Unknown", note = "") %>%
      select(cluster, epithelial_subtype, top_markers, note)
    write.table(annotation_template, annotation_file,
      sep = "\t", quote = FALSE, row.names = FALSE
    )
    message("Annotation template written: ", annotation_file)
    message("Fill annotation.txt, then rerun for ", sample_id, ".")
    next
  }

  annotation <- read.table(annotation_file, header = TRUE, sep = "\t")
  if (!"epithelial_subtype" %in% colnames(annotation)) {
    stop("annotation.txt must contain epithelial_subtype column")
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
  seu$epithelial_subtype <- factor(seu$epithelial_subtype, levels = readLines(level_file))

  p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_subtype", label = TRUE)
  ggsave(file.path(out_dir, "umap_epithelial_subtype.png"), p,
    width = 8, height = 6, units = "in", dpi = 300, bg = "white"
  )

  coords <- Embeddings(seu, reduction = "umap")
  colnames(coords) <- c("UMAP_1", "UMAP_2")
  seu <- AddMetaData(seu, metadata = as.data.frame(coords))

  seu[["RNA"]]@layers$scale.data <- NULL
  seu[["RNA"]]@layers$data <- NULL
  qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))
  saveRDS(seu, file.path(out_dir, "seurat_object.rds"))

  meta_out <- seu@meta.data
  meta_out$barcode <- rownames(meta_out)
  write.table(meta_out, file.path(out_dir, "metadata.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}

message("Done. Outputs under ", normalizePath(output_dir, mustWork = FALSE))
