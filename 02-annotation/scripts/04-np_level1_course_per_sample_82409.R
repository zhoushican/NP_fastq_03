setwd("scripts")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(data.table)
})

## v3 stage D: course-consistent Level1 per sample on the FIXED 82,409 QC set.
## Unlike 01-NP_manual_annotation_course.R (reads 01-scrna-qc/data/processed with
## its own is_HQ refilter -> 64,944 cells), this subsets the fixed QC object so the
## full 82,409 set is carried forward unchanged. Two-pass in one run: cluster +
## FindAllMarkers -> top_markers.tsv -> fill_annotation_from_markers.py -> apply level1.

qc_rds <- "../../results/qc/filtered_seurat/np_filtered_qc_seurat.rds"
out_root <- "../../results/annotation/course_consistent_level1_82409_v3"
per_sample_dir <- file.path(out_root, "per_sample")
dir.create(per_sample_dir, showWarnings = FALSE, recursive = TRUE)

fill_py <- normalizePath("fill_annotation_from_markers.py")
npcs <- 30L
primary_res <- 0.4

stopifnot(file.exists(qc_rds))
message("Loading fixed QC object: ", qc_rds)
qc <- readRDS(qc_rds)
DefaultAssay(qc) <- "RNA"
if (inherits(qc[["RNA"]], "Assay5")) {
  qc[["RNA"]] <- JoinLayers(qc[["RNA"]])
}
message("QC object: ", nrow(qc), " genes x ", ncol(qc), " cells")

samples <- sort(unique(as.character(qc$sample_id)))
message("Samples: ", paste(samples, collapse = ", "))

combined <- vector("list", length(samples))

for (sid in samples) {
  message("=== ", sid, " ===")
  out_dir <- file.path(per_sample_dir, sid)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  cells <- colnames(qc)[as.character(qc$sample_id) == sid]
  counts <- GetAssayData(qc, assay = "RNA", layer = "counts")[, cells, drop = FALSE]
  md <- qc@meta.data[cells, , drop = FALSE]
  seu <- CreateSeuratObject(counts = counts, meta.data = md, project = sid)
  rm(counts, md)
  gc()

  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  cc <- intersect(c("s_score", "g2m_score"), colnames(seu@meta.data))
  if (length(cc) == 2) {
    seu <- ScaleData(seu, vars.to.regress = cc, verbose = FALSE)
  } else {
    seu <- ScaleData(seu, verbose = FALSE)
  }
  seu <- RunPCA(seu, npcs = 50, verbose = FALSE)
  seu <- RunUMAP(seu, dims = 1:npcs, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = 1:npcs, k.param = 10, verbose = FALSE)
  seu <- FindClusters(seu, resolution = primary_res, verbose = FALSE)
  seu$seurat_clusters <- seu@meta.data[[paste0("RNA_snn_res.", primary_res)]]
  Idents(seu) <- "seurat_clusters"
  message("  clusters: ", length(unique(seu$seurat_clusters)))

  markers <- FindAllMarkers(seu, only.pos = TRUE, verbose = FALSE)
  markers$pct_diff <- markers$pct.1 - markers$pct.2
  markers$rank_metric <- markers$pct_diff * -log10(markers$p_val_adj + 1e-300)
  top_markers <- markers %>%
    group_by(cluster) %>%
    arrange(desc(rank_metric)) %>%
    slice_head(n = 5)
  write.table(markers, file.path(out_dir, "markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(top_markers, file.path(out_dir, "top_markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  ## pass2: deterministic marker fill -> annotation.txt (celltype_level2/level1)
  ann_file <- file.path(out_dir, "annotation.txt")
  rc <- system2("python3", c(shQuote(fill_py), shQuote(normalizePath(out_dir))))
  if (rc != 0 || !file.exists(ann_file)) {
    stop("fill_annotation_from_markers.py failed for ", sid)
  }
  annotation <- read.table(ann_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

  cluster_ids <- as.character(seu$seurat_clusters)
  level2 <- as.character(plyr::mapvalues(cluster_ids,
    from = as.character(annotation$cluster), to = annotation$celltype_level2, warn_missing = FALSE))
  level1 <- as.character(plyr::mapvalues(cluster_ids,
    from = as.character(annotation$cluster), to = annotation$celltype_level1, warn_missing = FALSE))
  seu$celltype_level2 <- level2
  seu$celltype_level1 <- level1

  p <- DimPlot(seu, reduction = "umap", group.by = "celltype_level1", label = TRUE) + ggtitle(paste(sid, "Level1"))
  ggsave(file.path(out_dir, "umap_celltype_level1.png"), p, width = 8, height = 6, dpi = 150, bg = "white")

  meta_out <- seu@meta.data
  meta_out$barcode <- rownames(meta_out)
  fwrite(as.data.table(meta_out), file.path(out_dir, "metadata.tsv"), sep = "\t")

  combined[[sid]] <- data.table(
    barcode = rownames(seu@meta.data),
    sample_id = sid,
    condition = as.character(seu$condition),
    celltype_level1 = level1,
    celltype_level2 = level2
  )
  rm(seu, markers, top_markers)
  gc()
}

all_l1 <- rbindlist(combined)
fwrite(all_l1, file.path(out_root, "level1_all_cells.tsv.gz"), sep = "\t")
fwrite(all_l1[, .N, by = celltype_level1][order(-N)], file.path(out_root, "level1_counts.tsv"), sep = "\t")
fwrite(all_l1[, .N, by = .(sample_id, celltype_level1)][order(sample_id, celltype_level1)],
  file.path(out_root, "level1_by_sample.tsv"), sep = "\t")

message("Stage D done. Total cells: ", nrow(all_l1))
print(all_l1[, .N, by = celltype_level1][order(-N)])
message("Outputs: ", normalizePath(out_root))
