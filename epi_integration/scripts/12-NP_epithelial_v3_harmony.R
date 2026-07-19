## DEPRECATED: use NP_fastq course scripts (13-15 / 11-13) + run_course_consistent_82409_v3_ccreg.sh
setwd("scripts")
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(dplyr)
  library(data.table)
})
source("../../03-integration/R/integration_helpers.R")

## v3 stage I (Harmony): integrate epithelial candidates.
## 2000 HVG, NO cell-cycle regression (per v3 spec), 30 PC, Harmony(sample_id, theta=2),
## res grid with primary res=0.4.

cand_qs <- "../../results/integration/course_consistent_82409_v3/epithelial_candidates/seurat_object_counts.qs"
out_dir <- "../../results/epi_integration/course_consistent_82409_v3/harmony"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

npcs <- 30L
primary_res <- 0.4
resolutions <- c(0.4, 0.6, 0.8, 1.0)

stopifnot(file.exists(cand_qs))
message("Loading epithelial candidates: ", cand_qs)
epi <- qs::qread(cand_qs)
DefaultAssay(epi) <- "RNA"
if (inherits(epi[["RNA"]], "Assay5")) epi[["RNA"]] <- JoinLayers(epi[["RNA"]])
message("Epithelial candidates: ", nrow(epi), " genes x ", ncol(epi), " cells")

epi <- NormalizeData(epi, verbose = FALSE)
epi <- FindVariableFeatures(epi, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
epi <- ScaleData(epi, verbose = FALSE)  # no cell-cycle regression (v3)
epi <- RunPCA(epi, npcs = 50, verbose = FALSE)
epi <- RunHarmony(epi, group.by.vars = "sample_id", reduction.use = "pca",
  dims.use = 1:npcs, reduction.save = "harmony", theta = 2, verbose = FALSE)
epi <- RunUMAP(epi, reduction = "harmony", dims = 1:npcs, reduction.name = "umap", verbose = FALSE)
epi <- FindNeighbors(epi, reduction = "harmony", dims = 1:npcs,
  graph.name = c("epi_harmony_nn", "epi_harmony_snn"), verbose = FALSE)
for (res in resolutions) {
  col <- cluster_col("epithelial_clusters", res)
  epi <- FindClusters(epi, graph.name = "epi_harmony_snn", resolution = res,
    cluster.name = col, verbose = FALSE)
  message(col, ": ", length(unique(epi@meta.data[[col]])), " clusters")
}
epi$epithelial_clusters <- epi@meta.data[[cluster_col("epithelial_clusters", primary_res)]]
Idents(epi) <- "epithelial_clusters"
message("primary res=", primary_res, " -> ", length(unique(epi$epithelial_clusters)), " clusters")

save_plot(DimPlot(epi, reduction = "umap", group.by = "epithelial_clusters", label = TRUE, pt.size = 0.1) +
  ggtitle(sprintf("Epithelial harmony clusters (res=%.1f)", primary_res)),
  file.path(out_dir, "umap_epithelial_clusters.png"), 9, 7)
save_plot(DimPlot(epi, reduction = "umap", group.by = "sample_id", pt.size = 0.1) + ggtitle("sample_id"),
  file.path(out_dir, "umap_by_sample_id.png"), 9, 7)
save_plot(DimPlot(epi, reduction = "umap", group.by = "condition", pt.size = 0.1) + ggtitle("condition"),
  file.path(out_dir, "umap_by_condition.png"), 9, 7)

fwrite(data.table(n_genes = nrow(epi), n_cells = ncol(epi),
  n_samples = length(unique(epi$sample_id)), primary_resolution = primary_res,
  n_clusters = length(unique(epi$epithelial_clusters))),
  file.path(out_dir, "clustered_object_summary.tsv"), sep = "\t")

qs::qsave(epi, file.path(out_dir, "seurat_object_clustered.qs"))
message("Stage I done. ", ncol(epi), " cells, ", length(unique(epi$epithelial_clusters)), " clusters.")
message("Output: ", normalizePath(out_dir))
