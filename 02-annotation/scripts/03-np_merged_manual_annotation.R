setwd("scripts")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(magrittr)
  library(dplyr)
})

## Manual annotation helper for the merged filtered Seurat object from 01-scrna-qc.
## Optional branch: explore clusters before Harmony integration (Harmony main line can skip).
## Course-style workflow: fill annotation.txt, then rerun to write labels.

input_rds <- "../../results/qc/filtered_seurat/np_filtered_qc_seurat.rds"
output_dir <- "../../results/annotation/NP_processed/"
sample_id <- "NP_all_samples"
out_dir <- file.path(output_dir, sample_id)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

seu <- readRDS(input_rds)
DefaultAssay(seu) <- "RNA"

if (!"seurat_clusters" %in% colnames(seu@meta.data)) {
  stop("seurat_clusters not found. Run QC/clustering before annotation.")
}
Idents(seu) <- "seurat_clusters"

seu
table(seu$sample_id)
table(seu$condition)
table(seu$seurat_clusters)

p <- DimPlot(seu, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
ggsave(file.path(out_dir, "umap_clusters.png"), p,
  width = 8, height = 6, units = "in", dpi = 300,
  bg = "white"
)

p <- DimPlot(seu, reduction = "umap", group.by = "sample_id")
ggsave(file.path(out_dir, "umap_sample_id.png"), p,
  width = 8, height = 6, units = "in", dpi = 300,
  bg = "white"
)

p <- DimPlot(seu, reduction = "umap", group.by = "condition")
ggsave(file.path(out_dir, "umap_condition.png"), p,
  width = 8, height = 6, units = "in", dpi = 300,
  bg = "white"
)

qc_metrics <- intersect(
  c(
    "n_genes",
    "n_UMIs",
    "mito_frac",
    "nuclear_frac",
    "doublet_score",
    "ambient_frac_decontx",
    "s_score",
    "g2m_score"
  ),
  colnames(seu@meta.data)
)

if (length(qc_metrics) > 0) {
  p <- FeaturePlot(seu, features = qc_metrics, ncol = 4, pt.size = 0.1)
  ggsave(file.path(out_dir, "feature_plot_qc_metrics.png"), p,
    width = 16, height = 6, units = "in", dpi = 300,
    bg = "white"
  )

  p <- VlnPlot(seu, features = qc_metrics, ncol = 2, pt.size = 0)
  ggsave(file.path(out_dir, "qc_metrics_per_cluster.png"), p,
    width = 8, height = 12, units = "in", dpi = 300,
    bg = "white"
  )
}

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
p <- h_dotplot(seu,
  features = genes_show,
  cluster.idents = TRUE
) + RotatedAxis()
ggsave(file.path(out_dir, "dot_plot_top_markers.png"), p,
  width = max(8, length(genes_show) * 0.3),
  height = max(6, length(num_clusters) * 0.4),
  units = "in", dpi = 300,
  bg = "white"
)

known_markers <- read.table("../data/NP_known_markers.tsv",
  header = TRUE, sep = "\t", stringsAsFactors = FALSE
)
known_genes <- unique(known_markers$gene)
known_genes <- known_genes[known_genes %in% rownames(seu)]
p <- DotPlot(seu, features = known_genes) + RotatedAxis()
ggsave(file.path(out_dir, "dot_plot_known_markers.png"), p,
  width = max(10, length(known_genes) * 0.22),
  height = max(6, length(num_clusters) * 0.35),
  units = "in", dpi = 300,
  bg = "white"
)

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
    mutate(
      celltype_level1 = "Unknown",
      celltype_level2 = "Unknown",
      confidence = "review",
      note = ""
    ) %>%
    select(cluster, celltype_level1, celltype_level2, confidence, top_markers, note)

  write.table(annotation_template, annotation_file,
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  message("Annotation template written: ", annotation_file)
  message("Fill annotation.txt, then rerun this script.")
  quit(save = "no", status = 0)
}

annotation <- read.table(annotation_file,
  header = TRUE, sep = "\t", stringsAsFactors = FALSE
)
head(annotation)

required_cols <- c("cluster", "celltype_level1", "celltype_level2")
missing_cols <- setdiff(required_cols, colnames(annotation))
if (length(missing_cols) > 0) {
  stop("annotation.txt is missing columns: ", paste(missing_cols, collapse = ", "))
}

seu$celltype_level1 <- plyr::mapvalues(
  as.character(seu$seurat_clusters),
  from = as.character(annotation$cluster),
  to = annotation$celltype_level1
)

seu$celltype_level2 <- plyr::mapvalues(
  as.character(seu$seurat_clusters),
  from = as.character(annotation$cluster),
  to = annotation$celltype_level2
)

level_file <- file.path(out_dir, "annotation_levels.txt")
if (!file.exists(level_file)) {
  writeLines(unique(annotation$celltype_level1), level_file)
}
annotation_levels <- readLines(level_file)
seu$celltype_level1 <- factor(seu$celltype_level1, levels = annotation_levels)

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

Idents(seu) <- "celltype_level1"
p <- h_dotplot(seu,
  features = genes_show,
  cluster.idents = TRUE
) + RotatedAxis()
ggsave(file.path(out_dir, "dot_plot_top_markers_annotation.png"), p,
  width = max(8, length(genes_show) * 0.3),
  height = max(6, length(unique(seu$celltype_level1)) * 0.5),
  units = "in", dpi = 300,
  bg = "white"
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
write.table(seu@meta.data,
  file = metadata_file,
  sep = "\t", quote = FALSE, row.names = TRUE
)

write.table(as.data.frame(table(seu$celltype_level1, seu$condition)),
  file = file.path(out_dir, "celltype_level1_by_condition.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

session_file <- file.path(out_dir, "sessionInfo.txt")
sink(session_file)
print(sessionInfo())
sink()
