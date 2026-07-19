suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(dplyr)
})

script_file <- sub(
  "^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]]
)
project_dir <- normalizePath(file.path(dirname(script_file), "../.."), mustWork = TRUE)
source(file.path(project_dir, "R/np_course_helpers.R"))

input_file <- normalizePath(
  np_arg_value(
    "--input",
    file.path(
      project_dir,
      "results/integration/course_level1_82409/no_correction/seurat_object.qs"
    )
  ),
  mustWork = FALSE
)
output_dir <- normalizePath(
  np_arg_value(
    "--outdir",
    file.path(project_dir, "results/integration/course_level1_82409/harmony")
  ),
  mustWork = FALSE
)
resolution <- as.numeric(Sys.getenv("NP_COURSE_HARMONY_RESOLUTION", "0.4"))
expected_cells <- as.integer(Sys.getenv("NP_COURSE_EXPECTED_CELLS", "82409"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

seu <- np_load_seurat(input_file)
sample_ids <- read.delim(
  file.path(project_dir, "metadata/samples.tsv"),
  stringsAsFactors = FALSE
)$sample_id
np_validate_cell_universe(seu, sample_ids, expected_cells)

set.seed(20260718)
seu <- JoinLayers(seu)
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
seu <- RunHarmony(
  object = seu,
  group.by.vars = "sample_id",
  reduction.use = "pca",
  dims.use = 1:30,
  theta = 2,
  verbose = FALSE
)
seu <- RunUMAP(
  seu,
  reduction = "harmony",
  dims = 1:30,
  reduction.name = "umap",
  seed.use = 20260718,
  verbose = FALSE
)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:30, verbose = FALSE)
for (res in c(0.2, 0.4, 0.6, 0.8, 1.0)) {
  seu <- FindClusters(
    seu,
    resolution = res,
    random.seed = 20260718,
    verbose = FALSE
  )
}
cluster_col <- paste0("RNA_snn_res.", resolution)
if (!cluster_col %in% colnames(seu@meta.data)) {
  stop("Requested Harmony cluster column not found: ", cluster_col)
}
seu$harmony_clusters <- as.character(seu@meta.data[[cluster_col]])
seu$seurat_clusters <- factor(seu$harmony_clusters)
Idents(seu) <- "harmony_clusters"

plot_vars <- intersect(
  c(
    "harmony_clusters", "sample_id", "condition",
    "celltype_level1_course", "celltype_level1_broad_course"
  ),
  colnames(seu@meta.data)
)
p <- DimPlot(
  seu,
  reduction = "umap",
  group.by = plot_vars,
  label = FALSE,
  ncol = 1,
  pt.size = 0.05
)
ggsave(
  file.path(output_dir, "check_batch_effect_harmony.png"),
  p,
  width = 8,
  height = max(6, length(plot_vars) * 5),
  dpi = 300,
  bg = "white"
)
p_cluster <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "harmony_clusters",
  label = TRUE,
  pt.size = 0.05
)
ggsave(
  file.path(output_dir, "umap_harmony_clusters.png"),
  p_cluster,
  width = 9,
  height = 7,
  dpi = 300,
  bg = "white"
)

markers <- FindAllMarkers(
  seu,
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0.25,
  verbose = FALSE
)
markers$pct_diff <- markers$pct.1 - markers$pct.2
markers$rank_metric <- markers$pct_diff * -log10(markers$p_val_adj + 1e-300)
markers <- markers %>% arrange(cluster, desc(rank_metric))
top_markers <- markers %>% group_by(cluster) %>% slice_head(n = 15) %>% ungroup()
np_write_tsv(markers, file.path(output_dir, "harmony_cluster_markers.tsv"))
np_write_tsv(top_markers, file.path(output_dir, "harmony_cluster_top_markers.tsv"))

fine_agreement <- np_cluster_majority(seu$harmony_clusters, seu$celltype_level1_course)
broad_agreement <- np_cluster_majority(seu$harmony_clusters, seu$celltype_level1_broad_course)
np_write_tsv(
  fine_agreement$distribution,
  file.path(output_dir, "course_label_distribution_by_harmony_cluster.tsv")
)
np_write_tsv(
  fine_agreement$majority,
  file.path(output_dir, "course_label_majority_by_harmony_cluster.tsv")
)
np_write_tsv(
  broad_agreement$distribution,
  file.path(output_dir, "course_broad_label_distribution_by_harmony_cluster.tsv")
)

np_write_tsv(seu@meta.data, file.path(output_dir, "metadata.tsv"), row.names = TRUE)
seu <- np_drop_dense_layers(seu)
qs::qsave(seu, file.path(output_dir, "seurat_object.qs"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Saved course Harmony object: ", output_dir)
