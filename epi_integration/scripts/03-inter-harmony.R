setwd("scripts")
library(Seurat)
library(harmony)
library(ggplot2)

project_dir <- normalizePath("../..", mustWork = TRUE)
integration_root <- file.path(project_dir, "results/epi_integration/NP_epithelial_integrated")
out_dir <- file.path(integration_root, "harmony")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

seu <- qs::qread(file.path(integration_root, "no_correction/seurat_object.qs"))

seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)
seu <- ScaleData(seu)
seu <- RunPCA(seu)

npcs <- 30
n_samples <- length(unique(seu$sample_id))

if (n_samples < 2) {
  message("Only ", n_samples, " sample(s); skipping Harmony and using PCA for UMAP.")
  seu <- RunUMAP(seu, reduction = "pca", dims = 1:npcs, reduction.name = "umap")
} else {
  seu <- RunHarmony(
    object = seu,
    group.by.vars = "sample_id",
    reduction.use = "pca",
    dims.use = 1:npcs,
    theta = 2
  )
  seu <- RunUMAP(seu, reduction = "harmony", reduction.name = "umap", dims = 1:npcs)
}

vars_to_show <- intersect(
  c("sample_id", "condition", "epithelial_subtype", "epithelial_cluster"),
  colnames(seu@meta.data)
)

p <- DimPlot(seu, reduction = "umap", group.by = vars_to_show, ncol = 1)
ggsave(
  file.path(out_dir, "check-batch-effect.png"), p,
  width = 6, height = max(4, length(vars_to_show) * 4), unit = "in", dpi = 300
)

seu <- JoinLayers(seu)
seu[["RNA"]]@layers$data <- NULL
seu[["RNA"]]@layers$scale.data <- NULL
qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))
