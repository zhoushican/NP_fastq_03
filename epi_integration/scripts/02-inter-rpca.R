setwd("scripts")
library(Seurat)
library(ggplot2)

project_dir <- normalizePath("../..", mustWork = TRUE)
integration_root <- file.path(project_dir, "results/epi_integration/NP_epithelial_integrated")
out_dir <- file.path(integration_root, "rpca")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

seu <- qs::qread(file.path(integration_root, "no_correction/seurat_object.qs"))
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$sample_id)

seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)

if (all(c("s_score", "g2m_score") %in% colnames(seu@meta.data))) {
  seu <- ScaleData(seu, vars.to.regress = c("s_score", "g2m_score"))
} else {
  seu <- ScaleData(seu)
}
seu <- RunPCA(seu)

npcs <- 30
seu <- IntegrateLayers(seu,
  method = RPCAIntegration,
  orig.reduction = "pca",
  new.reduction = "rpca",
  dims = 1:npcs,
  k.anchor = 20,
  verbose = TRUE
)

seu <- RunUMAP(seu, reduction = "rpca", reduction.name = "umap", dims = 1:npcs)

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
