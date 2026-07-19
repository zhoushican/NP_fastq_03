setwd("scripts")
library(Seurat)
library(harmony)
library(ggplot2)

project_dir <- normalizePath("../..", mustWork = TRUE)
integration_root <- Sys.getenv(
  "NP_EPI_INT_ROOT",
  file.path(project_dir, "results/epi_integration/NP_epithelial_integrated")
)
out_dir <- file.path(integration_root, "harmony")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

run_harmony <- function(input_file, fig_prefix, qs_name) {
  seu <- qs::qread(input_file)
  seu <- NormalizeData(seu)
  seu <- FindVariableFeatures(seu)
  seu <- ScaleData(seu)
  seu <- RunPCA(seu)
  npcs <- 30
  seu <- RunHarmony(seu, group.by.vars = "sample_id", reduction.use = "pca", dims.use = 1:npcs, theta = 2)
  seu <- RunUMAP(seu, reduction = "harmony", reduction.name = "umap", dims = 1:npcs)
  vars <- intersect(c("sample_id", "condition", "epithelial_subtype", "epithelial_cluster"), colnames(seu@meta.data))
  p <- DimPlot(seu, reduction = "umap", group.by = vars, ncol = 1)
  ggsave(file.path(out_dir, paste0(fig_prefix, "check-batch-effect.png")), p, width = 6, height = max(4, length(vars) * 4), dpi = 300)
  seu <- JoinLayers(seu)
  seu[["RNA"]]@layers$data <- NULL
  seu[["RNA"]]@layers$scale.data <- NULL
  qs::qsave(seu, file.path(out_dir, qs_name))
  message("Saved harmony ", qs_name, ": ", ncol(seu), " cells")
}

base_dir <- file.path(integration_root, "no_correction")
run_harmony(file.path(base_dir, "seurat_object.qs"), "", "seurat_object.qs")
run_harmony(file.path(base_dir, "seurat_object_clean.qs"), "clean_", "seurat_object_clean.qs")
