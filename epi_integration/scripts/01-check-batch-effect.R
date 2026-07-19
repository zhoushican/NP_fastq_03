setwd("scripts")
library(Seurat)
library(ggplot2)

project_dir <- normalizePath("../..", mustWork = TRUE)
integration_root <- Sys.getenv(
  "NP_EPI_INT_ROOT",
  file.path(project_dir, "results/epi_integration/NP_epithelial_integrated")
)
out_dir <- file.path(integration_root, "no_correction")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

epi_base <- Sys.getenv(
  "NP_EPI_ANN_ROOT",
  file.path(project_dir, "results/epi_annotation")
)

samples <- read.delim(file.path(project_dir, "metadata/samples.tsv"), stringsAsFactors = FALSE)
sample_ids <- samples$sample_id
available <- sample_ids[file.exists(file.path(epi_base, sample_ids, "seurat_object.qs"))]
if (!length(available)) stop("No epithelial objects under ", epi_base)

seu_list <- lapply(available, function(sample_id) {
  seu <- qs::qread(file.path(epi_base, sample_id, "seurat_object.qs"))
  for (cn in grep("^RNA_snn_res", colnames(seu@meta.data), value = TRUE)) {
    seu@meta.data[[cn]] <- NULL
  }
  seu$sample_id <- sample_id
  seu$condition <- samples$condition[samples$sample_id == sample_id]
  seu
})

run_baseline <- function(seu, fig_prefix, qs_name) {
  seu <- JoinLayers(seu)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
  seu <- NormalizeData(seu)
  seu <- ScaleData(seu)
  seu <- RunPCA(seu, npcs = 50)
  seu <- RunUMAP(seu, reduction = "pca", dims = 1:30)
  vars <- intersect(c("sample_id", "condition", "epithelial_subtype", "epithelial_cluster"), colnames(seu@meta.data))
  p <- DimPlot(seu, reduction = "umap", group.by = vars, ncol = 1)
  ggsave(file.path(out_dir, paste0(fig_prefix, "check-batch-effect.png")), p, width = 6, height = max(4, length(vars) * 4), dpi = 300)
  seu[["RNA"]]@layers$data <- NULL
  seu[["RNA"]]@layers$scale.data <- NULL
  qs::qsave(seu, file.path(out_dir, qs_name))
  message("Saved ", qs_name, ": ", ncol(seu), " cells")
  invisible(seu)
}

seu <- merge(seu_list[[1]], y = seu_list[-1], add.cell.ids = available)
if ("epithelial_subtype" %in% colnames(seu@meta.data)) {
  seu$is_epithelial_clean <- !grepl("^Contaminant", as.character(seu$epithelial_subtype))
} else {
  seu$is_epithelial_clean <- TRUE
}
message("Contaminant cells: ", sum(!seu$is_epithelial_clean, na.rm = TRUE))

run_baseline(seu, "", "seurat_object.qs")
run_baseline(subset(seu, is_epithelial_clean == TRUE), "clean_", "seurat_object_clean.qs")
