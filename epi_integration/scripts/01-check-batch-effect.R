setwd("scripts")
library(Seurat)
library(ggplot2)

project_dir <- normalizePath("../..", mustWork = TRUE)
out_dir <- file.path(project_dir, "results/epi_integration/NP_epithelial_integrated/no_correction")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

samples <- read.delim(file.path(project_dir, "metadata/samples.tsv"), stringsAsFactors = FALSE)
sample_ids <- samples$sample_id
epi_base <- file.path(project_dir, "results/epi_annotation")

available <- sample_ids[file.exists(file.path(epi_base, sample_ids, "seurat_object.qs"))]
missing <- setdiff(sample_ids, available)
if (length(missing)) {
  message("Missing epithelial seurat_object.qs for: ", paste(missing, collapse = ", "))
  message("Run epi_annotation/scripts/01-NP_epithelial_manual_annotation.R first.")
}
if (!length(available)) {
  stop("No epithelial seurat objects found under ", epi_base)
}

message("Merging ", length(available), " / ", length(sample_ids), " samples")

seu_list <- lapply(available, function(sample_id) {
  seu <- qs::qread(file.path(epi_base, sample_id, "seurat_object.qs"))
  cluster_names <- grep("^RNA_snn_res", colnames(seu@meta.data), value = TRUE)
  for (cluster_name in cluster_names) {
    seu@meta.data[[cluster_name]] <- NULL
  }
  seu$sample_id <- sample_id
  seu$condition <- samples$condition[samples$sample_id == sample_id]
  seu
})

seu <- merge(x = seu_list[[1]], y = seu_list[-1], add.cell.ids = available)
seu <- JoinLayers(seu)

if ("epithelial_subtype" %in% colnames(seu@meta.data)) {
  drop_labels <- c("Exclude", "Unknown")
  n_before <- ncol(seu)
  keep <- !(seu$epithelial_subtype %in% drop_labels)
  seu <- seu[, keep]
  message(
    "Dropped Exclude/Unknown epithelial cells: ",
    n_before, " -> ", ncol(seu),
    " (removed ", n_before - ncol(seu), ")"
  )
}
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
seu <- NormalizeData(seu)
seu <- ScaleData(seu)
seu <- RunPCA(seu, npcs = 50)

npcs <- 30
seu <- RunUMAP(seu, reduction = "pca", dims = 1:npcs)

vars_to_show <- intersect(
  c("sample_id", "condition", "epithelial_subtype", "epithelial_cluster"),
  colnames(seu@meta.data)
)

p <- DimPlot(seu, reduction = "umap", group.by = vars_to_show, ncol = 1)
ggsave(
  file.path(out_dir, "check-batch-effect.png"), p,
  width = 6, height = max(4, length(vars_to_show) * 4), unit = "in", dpi = 300
)

seu[["RNA"]]@layers$data <- NULL
seu[["RNA"]]@layers$scale.data <- NULL
qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))
message("Saved: ", normalizePath(out_dir))
