setwd("scripts")
library(Seurat)
library(ggplot2)

## NP extension: map per-sample epithelial_subtype to integrated epithelial object.
## Optionally propagate to full harmony object with --map-to-full.

project_dir <- normalizePath("../..", mustWork = TRUE)
integration_root <- file.path(project_dir, "results/epi_integration/NP_epithelial_integrated")
epi_base <- file.path(project_dir, "results/epi_annotation")

args <- commandArgs(trailingOnly = TRUE)
map_to_full <- "--map-to-full" %in% args

harmony_file <- file.path(integration_root, "harmony/seurat_object.qs")
if (!file.exists(harmony_file)) {
  stop("Run 03-inter-harmony.R first.")
}

samples <- read.delim(file.path(project_dir, "metadata/samples.tsv"), stringsAsFactors = FALSE)
seu <- qs::qread(harmony_file)

subtype_vec <- rep(NA_character_, ncol(seu))
names(subtype_vec) <- colnames(seu)
cluster_vec <- rep(NA_character_, ncol(seu))
names(cluster_vec) <- colnames(seu)

for (i in seq_len(nrow(samples))) {
  sample_id <- samples$sample_id[i]
  seu_file <- file.path(epi_base, sample_id, "seurat_object.qs")
  if (!file.exists(seu_file)) next
  seu_sample <- qs::qread(seu_file)
  if (!"epithelial_subtype" %in% colnames(seu_sample@meta.data)) next

  sample_cells <- paste0(sample_id, "_", rownames(seu_sample@meta.data))
  hit <- intersect(sample_cells, names(subtype_vec))
  if (!length(hit)) next

  subtype_vec[hit] <- as.character(seu_sample$epithelial_subtype)[
    match(sub("^[^_]+_", "", hit), rownames(seu_sample@meta.data))
  ]
  if ("epithelial_cluster" %in% colnames(seu_sample@meta.data)) {
    cluster_vec[hit] <- as.character(seu_sample$epithelial_cluster)[
      match(sub("^[^_]+_", "", hit), rownames(seu_sample@meta.data))
    ]
  }
}

seu$epithelial_subtype <- subtype_vec[colnames(seu)]
seu$epithelial_cluster <- cluster_vec[colnames(seu)]

out_dir <- file.path(integration_root, "harmony")
p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_subtype", label = TRUE)
ggsave(file.path(out_dir, "umap_epithelial_subtype.png"), p,
  width = 8, height = 6, units = "in", dpi = 300
)

seu[["RNA"]]@layers$data <- NULL
seu[["RNA"]]@layers$scale.data <- NULL
qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))
message("Mapped epithelial_subtype for ", sum(!is.na(seu$epithelial_subtype)), " / ", ncol(seu), " cells")

if (map_to_full) {
  full_file <- file.path(project_dir, "results/integration/harmony/seurat_object.qs")
  stopifnot(file.exists(full_file))
  seu_full <- qs::qread(full_file)
  full_subtype <- rep(NA_character_, ncol(seu_full))
  names(full_subtype) <- colnames(seu_full)

  for (i in seq_len(nrow(samples))) {
    sample_id <- samples$sample_id[i]
    seu_file <- file.path(epi_base, sample_id, "seurat_object.qs")
    if (!file.exists(seu_file)) next
    seu_sample <- qs::qread(seu_file)
    if (!"epithelial_subtype" %in% colnames(seu_sample@meta.data)) next
    sample_cells <- paste0(sample_id, "_", rownames(seu_sample@meta.data))
    hit <- intersect(sample_cells, names(full_subtype))
    if (!length(hit)) next
    full_subtype[hit] <- as.character(seu_sample$epithelial_subtype)[
      match(sub("^[^_]+_", "", hit), rownames(seu_sample@meta.data))
    ]
  }

  seu_full$epithelial_subtype <- full_subtype[colnames(seu_full)]
  seu_full[["RNA"]]@layers$data <- NULL
  seu_full[["RNA"]]@layers$scale.data <- NULL
  qs::qsave(seu_full, full_file)
  message("Updated full harmony object with epithelial_subtype")
}
