setwd("scripts")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

## Course-style integration step 01 for NP_fastq.
## This follows sc06/03-integration/scripts/01-check-batch-effect.R:
## merge annotated per-sample objects, run PCA/UMAP without correction,
## and inspect whether sample/condition dominates the embedding.

input_dir <- "../../results/annotation/NP_all_samples_auto_screen"
out_dir <- "../../results/integration/no_correction"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sample_ids <- c("Control1", "Control2", "Control3", "NP1", "NP2", "NP3", "NP4", "NP5", "NP6")
seu_list <- lapply(sample_ids, function(sample_id) {
  seu_file <- file.path(input_dir, sample_id, "seurat_object_auto.qs")
  message("Reading: ", seu_file)
  seu <- qs::qread(seu_file)

  cluster_names <- grep("^RNA_snn_res", colnames(seu@meta.data), value = TRUE)
  for (cluster_name in cluster_names) {
    seu@meta.data[[cluster_name]] <- NULL
  }

  seu$project_id <- "NP_fastq"
  seu$sample_id <- sample_id
  if (!"condition" %in% colnames(seu@meta.data)) {
    seu$condition <- ifelse(grepl("^Control", sample_id), "Control", "NP")
  }

  RenameCells(seu, add.cell.id = sample_id)
})

seu <- merge(x = seu_list[[1]], y = seu_list[-1])
rm(seu_list)
gc()

required_filter_cols <- c("initial_qc_pass", "is_HQ")
missing_filter_cols <- setdiff(required_filter_cols, colnames(seu@meta.data))
if (length(missing_filter_cols) > 0) {
  stop("Missing required filter columns: ", paste(missing_filter_cols, collapse = ", "))
}

filter_summary <- seu@meta.data %>%
  mutate(
    keep_integration = initial_qc_pass == TRUE & is_HQ == TRUE,
    high_mito_gt_0_25 = mito_frac > 0.25
  ) %>%
  count(condition, sample_id, keep_integration, initial_qc_pass, is_HQ, high_mito_gt_0_25, name = "n_cells")

write.table(filter_summary,
  file.path(out_dir, "integration_filter_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

keep_cells <- rownames(seu@meta.data)[seu@meta.data$initial_qc_pass == TRUE & seu@meta.data$is_HQ == TRUE]
message("Cells before integration filter: ", ncol(seu))
message("Cells after integration filter: ", length(keep_cells))
seu <- subset(seu, cells = keep_cells)

seu <- JoinLayers(seu)
seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
seu <- ScaleData(seu)
seu <- RunPCA(seu, npcs = 50)

npcs <- 30
seu <- RunUMAP(seu, reduction = "pca", dims = 1:npcs)

vars_to_show <- intersect(
  c("sample_id", "condition", "annotation_marker_pred"),
  colnames(seu@meta.data)
)

p <- DimPlot(seu,
  reduction = "umap",
  group.by = vars_to_show,
  ncol = 1,
  pt.size = 0.05
)
ggsave(file.path(out_dir, "check-batch-effect.png"), p,
  width = 8,
  height = length(vars_to_show) * 5,
  units = "in",
  dpi = 300,
  bg = "white"
)

for (var_to_show in vars_to_show) {
  p <- DimPlot(seu,
    reduction = "umap",
    group.by = var_to_show,
    pt.size = 0.05,
    label = var_to_show == "annotation_marker_pred"
  )
  ggsave(file.path(out_dir, paste0("umap_by_", var_to_show, ".png")), p,
    width = 8,
    height = 6,
    units = "in",
    dpi = 300,
    bg = "white"
  )
}

cell_counts <- seu@meta.data %>%
  count(condition, sample_id, annotation_marker_pred, name = "n_cells")
write.table(cell_counts,
  file.path(out_dir, "cell_counts_by_sample_annotation.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

object_summary <- data.frame(
  n_genes = nrow(seu),
  n_cells = ncol(seu),
  n_samples = length(unique(seu$sample_id)),
  n_conditions = length(unique(seu$condition)),
  stringsAsFactors = FALSE
)
write.table(object_summary,
  file.path(out_dir, "object_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

seu[["RNA"]]@layers$data <- NULL
seu[["RNA"]]@layers$scale.data <- NULL
qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))
saveRDS(seu, file.path(out_dir, "seurat_object.rds"))

sink(file.path(out_dir, "sessionInfo.txt"))
print(sessionInfo())
sink()
