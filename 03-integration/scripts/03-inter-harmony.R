setwd("scripts")
library(Seurat)
library(harmony)
library(ggplot2)
library(dplyr)

input_file <- "../../results/integration/no_correction/seurat_object.qs"
out_dir <- "../../results/integration/harmony"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(input_file))

seu <- qs::qread(input_file)
DefaultAssay(seu) <- "RNA"

message("Input object")
print(seu)
message("Samples:")
print(table(seu$sample_id))
message("Conditions:")
print(table(seu$condition))

seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)
seu <- ScaleData(seu)
seu <- RunPCA(seu)

npcs <- as.integer(Sys.getenv("NP_HARMONY_NPCS", "30"))
theta <- as.numeric(Sys.getenv("NP_HARMONY_THETA", "2"))

## theta 是一个非常关键的多样性惩罚参数：
## theta = 0：不进行整合，结果更接近原始 PCA。
## theta 越大：整合力度越强，但过大时可能抹掉真实生物学差异。
seu <- RunHarmony(
  object = seu,
  group.by.vars = "sample_id",
  reduction.use = "pca",
  dims.use = 1:npcs,
  theta = theta
)

seu <- RunUMAP(
  seu,
  reduction = "harmony",
  reduction.name = "umap",
  dims = 1:npcs
)

vars_to_show <- intersect(
  c("sample_id", "condition", "annotation_marker_pred"),
  colnames(seu@meta.data)
)

p <- DimPlot(
  seu,
  reduction = "umap",
  group.by = vars_to_show,
  ncol = 1
)
fig_file <- file.path(out_dir, "check-batch-effect.png")
ggsave(
  p,
  file = fig_file,
  width = 7,
  height = length(vars_to_show) * 4,
  unit = "in",
  dpi = 300
)

for (var in vars_to_show) {
  p_one <- DimPlot(seu, reduction = "umap", group.by = var) +
    ggtitle(var)
  ggsave(
    p_one,
    file = file.path(out_dir, paste0("umap_by_", var, ".png")),
    width = 8,
    height = 6,
    unit = "in",
    dpi = 300
  )
}

if ("annotation_marker_pred" %in% colnames(seu@meta.data)) {
  counts_tab <- as.data.frame(table(
    sample_id = seu$sample_id,
    condition = seu$condition,
    annotation_marker_pred = seu$annotation_marker_pred
  ))
  counts_tab <- counts_tab[counts_tab$Freq > 0, ]
  write.table(
    counts_tab,
    file = file.path(out_dir, "cell_counts_by_sample_annotation.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

object_summary <- data.frame(
  n_genes = nrow(seu),
  n_cells = ncol(seu),
  n_samples = length(unique(seu$sample_id)),
  n_conditions = length(unique(seu$condition)),
  npcs = npcs,
  theta = theta
)
write.table(
  object_summary,
  file = file.path(out_dir, "object_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

## update object
seu <- JoinLayers(seu)
seu[["RNA"]]@layers$data <- NULL
seu[["RNA"]]@layers$scale.data <- NULL

qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))
saveRDS(seu, file.path(out_dir, "seurat_object.rds"))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("Harmony integration finished: ", normalizePath(out_dir))
