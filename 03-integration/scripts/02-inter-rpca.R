setwd("scripts")
library(Seurat)
library(ggplot2)
library(dplyr)

input_file <- "../../results/integration/no_correction/seurat_object.qs"
out_dir <- "../../results/integration/rpca"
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

seu[["RNA"]] <- split(seu[["RNA"]], f = seu$sample_id)

seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)

## 基于 anchor 的整合对 cell cycle 比较敏感，课程这里预先矫正 S/G2M。
## NP 对象来自 01/02 脚本，列名是小写 s_score/g2m_score；这里自动兼容课程列名。
vars_to_regress <- intersect(
  c("s_score", "g2m_score", "S.Score", "G2M.Score"),
  colnames(seu@meta.data)
)

if (length(vars_to_regress) > 0) {
  message("Regressing variables: ", paste(vars_to_regress, collapse = ", "))
  seu <- ScaleData(seu, vars.to.regress = vars_to_regress)
} else {
  message("No cell-cycle score columns found; running ScaleData without regression.")
  seu <- ScaleData(seu)
}

seu <- RunPCA(seu)

npcs <- as.integer(Sys.getenv("NP_RPCA_NPCS", "30"))
k_anchor <- as.integer(Sys.getenv("NP_RPCA_K_ANCHOR", "20"))

## 可以通过调整 k.anchor 来控制整合强度：
## - 调大（如 30-50）：整合强度增加，但更容易过度整合。
## - 调小（如 5-15）：整合强度减弱，更保留生物差异，但批次效应可能残留。
seu <- IntegrateLayers(
  object = seu,
  method = RPCAIntegration,
  orig.reduction = "pca",
  new.reduction = "rpca",
  dims = 1:npcs,
  k.anchor = k_anchor,
  verbose = TRUE
)

seu <- RunUMAP(
  seu,
  reduction = "rpca",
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
  k_anchor = k_anchor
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

message("RPCA integration finished: ", normalizePath(out_dir))
