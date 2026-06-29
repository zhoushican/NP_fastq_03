setwd("scripts")
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(dplyr)
  library(data.table)
})

source("../R/integration_helpers.R")

input_file <- "../../results/integration/harmony/seurat_object.qs"
out_dir <- "../../results/annotation/harmony_level1"
epi_out_dir <- "../../results/annotation/harmony_epithelial"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(epi_out_dir, showWarnings = FALSE, recursive = TRUE)

prefix <- "np_harmony_level1"
epi_prefix <- "np_harmony_epithelial"
npcs <- as.integer(Sys.getenv("NP_HARMONY_LEVEL1_NPCS", "30"))
primary_resolution <- as.numeric(Sys.getenv("NP_HARMONY_LEVEL1_RES", "0.6"))
resolutions <- c(0.4, 0.6, 0.8, 1.0)

level1_panels <- list(
  Epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CLDN4"),
  Immune = c("PTPRC", "CD3D", "CD3E", "TRBC1", "TRBC2", "IL7R", "CCL5", "NKG7", "GNLY", "MS4A1", "CD79A", "JCHAIN", "LYZ", "TPSAB1"),
  Endothelial = c("PECAM1", "VWF", "CLDN5", "ACKR1", "SELE", "SPARCL1"),
  Fibroblast_Stromal = c("COL1A1", "COL1A2", "DCN", "LUM", "MGP", "TAGLN", "ACTA2", "FGF7"),
  Cycling_Unresolved = c("MKI67", "TOP2A", "UBE2C", "CDC20", "STMN1")
)

epithelial_level2_panels <- list(
  Basal = c("KRT5", "KRT14", "TP63", "KRT15", "S100A2"),
  Suprabasal = c("KRT4", "KRT13", "KRT17", "SERPINB3", "SERPINB4", "KRT6A", "KRT16", "KLF5"),
  Secretory_Goblet = c("SCGB1A1", "SCGB3A1", "MUC5AC", "MUC5B", "TFF3", "CST1"),
  Glandular_Serous = c("LTF", "LYZ", "STATH", "ZG16B", "MUC7"),
  Ciliated = c("FOXJ1", "TPPP3", "PIFO", "CAPS", "C20orf85", "C9orf24"),
  Ionocyte = c("FOXI1", "CFTR", "ASCL3"),
  Tuft = c("POU2F3", "DCLK1", "RGS13", "LRMP")
)

marker_panels <- rbind(
  panel_to_table(level1_panels, "level1_annotation"),
  panel_to_table(epithelial_level2_panels, "epithelial_level2")
)
write_tsv(marker_panels, file.path(out_dir, paste0(prefix, "_marker_panels.tsv")))

message("Loading: ", input_file)
stopifnot(file.exists(input_file))
seu <- qs::qread(input_file)
DefaultAssay(seu) <- "RNA"

if (!"harmony" %in% names(seu@reductions)) {
  stop("Harmony reduction not found in input object.")
}
if (!"annotation_marker_pred" %in% colnames(seu@meta.data)) {
  stop("annotation_marker_pred is required for seed level1 labels.")
}

message("Full object: ", nrow(seu), " genes x ", ncol(seu), " cells")
message("Rebuilding neighbors and clusters on harmony reduction.")
seu <- FindNeighbors(
  seu,
  reduction = "harmony",
  dims = 1:npcs,
  graph.name = c("harmony_nn", "harmony_snn"),
  verbose = FALSE
)

for (res in resolutions) {
  col <- cluster_col("harmony_clusters", res)
  seu <- FindClusters(
    seu,
    graph.name = "harmony_snn",
    resolution = res,
    cluster.name = col,
    verbose = FALSE
  )
  message(col, ": ", length(unique(seu@meta.data[[col]])), " clusters")
}

primary_col <- cluster_col("harmony_clusters", primary_resolution)
seu$harmony_clusters <- seu@meta.data[[primary_col]]
Idents(seu) <- "harmony_clusters"

annotation_seed <- as.character(seu$annotation_marker_pred)
epithelial_seed <- c("Epithelial", "Basal", "Ciliated", "Secretory_Goblet", "Glandular_Serous", "Suprabasal", "Ionocyte")
immune_seed <- c("T_NK", "B", "Plasma", "Myeloid", "Mast")

seu$level1_annotation <- case_when(
  annotation_seed %in% epithelial_seed ~ "Epithelial",
  annotation_seed %in% immune_seed ~ "Immune",
  annotation_seed == "Endothelial" ~ "Endothelial",
  annotation_seed == "Fibroblast" ~ "Fibroblast_Stromal",
  annotation_seed == "Cycling" ~ "Cycling_Unresolved",
  TRUE ~ "Unknown"
)
seu$level1_annotation <- factor(
  seu$level1_annotation,
  levels = c("Epithelial", "Immune", "Endothelial", "Fibroblast_Stromal", "Cycling_Unresolved", "Unknown")
)

seu$epithelial_level2_seed <- ifelse(
  seu$level1_annotation == "Epithelial",
  ifelse(annotation_seed == "Epithelial", "Epithelial_Unresolved", annotation_seed),
  NA_character_
)

message("Level1 counts:")
print(table(seu$level1_annotation, useNA = "ifany"))

full_meta <- as.data.table(seu@meta.data, keep.rownames = "cell_barcode")
write_tsv(
  full_meta[, .N, by = .(level1_annotation)][order(-N)],
  file.path(out_dir, paste0(prefix, "_level1_counts.tsv"))
)
write_tsv(
  full_meta[, .N, by = .(condition, level1_annotation)][order(condition, level1_annotation)],
  file.path(out_dir, paste0(prefix, "_level1_by_condition.tsv"))
)
write_tsv(
  full_meta[, .N, by = .(sample_id, condition, level1_annotation)][order(sample_id, level1_annotation)],
  file.path(out_dir, paste0(prefix, "_level1_by_sample.tsv"))
)
write_tsv(
  full_meta[, .N, by = .(harmony_clusters, level1_annotation)][order(as.numeric(as.character(harmony_clusters)), level1_annotation)],
  file.path(out_dir, paste0(prefix, "_cluster_by_level1.tsv"))
)
write_tsv(
  full_meta,
  file.path(out_dir, paste0(prefix, "_cell_metadata.tsv.gz"))
)

object_summary <- data.table(
  n_genes = nrow(seu),
  n_cells = ncol(seu),
  n_samples = length(unique(seu$sample_id)),
  n_conditions = length(unique(seu$condition)),
  primary_resolution = primary_resolution,
  n_harmony_clusters = length(unique(seu$harmony_clusters)),
  n_epithelial_cells = sum(seu$level1_annotation == "Epithelial")
)
write_tsv(object_summary, file.path(out_dir, paste0(prefix, "_object_summary.tsv")))

if (!"data" %in% Layers(seu[["RNA"]])) {
  seu <- NormalizeData(seu, verbose = FALSE)
}

if ("umap" %in% names(seu@reductions)) {
  save_plot(
    DimPlot(seu, reduction = "umap", group.by = "harmony_clusters", label = TRUE, pt.size = 0.05) +
      ggtitle("Harmony clusters"),
    file.path(out_dir, paste0(prefix, "_umap_by_harmony_clusters.png")),
    9,
    7
  )
  save_plot(
    DimPlot(seu, reduction = "umap", group.by = "level1_annotation", label = TRUE, pt.size = 0.05) +
      ggtitle("Level1 annotation"),
    file.path(out_dir, paste0(prefix, "_umap_by_level1_annotation.png")),
    9,
    7
  )
  save_plot(
    DimPlot(seu, reduction = "umap", group.by = "annotation_marker_pred", pt.size = 0.05) +
      ggtitle("Seed annotation_marker_pred"),
    file.path(out_dir, paste0(prefix, "_umap_by_annotation_marker_pred.png")),
    9,
    7
  )
  save_plot(
    DimPlot(seu, reduction = "umap", group.by = "condition", pt.size = 0.05) +
      ggtitle("Condition"),
    file.path(out_dir, paste0(prefix, "_umap_by_condition.png")),
    9,
    7
  )
}

level1_features <- present_genes(seu, unique(unlist(level1_panels)))
if (length(level1_features) > 0) {
  save_plot(
    DotPlot(seu, features = level1_features, group.by = "level1_annotation") +
      RotatedAxis() +
      ggtitle("Level1 marker panel"),
    file.path(out_dir, paste0(prefix, "_dotplot_level1_markers.png")),
    max(10, length(level1_features) * 0.26),
    5.5
  )
}

core_features <- present_genes(
  seu,
  c("EPCAM", "KRT19", "KRT5", "KRT14", "TP63", "KRT17", "SERPINB3", "MUC5AC", "MUC5B", "SCGB1A1", "LTF", "FOXJ1", "TPPP3", "PTPRC", "COL1A1", "PECAM1")
)
if (length(core_features) > 0 && "umap" %in% names(seu@reductions)) {
  save_plot(
    FeaturePlot(seu, features = core_features, reduction = "umap", ncol = 4, pt.size = 0.05),
    file.path(out_dir, paste0(prefix, "_featureplot_core_markers.png")),
    14,
    max(5, ceiling(length(core_features) / 4) * 3.2)
  )
}

message("Saving level1 Seurat object.")
seu_to_save <- strip_expression_layers(seu)
qs::qsave(seu_to_save, file.path(out_dir, paste0(prefix, "_seurat.qs")))
saveRDS(seu_to_save, file.path(out_dir, paste0(prefix, "_seurat.rds")))
rm(seu_to_save)
gc()

level1_meta_for_epi <- seu@meta.data
epi_cells <- rownames(level1_meta_for_epi)[level1_meta_for_epi$level1_annotation == "Epithelial"]
stopifnot(length(epi_cells) > 0)
rm(seu)
gc()

message("Building epithelial subset from original counts matrix.")
epi_source <- qs::qread(input_file)
DefaultAssay(epi_source) <- "RNA"
counts_mat <- GetAssayData(epi_source, assay = "RNA", layer = "counts")
missing_epi_cells <- setdiff(epi_cells, colnames(counts_mat))
if (length(missing_epi_cells) > 0) {
  stop("Missing epithelial cells in counts matrix: ", paste(head(missing_epi_cells, 10), collapse = ", "))
}
epi_counts <- counts_mat[, epi_cells, drop = FALSE]
epi_metadata <- level1_meta_for_epi[epi_cells, , drop = FALSE]
epi <- CreateSeuratObject(counts = epi_counts, meta.data = epi_metadata, project = "NP_epithelial")
rm(epi_source, counts_mat, epi_counts, epi_metadata, level1_meta_for_epi)
gc()
DefaultAssay(epi) <- "RNA"
message("Epithelial object: ", nrow(epi), " genes x ", ncol(epi), " cells")

epi <- NormalizeData(epi, verbose = FALSE)
epi <- FindVariableFeatures(epi, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
vars_to_regress <- intersect(c("s_score", "g2m_score", "S.Score", "G2M.Score"), colnames(epi@meta.data))
if (length(vars_to_regress) > 0) {
  epi <- ScaleData(epi, vars.to.regress = vars_to_regress, verbose = FALSE)
} else {
  epi <- ScaleData(epi, verbose = FALSE)
}
epi <- RunPCA(epi, npcs = 50, verbose = FALSE)
epi <- RunHarmony(
  object = epi,
  group.by.vars = "sample_id",
  reduction.use = "pca",
  dims.use = 1:npcs,
  reduction.save = "harmony",
  theta = 2,
  verbose = FALSE
)
epi <- RunUMAP(epi, reduction = "harmony", dims = 1:npcs, reduction.name = "umap", verbose = FALSE)
epi <- FindNeighbors(
  epi,
  reduction = "harmony",
  dims = 1:npcs,
  graph.name = c("epithelial_harmony_nn", "epithelial_harmony_snn"),
  verbose = FALSE
)
for (res in resolutions) {
  col <- cluster_col("epithelial_clusters", res)
  epi <- FindClusters(
    epi,
    graph.name = "epithelial_harmony_snn",
    resolution = res,
    cluster.name = col,
    verbose = FALSE
  )
  message(col, ": ", length(unique(epi@meta.data[[col]])), " clusters")
}
epi_primary_col <- cluster_col("epithelial_clusters", primary_resolution)
epi$epithelial_clusters <- epi@meta.data[[epi_primary_col]]
Idents(epi) <- "epithelial_clusters"

epi_meta <- as.data.table(epi@meta.data, keep.rownames = "cell_barcode")
write_tsv(
  epi_meta[, .N, by = .(epithelial_level2_seed)][order(-N)],
  file.path(epi_out_dir, paste0(epi_prefix, "_level2_seed_counts.tsv"))
)
write_tsv(
  epi_meta[, .N, by = .(condition, epithelial_level2_seed)][order(condition, epithelial_level2_seed)],
  file.path(epi_out_dir, paste0(epi_prefix, "_level2_seed_by_condition.tsv"))
)
write_tsv(
  epi_meta[, .N, by = .(sample_id, condition, epithelial_level2_seed)][order(sample_id, epithelial_level2_seed)],
  file.path(epi_out_dir, paste0(epi_prefix, "_level2_seed_by_sample.tsv"))
)
write_tsv(
  epi_meta[, .N, by = .(epithelial_clusters, epithelial_level2_seed)][order(as.numeric(as.character(epithelial_clusters)), epithelial_level2_seed)],
  file.path(epi_out_dir, paste0(epi_prefix, "_cluster_by_level2_seed.tsv"))
)
write_tsv(epi_meta, file.path(epi_out_dir, paste0(epi_prefix, "_cell_metadata.tsv.gz")))

epi_summary <- data.table(
  n_genes = nrow(epi),
  n_cells = ncol(epi),
  n_samples = length(unique(epi$sample_id)),
  n_conditions = length(unique(epi$condition)),
  primary_resolution = primary_resolution,
  n_epithelial_clusters = length(unique(epi$epithelial_clusters))
)
write_tsv(epi_summary, file.path(epi_out_dir, paste0(epi_prefix, "_object_summary.tsv")))

save_plot(
  DimPlot(epi, reduction = "umap", group.by = "epithelial_clusters", label = TRUE, pt.size = 0.05) +
    ggtitle("Epithelial harmony clusters"),
  file.path(epi_out_dir, paste0(epi_prefix, "_umap_by_epithelial_clusters.png")),
  9,
  7
)
save_plot(
  DimPlot(epi, reduction = "umap", group.by = "epithelial_level2_seed", label = TRUE, pt.size = 0.05) +
    ggtitle("Epithelial level2 seed labels"),
  file.path(epi_out_dir, paste0(epi_prefix, "_umap_by_level2_seed.png")),
  9,
  7
)
save_plot(
  DimPlot(epi, reduction = "umap", group.by = "condition", pt.size = 0.05) +
    ggtitle("Epithelial condition"),
  file.path(epi_out_dir, paste0(epi_prefix, "_umap_by_condition.png")),
  9,
  7
)
save_plot(
  DimPlot(epi, reduction = "umap", group.by = "sample_id", pt.size = 0.05) +
    ggtitle("Epithelial sample_id"),
  file.path(epi_out_dir, paste0(epi_prefix, "_umap_by_sample_id.png")),
  9,
  7
)

epi_features <- present_genes(epi, unique(unlist(epithelial_level2_panels)))
if (length(epi_features) > 0) {
  save_plot(
    DotPlot(epi, features = epi_features, group.by = "epithelial_clusters") +
      RotatedAxis() +
      ggtitle("Epithelial level2 marker panel by cluster"),
    file.path(epi_out_dir, paste0(epi_prefix, "_dotplot_level2_markers_by_cluster.png")),
    max(10, length(epi_features) * 0.28),
    max(6, length(unique(epi$epithelial_clusters)) * 0.28)
  )
  save_plot(
    DotPlot(epi, features = epi_features, group.by = "epithelial_level2_seed") +
      RotatedAxis() +
      ggtitle("Epithelial level2 marker panel by seed label"),
    file.path(epi_out_dir, paste0(epi_prefix, "_dotplot_level2_markers_by_seed.png")),
    max(10, length(epi_features) * 0.28),
    6
  )
}

epi_featureplot_genes <- present_genes(
  epi,
  c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT14", "TP63", "KRT15", "KRT17", "SERPINB3", "SERPINB4", "KRT6A", "KRT16", "KLF5", "MUC5AC", "MUC5B", "SCGB1A1", "CST1", "LTF", "LYZ", "FOXJ1", "TPPP3", "PIFO", "FOXI1", "CFTR")
)
if (length(epi_featureplot_genes) > 0) {
  save_plot(
    FeaturePlot(epi, features = epi_featureplot_genes, reduction = "umap", ncol = 5, pt.size = 0.05),
    file.path(epi_out_dir, paste0(epi_prefix, "_featureplot_epithelial_markers.png")),
    16,
    max(5, ceiling(length(epi_featureplot_genes) / 5) * 3)
  )
}

epi_to_save <- strip_expression_layers(epi)
qs::qsave(epi_to_save, file.path(epi_out_dir, paste0(epi_prefix, "_seurat.qs")))
saveRDS(epi_to_save, file.path(epi_out_dir, paste0(epi_prefix, "_seurat.rds")))
writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0(prefix, "_sessionInfo.txt")))
writeLines(capture.output(sessionInfo()), file.path(epi_out_dir, paste0(epi_prefix, "_sessionInfo.txt")))

message("Finished level1 and epithelial subset workflow.")
message("Level1 output: ", normalizePath(out_dir))
message("Epithelial output: ", normalizePath(epi_out_dir))
