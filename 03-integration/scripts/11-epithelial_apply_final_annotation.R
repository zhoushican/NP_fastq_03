setwd("scripts")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(data.table)
})

source("../R/integration_helpers.R")

input_file <- "../../results/annotation/harmony_epithelial/np_harmony_epithelial_seurat.qs"
final_file <- "../../results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_cluster_annotation_final.tsv"
proposed_file <- "../../results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_cluster_annotation_proposed.tsv"
out_dir <- "../../results/annotation/harmony_epithelial/cluster_annotation"
prefix <- "np_harmony_epithelial"

allowed_level2 <- c(epithelial_level2_labels(), contaminant_level2_labels())

marker_panels <- list(
  Basal = c("KRT5", "KRT14", "TP63", "KRT15", "S100A2"),
  Suprabasal = c("KRT4", "KRT13", "KRT17", "SERPINB3", "SERPINB4", "NOTCH3", "MGST1", "KRT6A", "KRT16", "KLF5"),
  Squamous_Differentiated = c("IVL", "SPRR1A", "SPRR1B", "SPRR2A", "SPRR3", "TGM1"),
  Secretory_Club = c("SCGB1A1", "SCGB3A1", "TSPAN8", "SPDEF"),
  Secretory_Goblet = c("MUC5AC", "MUC5B", "TFF3", "FCGBP", "AGR2", "CST1"),
  Glandular_Serous = c("LTF", "LYZ", "STATH", "ZG16B", "MUC7", "BPIFB1"),
  Ciliated = c("FOXJ1", "TPPP3", "PIFO", "CAPS", "C20orf85", "C9orf24"),
  Ionocyte = c("FOXI1", "CFTR", "ASCL3"),
  Tuft = c("POU2F3", "DCLK1", "RGS13", "LRMP", "TRPM5"),
  Cycling = c("MKI67", "TOP2A", "UBE2C", "CDC20", "STMN1")
)

message("Loading: ", input_file)
stopifnot(file.exists(input_file))
stopifnot(file.exists(final_file))

epi <- qs::qread(input_file)
DefaultAssay(epi) <- "RNA"

if (!"data" %in% Layers(epi[["RNA"]])) {
  epi <- NormalizeData(epi, verbose = FALSE)
}

final <- fread(final_file)
required_cols <- c("epithelial_clusters", "final_level2", "final_level3")
missing_cols <- setdiff(required_cols, colnames(final))
if (length(missing_cols) > 0) {
  stop("Final annotation file is missing columns: ", paste(missing_cols, collapse = ", "))
}

final[, epithelial_clusters := as.character(epithelial_clusters)]
final[, final_level2 := trimws(as.character(final_level2))]
final[, final_level3 := trimws(as.character(final_level3))]

if (any(is.na(final$final_level2) | final$final_level2 == "" | final$final_level2 == "Unknown")) {
  bad <- final[is.na(final_level2) | final_level2 == "" | final_level2 == "Unknown", epithelial_clusters]
  stop("final_level2 is missing or Unknown for cluster(s): ", paste(bad, collapse = ", "))
}

bad_labels <- setdiff(unique(final$final_level2), allowed_level2)
if (length(bad_labels) > 0) {
  stop(
    "Unexpected final_level2 label(s): ", paste(bad_labels, collapse = ", "),
    "\nAllowed: ", paste(allowed_level2, collapse = ", ")
  )
}

cluster_ids <- sort(as.integer(unique(as.character(epi$epithelial_clusters))))
final_ids <- sort(as.integer(as.character(final$epithelial_clusters)))
if (!identical(cluster_ids, final_ids)) {
  stop(
    "Cluster IDs in object and final annotation do not match.\nObject: ",
    paste(cluster_ids, collapse = ", "),
    "\nFinal: ", paste(final_ids, collapse = ", ")
  )
}

l2_map <- setNames(final$final_level2, final$epithelial_clusters)
l3_map <- setNames(final$final_level3, final$epithelial_clusters)
cell_clusters <- as.character(epi$epithelial_clusters)
epi$epithelial_level2_final <- unname(l2_map[cell_clusters])
epi$epithelial_level3_final <- unname(l3_map[cell_clusters])
epi$epithelial_is_contaminant <- is_contaminant_label(epi$epithelial_level2_final)
epi$epithelial_keep <- !epi$epithelial_is_contaminant

if (any(is.na(epi$epithelial_level2_final))) {
  stop("Some cells did not receive epithelial_level2_final labels.")
}

message("Contaminant clusters labeled: ",
  paste(unique(epi$epithelial_level2_final[epi$epithelial_is_contaminant]), collapse = ", "))
message("Epithelial keep: ", sum(epi$epithelial_keep), " / ", ncol(epi),
  " (contaminant cells retained with label: ", sum(!epi$epithelial_keep), ")")

if ("epithelial_level2_proposed" %in% colnames(epi@meta.data)) {
  epi$epithelial_level2_proposed <- as.character(epi$epithelial_level2_proposed)
} else if (file.exists(proposed_file)) {
  proposed <- fread(proposed_file)
  prop_map <- setNames(proposed$proposed_level2, as.character(proposed$epithelial_clusters))
  epi$epithelial_level2_proposed <- unname(prop_map[cell_clusters])
}

annotated_meta <- as.data.table(epi@meta.data, keep.rownames = "cell_barcode")
write_tsv(annotated_meta, file.path(out_dir, paste0(prefix, "_cell_metadata_with_final_annotation.tsv.gz")))
write_tsv(
  annotated_meta[, .N, by = .(epithelial_level2_final)][order(-N)],
  file.path(out_dir, paste0(prefix, "_level2_final_counts.tsv"))
)
write_tsv(
  annotated_meta[, .N, by = .(condition, epithelial_level2_final)][order(condition, epithelial_level2_final)],
  file.path(out_dir, paste0(prefix, "_level2_final_by_condition.tsv"))
)
write_tsv(
  annotated_meta[, .N, by = .(epithelial_level2_final, epithelial_is_contaminant, epithelial_keep)][order(epithelial_is_contaminant, -N)],
  file.path(out_dir, paste0(prefix, "_level2_final_with_contaminant_flags.tsv"))
)
write_tsv(
  annotated_meta[epithelial_keep == TRUE, .N, by = .(epithelial_level2_final)][order(-N)],
  file.path(out_dir, paste0(prefix, "_level2_final_counts_epithelial_keep.tsv"))
)

if ("epithelial_level2_proposed" %in% colnames(annotated_meta)) {
  diff_cols <- c("epithelial_clusters", "proposed_level2", "final_level2", "proposed_level3", "final_level3")
  if ("note" %in% colnames(final)) {
    diff_cols <- c(diff_cols, "note")
  }
  diff_table <- final[, ..diff_cols]
  diff_table[, changed_level2 := proposed_level2 != final_level2]
  write_tsv(
    diff_table[order(as.integer(epithelial_clusters))],
    file.path(out_dir, paste0(prefix, "_level2_proposed_vs_final.tsv"))
  )
  message("Clusters with changed level2: ",
    paste(diff_table[changed_level2 == TRUE, epithelial_clusters], collapse = ", "))
}

if ("umap" %in% names(epi@reductions)) {
  save_plot(
    DimPlot(epi, reduction = "umap", group.by = "epithelial_level2_final", label = TRUE, pt.size = 0.05) +
      ggtitle("Epithelial final level2 annotation"),
    file.path(out_dir, paste0(prefix, "_umap_by_level2_final.png")),
    9,
    7
  )
  save_plot(
    DimPlot(epi, reduction = "umap", group.by = "epithelial_level3_final", label = TRUE, pt.size = 0.05) +
      ggtitle("Epithelial final level3 annotation"),
    file.path(out_dir, paste0(prefix, "_umap_by_level3_final.png")),
    9,
    7
  )
  save_plot(
    DimPlot(epi, reduction = "umap", group.by = "epithelial_is_contaminant", pt.size = 0.05) +
      ggtitle("Contaminant clusters (TRUE = non-epithelial label)") +
      scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")),
    file.path(out_dir, paste0(prefix, "_umap_contaminant_flag.png")),
    9,
    7
  )
  epi$annotation_display <- ifelse(
    epi$epithelial_is_contaminant,
    as.character(epi$epithelial_level2_final),
    as.character(epi$epithelial_level3_final)
  )
  save_plot(
    DimPlot(epi, reduction = "umap", group.by = "annotation_display", label = TRUE, pt.size = 0.05, repel = TRUE) +
      ggtitle("Final annotation (epithelial level3 + contaminant labels)"),
    file.path(out_dir, paste0(prefix, "_umap_by_annotation_display.png")),
    10,
    7
  )

  epi_main <- subset(epi, subset = epithelial_keep == TRUE)
  save_plot(
    DimPlot(epi_main, reduction = "umap", group.by = "epithelial_level2_final", label = TRUE, pt.size = 0.05, repel = TRUE) +
      ggtitle("Epithelial level2 (epithelial_keep = TRUE)"),
    file.path(out_dir, paste0(prefix, "_umap_by_level2_epithelial_keep.png")),
    9,
    7
  )
  save_plot(
    DimPlot(epi_main, reduction = "umap", group.by = "epithelial_level3_final", label = TRUE, pt.size = 0.05, repel = TRUE) +
      ggtitle("Epithelial level3 (epithelial_keep = TRUE)"),
    file.path(out_dir, paste0(prefix, "_umap_by_level3_epithelial_keep.png")),
    9,
    7
  )
}

panel_map <- panel_to_table_simple(marker_panels)
plot_genes <- unique(panel_map[gene %in% rownames(epi), gene])
if (length(plot_genes) > 0) {
  save_plot(
    DotPlot(epi, features = plot_genes, group.by = "epithelial_level2_final") +
      RotatedAxis() +
      ggtitle("Marker panel by final level2 annotation"),
    file.path(out_dir, paste0(prefix, "_dotplot_marker_panel_by_level2_final.png")),
    max(10, length(plot_genes) * 0.28),
    max(5, length(unique(epi$epithelial_level2_final)) * 0.55)
  )
}

epi_to_save <- strip_expression_layers(epi)
qs::qsave(epi_to_save, file.path(out_dir, paste0(prefix, "_seurat_with_final_annotation.qs")))
saveRDS(epi_to_save, file.path(out_dir, paste0(prefix, "_seurat_with_final_annotation.rds")))

epi_main_save <- subset(epi_to_save, subset = epithelial_keep == TRUE)
if (ncol(epi_main_save) != ncol(epi_main_save[["RNA"]])) {
  counts <- SeuratObject::LayerData(epi_main_save, layer = "counts")
  cells <- rownames(epi_main_save@meta.data)
  counts <- counts[, cells, drop = FALSE]
  meta <- epi_main_save@meta.data
  reduc_names <- names(epi_main_save@reductions)
  reducs <- lapply(reduc_names, function(red) {
    obj <- epi_main_save@reductions[[red]]
    emb <- obj@cell.embeddings[cells, , drop = FALSE]
    SeuratObject::CreateDimReducObject(embeddings = emb, key = obj@key, assay = obj@assay.used)
  })
  names(reducs) <- reduc_names
  epi_main_save <- CreateSeuratObject(counts = counts, meta.data = meta)
  for (red in reduc_names) {
    epi_main_save[[red]] <- reducs[[red]]
  }
}
qs::qsave(epi_main_save, file.path(out_dir, paste0(prefix, "_seurat_epithelial_keep.qs")))
saveRDS(epi_main_save, file.path(out_dir, paste0(prefix, "_seurat_epithelial_keep.rds")))
message("Saved epithelial_keep subset: ", ncol(epi_main_save), " cells")

writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0(prefix, "_final_annotation_sessionInfo.txt")))

message("Finished applying final epithelial annotation.")
message("Output: ", normalizePath(out_dir))
