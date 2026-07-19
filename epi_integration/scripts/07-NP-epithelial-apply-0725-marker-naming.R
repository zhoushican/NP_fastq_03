library(Seurat)
library(ggplot2)

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_file <- if (length(file_arg)) {
  sub("^--file=", "", file_arg[[1]])
} else {
  "scripts/07-NP-epithelial-apply-0725-marker-naming.R"
}
script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
module_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
project_dir <- normalizePath(file.path(module_dir, ".."), mustWork = TRUE)

integration_root <- Sys.getenv(
  "NP_EPI_INT_ROOT",
  file.path(project_dir, "results/epi_integration/NP_epithelial_integrated")
)
review_dir <- file.path(integration_root, "harmony/marker_review")
review_object <- file.path(review_dir, "seurat_object_with_review_clusters.qs")
marker_file <- file.path(project_dir, "epi_annotation/data/NP_epithelial_markers_0725.tsv")
out_dir <- file.path(integration_root, "harmony/marker_naming_0725")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(review_object)) {
  stop("Missing review object: ", review_object,
    ". Run scripts/06-NP-epithelial-review-unknown-clusters.R first."
  )
}
if (!file.exists(marker_file)) {
  stop("Missing marker file: ", marker_file)
}

write_tsv <- function(x, path) {
  write.table(as.data.frame(x), file = path, sep = "\t", quote = FALSE, row.names = FALSE)
  message("Wrote: ", path)
}

save_plot <- function(plot, path, width, height) {
  ggsave(path, plot = plot, width = width, height = height, units = "in", dpi = 300, bg = "white")
  message("Wrote: ", path)
}

strip_expression_layers <- function(object, assay = "RNA") {
  if ("scale.data" %in% Layers(object[[assay]])) {
    object[[assay]]@layers$scale.data <- NULL
  }
  object
}

collapse_current_label <- function(x) {
  y <- as.character(x)
  y[y %in% c("Secretory_Club", "Goblet")] <- "Secretory"
  y[y %in% c("Glandular_serous", "Glandular")] <- "Glandular"
  y[y %in% c("Squamous_metaplastic", "Suprabasal")] <- "Suprabasal"
  y[y %in% c("Cycling_epithelial", "Cycling_Basal")] <- "Cycling_Basal"
  y[y %in% c("Brush_Tuft")] <- "Brush_Tuft"
  y[y %in% c("Ionocyte")] <- "Ionocyte"
  y[y %in% c("Basal", "Ciliated")] <- y[y %in% c("Basal", "Ciliated")]
  y[is.na(y) | y == "Unknown"] <- "Epithelial_unresolved"
  y
}

message("Reading: ", review_object)
seu <- qs::qread(review_object)
DefaultAssay(seu) <- "RNA"

if (!"epithelial_harmony_clusters" %in% colnames(seu@meta.data)) {
  stop("epithelial_harmony_clusters not found. Run script 06 with default settings first.")
}
if (!"data" %in% Layers(seu[["RNA"]])) {
  seu <- NormalizeData(seu)
}

marker_panel <- read.delim(marker_file, stringsAsFactors = FALSE, check.names = FALSE)
marker_panel$gene <- toupper(marker_panel$gene)

## These cluster-level decisions come from the user's 0725 marker-code scheme:
## main epithelial labels are Basal, Suprabasal, Secretory, Glandular, Ciliated;
## immune/stromal/endothelial/mast/plasma-like clusters are flagged instead of
## being forced into epithelial subtypes.
cluster_decisions <- data.frame(
  epithelial_harmony_clusters = as.character(c(
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10,
    11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21
  )),
  epithelial_subtype_0725 = c(
    "Secretory",
    "Suprabasal",
    "Epithelial_unresolved",
    "Basal",
    "Glandular",
    "Ciliated",
    "Suspect_Immune_T_NK",
    "Glandular",
    "Suprabasal",
    "Cycling_Basal",
    "Basal",
    "Suspect_Fibroblast_Stromal",
    "Suspect_Mast",
    "Secretory",
    "Suspect_B_Plasma",
    "Suspect_Immune_myeloid",
    "Ciliated",
    "Suspect_Endothelial",
    "Glandular",
    "Brush_Tuft",
    "Ionocyte",
    "Ciliated"
  ),
  review_basis_0725 = c(
    "SCGB1A1/TSPAN8/MUC5AC/MUC1/S100P/PSCA secretory program",
    "SERPINB4/KRT19/MGST1 historical suprabasal scheme; squamous-metaplastic collapsed to Suprabasal",
    "weak epithelial support; GABRP/HS3ST1/CYP2B6/ADH1C/NOS2 requires manual review",
    "KRT5/TP63/DLK2/KRT15 basal program",
    "LTF/LYZ/PIP/AZGP1 glandular program",
    "FOXJ1/PIFO/TPPP3/RSPH1 ciliated program",
    "PTPRC/CD3D/TRBC2/CCL5 immune T/NK-like contamination",
    "PIP/AZGP1/BPIFB1/S100A1 glandular program",
    "SERPINB4 with KRT15/S100A2, closer to suprabasal/basal interface; assigned Suprabasal for 0725 scheme",
    "MKI67/TOP2A/UBE2C with basal context; kept as Cycling_Basal state",
    "KRT14/KRT5 basal program",
    "COL1A2/COL3A1/SPARC/PDGFRB stromal-like contamination",
    "TPSB2/TPSAB1/CPA3/MS4A2 mast-like contamination",
    "SCGB3A1/MUC1/S100P/PSCA secretory support",
    "JCHAIN/MZB1/IGHG/CD79A plasma/B-like contamination",
    "IL1B/AIF1/TYROBP/FCER1G myeloid-like contamination",
    "DNAH5/DNAH11/FOXJ1/PIFO ciliated program",
    "PECAM1/CLDN5/EMCN endothelial-like contamination",
    "LTF/PIP/AZGP1/MUC7 glandular support",
    "POU2F3/LRMP/RGS13/TRPM5 brush/tuft program",
    "FOXI1/ASCL3/CFTR ionocyte program",
    "ciliated majority; minor Unknown not relabeled separately"
  ),
  stringsAsFactors = FALSE
)

cluster_decisions$epithelial_parent_0725 <- cluster_decisions$epithelial_subtype_0725
cluster_decisions$epithelial_parent_0725[
  cluster_decisions$epithelial_subtype_0725 %in% c("Ionocyte", "Brush_Tuft")
] <- "Rare_epithelial"
cluster_decisions$epithelial_parent_0725[
  cluster_decisions$epithelial_subtype_0725 == "Cycling_Basal"
] <- "Basal"
cluster_decisions$epithelial_parent_0725[
  grepl("^Suspect_", cluster_decisions$epithelial_subtype_0725)
] <- "Suspect_non_epithelial"
cluster_decisions$epithelial_parent_0725[
  cluster_decisions$epithelial_subtype_0725 == "Epithelial_unresolved"
] <- "Epithelial_unresolved"

write_tsv(cluster_decisions, file.path(out_dir, "cluster_label_decisions_0725.tsv"))

current_collapsed <- collapse_current_label(seu$epithelial_subtype)
cluster_label_map <- setNames(
  cluster_decisions$epithelial_subtype_0725,
  cluster_decisions$epithelial_harmony_clusters
)
parent_label_map <- setNames(
  cluster_decisions$epithelial_parent_0725,
  cluster_decisions$epithelial_harmony_clusters
)
reason_map <- setNames(
  cluster_decisions$review_basis_0725,
  cluster_decisions$epithelial_harmony_clusters
)

cluster_ids <- as.character(seu$epithelial_harmony_clusters)
seu$epithelial_subtype_0725 <- unname(cluster_label_map[cluster_ids])
missing_label <- is.na(seu$epithelial_subtype_0725)
seu$epithelial_subtype_0725[missing_label] <- current_collapsed[missing_label]

seu$epithelial_parent_0725 <- unname(parent_label_map[cluster_ids])
missing_parent <- is.na(seu$epithelial_parent_0725)
seu$epithelial_parent_0725[missing_parent] <- current_collapsed[missing_parent]

seu$epithelial_review_basis_0725 <- unname(reason_map[cluster_ids])
seu$epithelial_keep_0725 <- !seu$epithelial_parent_0725 %in% c(
  "Suspect_non_epithelial",
  "Epithelial_unresolved"
)
seu$epithelial_keep_main5_0725 <- seu$epithelial_parent_0725 %in% c(
  "Basal", "Suprabasal", "Secretory", "Glandular", "Ciliated"
)

subtype_levels <- c(
  "Basal", "Suprabasal", "Secretory", "Glandular", "Ciliated",
  "Cycling_Basal", "Ionocyte", "Brush_Tuft", "Epithelial_unresolved",
  "Suspect_Immune_T_NK", "Suspect_Immune_myeloid", "Suspect_B_Plasma",
  "Suspect_Mast", "Suspect_Fibroblast_Stromal", "Suspect_Endothelial"
)
seu$epithelial_subtype_0725 <- factor(
  as.character(seu$epithelial_subtype_0725),
  levels = subtype_levels[subtype_levels %in% unique(seu$epithelial_subtype_0725)]
)
parent_levels <- c(
  "Basal", "Suprabasal", "Secretory", "Glandular", "Ciliated",
  "Rare_epithelial", "Epithelial_unresolved", "Suspect_non_epithelial"
)
seu$epithelial_parent_0725 <- factor(
  as.character(seu$epithelial_parent_0725),
  levels = parent_levels[parent_levels %in% unique(seu$epithelial_parent_0725)]
)

meta <- seu@meta.data
label_summary <- as.data.frame(table(
  epithelial_subtype_0725 = meta$epithelial_subtype_0725,
  epithelial_parent_0725 = meta$epithelial_parent_0725,
  condition = meta$condition
))
label_summary <- label_summary[label_summary$Freq > 0, ]
write_tsv(label_summary, file.path(out_dir, "label_summary_by_condition_0725.tsv"))

sample_summary <- as.data.frame(table(
  epithelial_subtype_0725 = meta$epithelial_subtype_0725,
  sample_id = meta$sample_id
))
sample_summary <- sample_summary[sample_summary$Freq > 0, ]
write_tsv(sample_summary, file.path(out_dir, "label_summary_by_sample_0725.tsv"))

cluster_summary <- as.data.frame(table(
  epithelial_harmony_clusters = meta$epithelial_harmony_clusters,
  epithelial_subtype_0725 = meta$epithelial_subtype_0725,
  epithelial_parent_0725 = meta$epithelial_parent_0725
))
cluster_summary <- cluster_summary[cluster_summary$Freq > 0, ]
write_tsv(cluster_summary, file.path(out_dir, "label_summary_by_harmony_cluster_0725.tsv"))

p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_subtype_0725", label = TRUE, repel = TRUE, pt.size = 0.05)
save_plot(p, file.path(out_dir, "umap_epithelial_subtype_0725.png"), 9, 7)

p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_subtype_0725", label = FALSE, pt.size = 0.05)
save_plot(p, file.path(out_dir, "umap_epithelial_subtype_0725_no_label.png"), 9, 7)

p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_parent_0725", label = TRUE, repel = TRUE, pt.size = 0.05)
save_plot(p, file.path(out_dir, "umap_epithelial_parent_0725.png"), 8, 6)

p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_parent_0725", label = FALSE, pt.size = 0.05)
save_plot(p, file.path(out_dir, "umap_epithelial_parent_0725_no_label.png"), 8, 6)

p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_keep_0725", pt.size = 0.05) +
  scale_color_manual(values = c("FALSE" = "#d73027", "TRUE" = "grey70"))
save_plot(p, file.path(out_dir, "umap_epithelial_keep_0725.png"), 8, 6)

epithelial_marker_genes <- unique(marker_panel$gene[marker_panel$usage != "contaminant"])
marker_genes <- epithelial_marker_genes[epithelial_marker_genes %in% rownames(seu)]
if (length(marker_genes)) {
  p <- DotPlot(seu, features = marker_genes, group.by = "epithelial_subtype_0725") +
    RotatedAxis()
  save_plot(
    p,
    file.path(out_dir, "dotplot_0725_epithelial_markers_by_subtype.png"),
    max(12, length(marker_genes) * 0.24),
    max(6, length(unique(seu$epithelial_subtype_0725)) * 0.45)
  )
}

all_marker_genes <- unique(marker_panel$gene)
all_marker_genes <- all_marker_genes[all_marker_genes %in% rownames(seu)]
if (length(all_marker_genes)) {
  p <- DotPlot(seu, features = all_marker_genes, group.by = "epithelial_subtype_0725") +
    RotatedAxis()
  save_plot(
    p,
    file.path(out_dir, "dotplot_0725_all_markers_and_contaminants.png"),
    max(14, length(all_marker_genes) * 0.20),
    max(6, length(unique(seu$epithelial_subtype_0725)) * 0.45)
  )
}

meta_out <- seu@meta.data
factor_cols <- vapply(meta_out, is.factor, FUN.VALUE = logical(1))
if (any(factor_cols)) {
  meta_out[factor_cols] <- lapply(meta_out[factor_cols], as.character)
}
meta_out$cell_barcode <- rownames(meta_out)
meta_out <- meta_out[, c("cell_barcode", setdiff(colnames(meta_out), "cell_barcode"))]
write.table(
  meta_out,
  file = gzfile(file.path(out_dir, "cell_metadata_0725_marker_named.tsv.gz")),
  sep = "\t", quote = FALSE, row.names = FALSE
)
message("Wrote: ", file.path(out_dir, "cell_metadata_0725_marker_named.tsv.gz"))

seu_to_save <- strip_expression_layers(seu)
qs::qsave(seu_to_save, file.path(out_dir, "seurat_object_0725_marker_named.qs"))
saveRDS(seu_to_save, file.path(out_dir, "seurat_object_0725_marker_named.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("Done. 0725 marker-adjusted outputs under: ", normalizePath(out_dir, mustWork = FALSE))
