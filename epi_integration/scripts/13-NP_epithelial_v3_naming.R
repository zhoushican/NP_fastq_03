## DEPRECATED: use NP_fastq course scripts (13-15 / 11-13) + run_course_consistent_82409_v3_ccreg.sh
setwd("scripts")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(data.table)
})
source("../../03-integration/R/integration_helpers.R")
source("../R/snapseed_annotate.R")
source("../R/epithelial_io.R")

## v3 stage J-M: name integrated epithelial clusters via markers -> epithelial_subtype_final
## (Level3) + epithelial_parent_final (Level2); detect contamination clusters -> Exclude;
## write full object + clean object + annotation table + UMAPs.

clustered_qs <- "../../results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clustered.qs"
markers_file <- "../../epi_annotation/data/NP_epithelial_markers.tsv"  # ponytail: shared marker sheet
out_dir <- "../../results/epi_integration/course_consistent_82409_v3/harmony"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## Level3 -> Level2 parent map
parent_map <- c(
  Basal = "Basal", Inflammatory_Epithelial = "Basal",
  Suprabasal = "Suprabasal", Squamous_metaplastic = "Suprabasal",
  Secretory_Club = "Secretory", Goblet = "Secretory",
  Glandular = "Glandular", Ciliated = "Ciliated",
  Cycling_Basal = "Cycling_Basal", Ionocyte = "Ionocyte", Brush_Tuft = "Tuft"
)

## contamination panels (per-cluster exclusion), reasons mirror v3 spec
cont_panels <- list(
  T_NK = c("CD3D", "CD3E", "TRBC2", "CCL5", "IL7R", "NKG7", "PTPRC"),
  Myeloid = c("CD68", "C1QA", "C1QB", "AIF1", "LST1", "FCGR3A", "ITGAM"),
  Mast = c("TPSAB1", "TPSB2", "CPA3", "MS4A2"),
  Plasma = c("MZB1", "JCHAIN", "IGHG1", "DERL3", "TNFRSF17"),
  Fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "PDGFRB"),
  Endothelial = c("PECAM1", "VWF", "CLDN5", "EGFL7", "RAMP2")
)
epi_core <- c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT13", "KRT17",
  "SCGB1A1", "MUC5B", "FOXJ1", "TPPP3", "SERPINB3", "LTF", "TP63")
cont_thresh <- 0.30

stopifnot(file.exists(clustered_qs), file.exists(markers_file))
message("Loading clustered epithelial object: ", clustered_qs)
epi <- qs::qread(clustered_qs)
DefaultAssay(epi) <- "RNA"
if (inherits(epi[["RNA"]], "Assay5")) epi[["RNA"]] <- JoinLayers(epi[["RNA"]])
if (!"data" %in% Layers(epi[["RNA"]])) epi <- NormalizeData(epi, verbose = FALSE)
Idents(epi) <- "epithelial_clusters"
clusters <- levels(factor(epi$epithelial_clusters))
message("clusters: ", length(clusters))

## ponytail: snapseed helper hardcodes seurat_clusters
epi$seurat_clusters <- epi$epithelial_clusters

## --- marker-based subtype prediction per cluster (snapseed roc/expr) ---
markers <- read_epithelial_markers(markers_file)
sn <- apply_epithelial_snapseed(epi, markers, score_cutoff = 0)  # keep all; contamination handled separately
subtype_pred <- setNames(as.character(sn$snapseed_out$class), as.character(sn$snapseed_out$cluster))
message("snapseed subtype per cluster:")
print(subtype_pred)

## --- per-cluster detection fractions for epithelial vs contamination ---
cm <- GetAssayData(epi, assay = "RNA", layer = "counts")
det <- function(genes) {
  g <- intersect(genes, rownames(cm))
  if (!length(g)) return(rep(0, ncol(cm)))
  Matrix::colMeans(cm[g, , drop = FALSE] > 0)
}
cell_det <- data.table(cluster = as.character(epi$epithelial_clusters), epi = det(epi_core))
for (nm in names(cont_panels)) cell_det[[nm]] <- det(cont_panels[[nm]])
rm(cm); gc()
clus_det <- cell_det[, lapply(.SD, mean), by = cluster]
setkey(clus_det, cluster)

## decide exclude per cluster: max contamination fraction > epithelial fraction and > threshold
cont_names <- names(cont_panels)
clus_det[, cont_max := do.call(pmax, .SD), .SDcols = cont_names]
clus_det[, cont_which := cont_names[max.col(as.matrix(.SD), ties.method = "first")], .SDcols = cont_names]
clus_det[, is_exclude := (cont_max > epi) & (cont_max >= cont_thresh)]
message("cluster contamination table:")
print(clus_det[, .(cluster, epi = round(epi, 2), cont_max = round(cont_max, 2), cont_which, is_exclude)])

## --- assemble per-cluster final labels ---
clus_tbl <- data.table(cluster = clusters)
clus_tbl[, subtype_pred := subtype_pred[cluster]]
clus_tbl <- merge(clus_tbl, clus_det[, .(cluster, cont_which, is_exclude)], by = "cluster", all.x = TRUE)
clus_tbl[, epithelial_subtype_final := ifelse(is_exclude, "Exclude", subtype_pred)]
clus_tbl[, epithelial_parent_final := ifelse(is_exclude, "Exclude",
  parent_map[epithelial_subtype_final])]
clus_tbl[is_exclude == TRUE, exclude_reason := cont_which]
clus_tbl[is_exclude != TRUE, exclude_reason := NA_character_]
fwrite(clus_tbl, file.path(out_dir, "annotation_integrated_epithelial.tsv"), sep = "\t")
message("cluster -> final label:")
print(clus_tbl)

## --- map to cells ---
cl <- as.character(epi$epithelial_clusters)
setkey(clus_tbl, cluster)
epi$epithelial_subtype_final <- clus_tbl[cl, on = "cluster"]$epithelial_subtype_final
epi$epithelial_parent_final <- clus_tbl[cl, on = "cluster"]$epithelial_parent_final
epi$exclude_reason <- clus_tbl[cl, on = "cluster"]$exclude_reason
epi$is_epithelial_clean <- epi$epithelial_subtype_final != "Exclude"

message("=== epithelial_subtype_final (all candidates) ===")
print(sort(table(epi$epithelial_subtype_final), decreasing = TRUE))
message("=== is_epithelial_clean ===")
print(table(epi$is_epithelial_clean))
message("=== exclude_reason ===")
print(sort(table(epi$exclude_reason), decreasing = TRUE))

## --- UMAPs (full candidates) ---
save_plot(DimPlot(epi, reduction = "umap", group.by = "epithelial_subtype_final", label = TRUE, pt.size = 0.1) +
  ggtitle("epithelial_subtype_final (candidates)"),
  file.path(out_dir, "umap_epithelial_subtype_final.png"), 10, 7)
save_plot(DimPlot(epi, reduction = "umap", group.by = "epithelial_parent_final", label = TRUE, pt.size = 0.1) +
  ggtitle("epithelial_parent_final (candidates)"),
  file.path(out_dir, "umap_epithelial_parent_final.png"), 10, 7)

## --- save full object + count tables ---
qs::qsave(epi, file.path(out_dir, "seurat_object.qs"))
meta_dt <- as.data.table(epi@meta.data, keep.rownames = "barcode")
fwrite(meta_dt, file.path(out_dir, "cell_metadata.tsv.gz"), sep = "\t")
fwrite(meta_dt[, .N, by = .(epithelial_parent_final, epithelial_subtype_final)][order(-N)],
  file.path(out_dir, "subtype_counts_full.tsv"), sep = "\t")

## --- clean object ---
clean_cells <- colnames(epi)[epi$is_epithelial_clean]
epi_clean <- subset(epi, cells = clean_cells)
epi_clean$epithelial_subtype_final <- droplevels(factor(epi_clean$epithelial_subtype_final))
epi_clean$epithelial_parent_final <- droplevels(factor(epi_clean$epithelial_parent_final))
save_plot(DimPlot(epi_clean, reduction = "umap", group.by = "epithelial_subtype_final", label = TRUE, pt.size = 0.1) +
  ggtitle("epithelial_subtype_clean"),
  file.path(out_dir, "umap_epithelial_subtype_clean.png"), 10, 7)
save_plot(DimPlot(epi_clean, reduction = "umap", group.by = "epithelial_parent_final", label = TRUE, pt.size = 0.1) +
  ggtitle("epithelial_parent_clean"),
  file.path(out_dir, "umap_epithelial_parent_clean.png"), 10, 7)
qs::qsave(epi_clean, file.path(out_dir, "seurat_object_clean.qs"))

clean_dt <- as.data.table(epi_clean@meta.data, keep.rownames = "barcode")
fwrite(clean_dt[, .N, by = .(epithelial_parent_final, epithelial_subtype_final)][order(-N)],
  file.path(out_dir, "subtype_counts_clean.tsv"), sep = "\t")
fwrite(data.table(
  n_candidates = ncol(epi), n_clean = ncol(epi_clean),
  n_excluded = ncol(epi) - ncol(epi_clean),
  n_clusters = length(clusters)),
  file.path(out_dir, "final_object_summary.tsv"), sep = "\t")

message("Stage J-M done. candidates=", ncol(epi), " clean=", ncol(epi_clean),
  " excluded=", ncol(epi) - ncol(epi_clean))
message("Output: ", normalizePath(out_dir))
