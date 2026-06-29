setwd("scripts")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(data.table)
  library(dplyr)
})

source("../R/integration_helpers.R")

input_file <- "../../results/annotation/harmony_epithelial/np_harmony_epithelial_seurat.qs"
proposed_file <- "../../results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_cluster_annotation_proposed.tsv"
out_dir <- "../../results/annotation/harmony_epithelial/cluster_annotation"
review_dir <- file.path(out_dir, "review")
final_template_file <- file.path(out_dir, "np_harmony_epithelial_cluster_annotation_final.tsv")
prefix <- "np_harmony_epithelial"

review_clusters <- c("0", "1", "9", "10", "11", "14", "18", "19")

marker_panels <- list(
  Basal = c("KRT5", "KRT14", "TP63", "KRT15", "S100A2"),
  Suprabasal = c("KRT4", "KRT13", "KRT17", "SERPINB3", "SERPINB4", "KRT6A", "KRT16", "KLF5"),
  Squamous_Differentiated = c("IVL", "SPRR1A", "SPRR1B", "SPRR2A", "SPRR3", "TGM1"),
  Secretory_Club = c("SCGB1A1", "SCGB3A1", "TSPAN8", "SPDEF"),
  Secretory_Goblet = c("MUC5AC", "MUC5B", "TFF3", "FCGBP", "AGR2", "CST1"),
  Glandular_Serous = c("LTF", "LYZ", "STATH", "ZG16B", "MUC7", "BPIFB1"),
  Ciliated = c("FOXJ1", "TPPP3", "PIFO", "CAPS", "C20orf85", "C9orf24"),
  Ionocyte = c("FOXI1", "CFTR", "ASCL3"),
  Tuft = c("POU2F3", "DCLK1", "RGS13", "LRMP", "TRPM5"),
  Proliferating = c("MKI67", "TOP2A", "UBE2C", "CDC20", "STMN1")
)

cont_panels <- contamination_panels()

review_features <- c(
  "SERPINB3", "KRT17", "KLF5", "AGR2", "TFF3", "BPIFB1", "LYZ",
  "FOXJ1", "CAPS", "MKI67", "KRT5", "MUC5AC", "SCGB1A1",
  "PTPRC", "CD3D", "PECAM1", "COL1A2", "TPSAB1"
)

suggest_final_level2 <- function(cluster_id, proposed_level2, contamination_flag = FALSE, proposed_contamination = NA_character_) {
  if (isTRUE(contamination_flag) && !is.na(proposed_contamination) && proposed_contamination != "") {
    return(proposed_contamination)
  }
  if (cluster_id %in% c("0", "1")) {
    return("Suprabasal")
  }
  if (cluster_id == "16") {
    return("Cycling")
  }
  if (cluster_id == "14") {
    return("Secretory")
  }
  if (cluster_id == "19") {
    return("Secretory")
  }
  proposed_level2
}

suggest_final_level3 <- function(cluster_id, proposed_level3, final_level2, contamination_flag = FALSE, proposed_contamination = NA_character_) {
  if (isTRUE(contamination_flag) && !is.na(proposed_contamination) && proposed_contamination != "") {
    return(proposed_contamination)
  }
  if (cluster_id %in% c("0", "1")) {
    return("Squamous_metaplastic")
  }
  if (cluster_id == "16") {
    return("Cycling_Basal")
  }
  if (cluster_id == "14") {
    return("Goblet")
  }
  if (cluster_id == "19") {
    return("Club")
  }
  proposed_level3
}

suggest_note <- function(cluster_id, contamination_flag = FALSE, top_contamination_panel = NA_character_, top_contamination_pct = NA_real_) {
  if (isTRUE(contamination_flag)) {
    return(paste0(
      "Contaminant cluster; ", top_contamination_panel,
      " marker pct=", round(top_contamination_pct * 100, 1), "%"
    ))
  }
  notes <- c(
    "0" = "Large Suprabasal cluster; SERPINB3/KRT17/KLF5; NP-enriched; level3 Squamous_metaplastic",
    "1" = "Large Suprabasal cluster; mixed AGR2/CST1; NP-enriched; level3 Squamous_metaplastic",
    "14" = "Override proposed Suprabasal to Secretory/Goblet; AGR2/TFF3/CST1 strong",
    "19" = "Small Club cluster; SCGB1A1-led; CAPS may indicate transition"
  )
  if (cluster_id %in% names(notes)) {
    return(unname(notes[[cluster_id]]))
  }
  ""
}

dir.create(review_dir, showWarnings = FALSE, recursive = TRUE)

message("Loading: ", input_file)
stopifnot(file.exists(input_file))
stopifnot(file.exists(proposed_file))

epi <- qs::qread(input_file)
DefaultAssay(epi) <- "RNA"

if (!"data" %in% Layers(epi[["RNA"]])) {
  epi <- NormalizeData(epi, verbose = FALSE)
}

proposed <- fread(proposed_file)
cluster_levels <- sort(as.integer(as.character(proposed$epithelial_clusters)))
epi$epithelial_clusters <- factor(as.character(epi$epithelial_clusters), levels = as.character(cluster_levels))
Idents(epi) <- "epithelial_clusters"

meta_dt <- as.data.table(epi@meta.data, keep.rownames = "cell_barcode")

composition <- meta_dt[
  epithelial_clusters %in% review_clusters,
  .N,
  by = .(epithelial_clusters, condition, sample_id)
]
composition[, frac_in_cluster := N / sum(N), by = epithelial_clusters]
write_tsv(
  composition[order(as.integer(as.character(epithelial_clusters)), -N)],
  file.path(review_dir, paste0(prefix, "_review_cluster_composition.tsv"))
)

if ("umap" %in% names(epi@reductions)) {
  epi$review_highlight <- ifelse(
    as.character(epi$epithelial_clusters) %in% review_clusters,
    paste0("cluster_", as.character(epi$epithelial_clusters)),
    "other"
  )
  save_plot(
    DimPlot(epi, reduction = "umap", group.by = "epithelial_clusters", label = TRUE, pt.size = 0.05) +
      ggtitle("All epithelial clusters"),
    file.path(review_dir, paste0(prefix, "_umap_all_clusters.png")),
    9,
    7
  )
  save_plot(
    DimPlot(
      epi,
      reduction = "umap",
      group.by = "review_highlight",
      pt.size = 0.05,
      cols = c(
        cluster_0 = "#E41A1C",
        cluster_1 = "#377EB8",
        cluster_9 = "#984EA3",
        cluster_10 = "#FF7F00",
        cluster_11 = "#A65628",
        cluster_14 = "#4DAF4A",
        cluster_18 = "#F781BF",
        cluster_19 = "#999999",
        other = "grey85"
      )
    ) + ggtitle("Review clusters highlighted"),
    file.path(review_dir, paste0(prefix, "_umap_review_highlight.png")),
    9,
    7
  )
}

review_genes <- present_genes(epi, review_features)
if (length(review_genes) > 0 && "umap" %in% names(epi@reductions)) {
  save_plot(
    FeaturePlot(epi, features = review_genes, reduction = "umap", ncol = 4, pt.size = 0.05),
    file.path(review_dir, paste0(prefix, "_featureplot_review_markers.png")),
    16,
    max(5, ceiling(length(review_genes) / 4) * 3.2)
  )
}

panel_genes <- present_genes(epi, unique(unlist(c(marker_panels, cont_panels))))
if (length(panel_genes) > 0) {
  save_plot(
    DotPlot(epi, features = panel_genes, group.by = "epithelial_clusters") +
      RotatedAxis() +
      ggtitle("Epithelial + contamination markers by cluster"),
    file.path(review_dir, paste0(prefix, "_dotplot_all_clusters.png")),
    max(12, length(panel_genes) * 0.28),
    max(6, length(cluster_levels) * 0.28)
  )

  cont_genes <- present_genes(epi, unique(unlist(cont_panels)))
  if (length(cont_genes) > 0) {
    save_plot(
      DotPlot(epi, features = cont_genes, group.by = "epithelial_clusters") +
        RotatedAxis() +
        ggtitle("Contamination markers by cluster"),
      file.path(review_dir, paste0(prefix, "_dotplot_contamination_clusters.png")),
      max(10, length(cont_genes) * 0.28),
      max(6, length(cluster_levels) * 0.28)
    )
  }

  epi_review <- subset(epi, subset = epithelial_clusters %in% review_clusters)
  if (ncol(epi_review) > 0) {
    save_plot(
      DotPlot(epi_review, features = panel_genes, group.by = "epithelial_clusters") +
        RotatedAxis() +
        ggtitle("Marker panel: review clusters"),
      file.path(review_dir, paste0(prefix, "_dotplot_review_clusters.png")),
      max(12, length(panel_genes) * 0.28),
      max(5, length(review_clusters) * 0.55)
    )
  }
}

message("Running FindAllMarkers for review clusters...")
Idents(epi) <- "epithelial_clusters"
markers <- FindAllMarkers(epi, only.pos = TRUE, verbose = FALSE)
if (nrow(markers) > 0) {
  markers$pct_diff <- markers$pct.1 - markers$pct.2
  p_adj_col <- intersect(c("p_val_adj", "pval_adj"), colnames(markers))[1]
  markers$rank_metric <- markers$pct_diff * -log10(markers[[p_adj_col]] + 1e-300)
  top_markers <- markers[as.character(markers$cluster) %in% review_clusters, ]
  top_markers <- top_markers[order(top_markers$cluster, -top_markers$rank_metric), ]
  top_markers <- do.call(rbind, lapply(split(top_markers, top_markers$cluster), function(df) head(df, 10)))
  rownames(top_markers) <- NULL
} else {
  top_markers <- markers
}
write_tsv(markers, file.path(review_dir, paste0(prefix, "_review_all_markers.tsv")))
write_tsv(top_markers, file.path(review_dir, paste0(prefix, "_review_cluster_top_markers.tsv")))

final_template <- proposed[, .(
  epithelial_clusters,
  proposed_level2,
  proposed_level3,
  contamination_flag,
  proposed_contamination,
  top_contamination_panel,
  top_contamination_pct
)]
final_template[, epithelial_clusters := as.character(epithelial_clusters)]
final_template[, final_level2 := mapply(
  suggest_final_level2,
  epithelial_clusters,
  proposed_level2,
  contamination_flag,
  proposed_contamination
)]
final_template[, final_level3 := mapply(
  suggest_final_level3,
  epithelial_clusters,
  proposed_level3,
  final_level2,
  contamination_flag,
  proposed_contamination
)]
final_template[, note := mapply(
  suggest_note,
  epithelial_clusters,
  contamination_flag,
  top_contamination_panel,
  top_contamination_pct
)]
final_template <- final_template[order(as.integer(epithelial_clusters))]
write_tsv(final_template, final_template_file)

writeLines(capture.output(sessionInfo()), file.path(review_dir, paste0(prefix, "_review_sessionInfo.txt")))
message("Finished epithelial cluster review.")
message("Review output: ", normalizePath(review_dir))
message("Final template: ", normalizePath(final_template_file))
