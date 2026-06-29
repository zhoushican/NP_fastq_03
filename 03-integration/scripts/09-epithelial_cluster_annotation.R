setwd("scripts")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(data.table)
  library(Matrix)
})

source("../R/integration_helpers.R")

input_file <- "../../results/annotation/harmony_epithelial/np_harmony_epithelial_seurat.qs"
out_dir <- "../../results/annotation/harmony_epithelial/cluster_annotation"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

prefix <- "np_harmony_epithelial"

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
all_panels <- c(marker_panels, cont_panels)
panel_map <- panel_to_table_simple(all_panels)
write_tsv(panel_map, file.path(out_dir, paste0(prefix, "_annotation_marker_panels.tsv")))
write_tsv(
  panel_to_table_simple(cont_panels),
  file.path(out_dir, paste0(prefix, "_contamination_marker_panels.tsv"))
)

message("Loading: ", input_file)
stopifnot(file.exists(input_file))
epi <- qs::qread(input_file)
DefaultAssay(epi) <- "RNA"

if (!"epithelial_clusters" %in% colnames(epi@meta.data)) {
  stop("epithelial_clusters column is missing.")
}
if (!"epithelial_level2_seed" %in% colnames(epi@meta.data)) {
  stop("epithelial_level2_seed column is missing.")
}

cluster_levels <- sort(as.integer(as.character(unique(epi$epithelial_clusters))))
epi$epithelial_clusters <- factor(as.character(epi$epithelial_clusters), levels = as.character(cluster_levels))
Idents(epi) <- "epithelial_clusters"

if (!"data" %in% Layers(epi[["RNA"]])) {
  epi <- NormalizeData(epi, verbose = FALSE)
}

present_panel_map <- panel_map[gene %in% rownames(epi)]
write_tsv(present_panel_map, file.path(out_dir, paste0(prefix, "_annotation_marker_panels_present.tsv")))

all_genes <- unique(present_panel_map$gene)
data_mat <- GetAssayData(epi, assay = "RNA", layer = "data")
counts_mat <- GetAssayData(epi, assay = "RNA", layer = "counts")
meta_dt <- as.data.table(epi@meta.data, keep.rownames = "cell_barcode")

cluster_sizes <- meta_dt[, .(cluster_n_cells = .N), by = .(epithelial_clusters)]
write_tsv(cluster_sizes, file.path(out_dir, paste0(prefix, "_cluster_sizes.tsv")))

seed_counts <- meta_dt[, .N, by = .(epithelial_clusters, epithelial_level2_seed)]
seed_counts[, seed_frac := N / sum(N), by = .(epithelial_clusters)]
write_tsv(
  seed_counts[order(as.integer(as.character(epithelial_clusters)), -N)],
  file.path(out_dir, paste0(prefix, "_cluster_seed_composition.tsv"))
)
seed_majority <- seed_counts[order(as.integer(as.character(epithelial_clusters)), -N), .SD[1], by = .(epithelial_clusters)]
setnames(seed_majority, c("epithelial_level2_seed", "N", "seed_frac"), c("seed_majority", "seed_majority_n", "seed_majority_frac"))

gene_cluster <- rbindlist(lapply(levels(epi$epithelial_clusters), function(cl) {
  cells <- rownames(epi@meta.data)[epi$epithelial_clusters == cl]
  avg_expr <- Matrix::rowMeans(data_mat[all_genes, cells, drop = FALSE])
  pct_expr <- Matrix::rowMeans(counts_mat[all_genes, cells, drop = FALSE] > 0)
  data.table(
    epithelial_clusters = cl,
    gene = names(avg_expr),
    avg_expr = as.numeric(avg_expr),
    pct_expr = as.numeric(pct_expr)
  )
}))
gene_cluster <- merge(gene_cluster, present_panel_map, by = "gene", allow.cartesian = TRUE)
write_tsv(
  gene_cluster[order(as.integer(as.character(epithelial_clusters)), panel, gene)],
  file.path(out_dir, paste0(prefix, "_marker_gene_by_cluster.tsv"))
)

panel_scores <- gene_cluster[
  ,
  .(
    panel_score = mean(avg_expr),
    panel_pct = mean(pct_expr),
    n_marker_genes = .N
  ),
  by = .(epithelial_clusters, panel)
]
panel_scores[, panel_rank := frank(-panel_score, ties.method = "first"), by = epithelial_clusters]
write_tsv(
  panel_scores[order(as.integer(as.character(epithelial_clusters)), panel_rank)],
  file.path(out_dir, paste0(prefix, "_cluster_marker_panel_scores.tsv"))
)

top_panel <- panel_scores[panel_rank == 1]
second_panel <- panel_scores[panel_rank == 2, .(
  epithelial_clusters,
  second_panel = panel,
  second_panel_score = panel_score,
  second_panel_pct = panel_pct
)]
setnames(top_panel, c("panel", "panel_score", "panel_pct"), c("top_panel", "top_panel_score", "top_panel_pct"))

annotation <- merge(cluster_sizes, seed_majority, by = "epithelial_clusters", all.x = TRUE)
annotation <- merge(annotation, top_panel[, .(epithelial_clusters, top_panel, top_panel_score, top_panel_pct, n_marker_genes)], by = "epithelial_clusters", all.x = TRUE)
annotation <- merge(annotation, second_panel, by = "epithelial_clusters", all.x = TRUE)
annotation[, score_delta := top_panel_score - second_panel_score]

cont_scores <- panel_scores[panel %in% names(cont_panels)]
cont_top <- cont_scores[order(as.integer(as.character(epithelial_clusters)), -panel_pct), .SD[1], by = epithelial_clusters]
setnames(cont_top, c("panel", "panel_pct", "panel_score"), c("top_contamination_panel", "top_contamination_pct", "top_contamination_score"))
annotation <- merge(annotation, cont_top[, .(epithelial_clusters, top_contamination_panel, top_contamination_pct, top_contamination_score)], by = "epithelial_clusters", all.x = TRUE)

annotation[, proposed_epithelial := mapply(function(tp, sp) {
  map_epithelial_proposed(tp, sp)$level2
}, top_panel, second_panel)]
annotation[, proposed_level3 := mapply(function(tp, sp) {
  map_epithelial_proposed(tp, sp)$level3
}, top_panel, second_panel)]

annotation[, proposed_contamination := mapply(function(cl) {
  cs <- cont_scores[epithelial_clusters == cl]
  propose_contamination(cs)$label
}, epithelial_clusters)]
annotation[, contamination_flag := !is.na(proposed_contamination)]
annotation[, proposed_level2 := fifelse(contamination_flag, proposed_contamination, proposed_epithelial)]
annotation[contamination_flag == TRUE, proposed_level3 := proposed_contamination]
annotation[, review_flag := fifelse(
  contamination_flag, TRUE,
  fifelse(is.na(score_delta) | score_delta < 0.15 | top_panel_pct < 0.10, TRUE, FALSE)
)]
annotation <- annotation[order(as.integer(as.character(epithelial_clusters)))]
write_tsv(annotation, file.path(out_dir, paste0(prefix, "_cluster_annotation_proposed.tsv")))

l2_map <- setNames(annotation$proposed_level2, annotation$epithelial_clusters)
l3_map <- setNames(annotation$proposed_level3, annotation$epithelial_clusters)
epi$epithelial_level2_proposed <- unname(l2_map[as.character(epi$epithelial_clusters)])
epi$epithelial_level3_proposed <- unname(l3_map[as.character(epi$epithelial_clusters)])

annotated_meta <- as.data.table(epi@meta.data, keep.rownames = "cell_barcode")
write_tsv(annotated_meta, file.path(out_dir, paste0(prefix, "_cell_metadata_with_proposed_annotation.tsv.gz")))
write_tsv(
  annotated_meta[, .N, by = .(epithelial_level2_proposed)][order(-N)],
  file.path(out_dir, paste0(prefix, "_level2_proposed_counts.tsv"))
)
write_tsv(
  annotated_meta[, .N, by = .(condition, epithelial_level2_proposed)][order(condition, epithelial_level2_proposed)],
  file.path(out_dir, paste0(prefix, "_level2_proposed_by_condition.tsv"))
)

if ("umap" %in% names(epi@reductions)) {
  save_plot(
    DimPlot(epi, reduction = "umap", group.by = "epithelial_level2_proposed", label = TRUE, pt.size = 0.05) +
      ggtitle("Epithelial proposed level2 annotation"),
    file.path(out_dir, paste0(prefix, "_umap_by_level2_proposed.png")),
    9,
    7
  )
  save_plot(
    DimPlot(epi, reduction = "umap", group.by = "epithelial_level3_proposed", label = TRUE, pt.size = 0.05) +
      ggtitle("Epithelial proposed level3 annotation"),
    file.path(out_dir, paste0(prefix, "_umap_by_level3_proposed.png")),
    9,
    7
  )
}

plot_genes <- unique(present_panel_map$gene)
if (length(plot_genes) > 0) {
  save_plot(
    DotPlot(epi, features = plot_genes, group.by = "epithelial_level2_proposed") +
      RotatedAxis() +
      ggtitle("Marker panel by proposed level2 annotation"),
    file.path(out_dir, paste0(prefix, "_dotplot_marker_panel_by_level2_proposed.png")),
    max(10, length(plot_genes) * 0.28),
    max(5, length(unique(epi$epithelial_level2_proposed)) * 0.55)
  )
}

cont_genes <- present_genes(epi, unique(unlist(cont_panels)))
if (length(cont_genes) > 0) {
  save_plot(
    DotPlot(epi, features = cont_genes, group.by = "epithelial_clusters") +
      RotatedAxis() +
      ggtitle("Contamination marker panel by cluster"),
    file.path(out_dir, paste0(prefix, "_dotplot_contamination_by_cluster.png")),
    max(10, length(cont_genes) * 0.28),
    max(6, length(cluster_levels) * 0.28)
  )
}

write_tsv(
  annotation[, .(epithelial_clusters, proposed_level2, proposed_level3, proposed_contamination, contamination_flag, top_contamination_panel, top_contamination_pct, review_flag)][order(as.integer(epithelial_clusters))],
  file.path(out_dir, paste0(prefix, "_cluster_contamination_summary.tsv"))
)

epi_to_save <- strip_expression_layers(epi)
qs::qsave(epi_to_save, file.path(out_dir, paste0(prefix, "_seurat_with_proposed_annotation.qs")))
saveRDS(epi_to_save, file.path(out_dir, paste0(prefix, "_seurat_with_proposed_annotation.rds")))
writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0(prefix, "_cluster_annotation_sessionInfo.txt")))

message("Finished epithelial cluster annotation helper.")
message("Output: ", normalizePath(out_dir))
