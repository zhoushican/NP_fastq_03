setwd("scripts")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(data.table)
  library(patchwork)
})

source("../R/integration_helpers.R")

input_file <- "../../results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_seurat_with_final_annotation.qs"
out_dir <- "../../results/annotation/harmony_epithelial/cluster_annotation/epithelial_keep_qc"
prefix <- "np_harmony_epithelial"

qc_metrics <- c("mito_frac", "ambient_frac_decontx", "doublet_score", "n_genes")
qc_labels <- c(
  mito_frac = "mito_frac",
  ambient_frac_decontx = "ambient_frac_decontx",
  doublet_score = "doublet_score",
  n_genes = "n_genes"
)

message("Loading: ", input_file)
stopifnot(file.exists(input_file))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

epi <- qs::qread(input_file)
if (!"epithelial_keep" %in% colnames(epi@meta.data)) {
  stop("epithelial_keep column missing; run 11-epithelial_apply_final_annotation.R first.")
}

epi_main <- subset(epi, subset = epithelial_keep == TRUE)
message("epi_main cells: ", ncol(epi_main), " / ", ncol(epi))

if (!"umap" %in% names(epi_main@reductions)) {
  stop("UMAP reduction missing in input object.")
}

sample_order <- sort(unique(as.character(epi_main$sample_id)))
epi_main$sample_id <- factor(as.character(epi_main$sample_id), levels = sample_order)
epi_main$condition <- factor(as.character(epi_main$condition), levels = c("Control", "NP"))
epi_main$epithelial_level2_final <- factor(as.character(epi_main$epithelial_level2_final))

save_plot(
  DimPlot(epi_main, reduction = "umap", group.by = "sample_id", pt.size = 0.05) +
    ggtitle("epi_main: sample_id mixing") +
    theme(legend.text = element_text(size = 7)),
  file.path(out_dir, "umap_by_sample_id.png"),
  10,
  7
)

save_plot(
  DimPlot(epi_main, reduction = "umap", group.by = "condition", pt.size = 0.05) +
    ggtitle("epi_main: condition (Control vs NP)"),
  file.path(out_dir, "umap_by_condition.png"),
  9,
  7
)

save_plot(
  DimPlot(epi_main, reduction = "umap", group.by = "epithelial_level2_final", split.by = "sample_id", pt.size = 0.02, ncol = 3) +
    ggtitle("epi_main: level2 by sample") +
    theme(legend.position = "none"),
  file.path(out_dir, "umap_by_level2_split_by_sample.png"),
  14,
  16
)

save_plot(
  DimPlot(epi_main, reduction = "umap", group.by = "sample_id", split.by = "epithelial_level2_final", pt.size = 0.02, ncol = 4) +
    ggtitle("epi_main: sample mixing within level2") +
    theme(legend.position = "none"),
  file.path(out_dir, "umap_by_sample_split_by_level2.png"),
  16,
  12
)

meta <- as.data.table(epi_main@meta.data, keep.rownames = "cell_barcode")

summarize_qc <- function(dt, group_cols) {
  avail <- intersect(qc_metrics, colnames(dt))
  med <- function(x) as.numeric(stats::median(x, na.rm = TRUE))
  if (length(group_cols) == 0) {
    out <- list(n = nrow(dt))
    for (v in avail) {
      out[[v]] <- med(dt[[v]])
    }
    return(as.data.table(out))
  }
  dt[, {
    out <- list(n = .N)
    for (v in avail) {
      out[[v]] <- med(get(v))
    }
    out
  }, by = group_cols]
}

plot_qc_violins <- function(dt, group_col, title_prefix) {
  avail <- intersect(qc_metrics, colnames(dt))
  plots <- lapply(avail, function(metric) {
    ggplot(dt, aes(x = .data[[group_col]], y = .data[[metric]], fill = .data[[group_col]])) +
      geom_violin(scale = "width", trim = TRUE, linewidth = 0.2) +
      labs(title = paste(title_prefix, qc_labels[[metric]]), x = NULL, y = NULL) +
      theme_bw(base_size = 10) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none"
      )
  })
  wrap_plots(plots, ncol = 2)
}

qc_overall <- summarize_qc(meta, character(0))
qc_overall[, group := "overall"]
qc_overall[, level2 := NA_character_]
qc_overall[, sample_id := NA_character_]
qc_overall[, condition := NA_character_]

qc_level2 <- summarize_qc(meta, "epithelial_level2_final")
setnames(qc_level2, "epithelial_level2_final", "level2")
qc_level2[, group := "level2"]
qc_level2[, sample_id := NA_character_]
qc_level2[, condition := NA_character_]

qc_sample <- summarize_qc(meta, c("sample_id", "condition"))
qc_sample[, group := "sample"]
qc_sample[, level2 := NA_character_]

qc_summary <- rbindlist(list(qc_overall, qc_level2, qc_sample), fill = TRUE)
setcolorder(
  qc_summary,
  c("group", "level2", "sample_id", "condition", "n", qc_metrics[qc_metrics %in% colnames(qc_summary)])
)
write_tsv(qc_summary, file.path(out_dir, "qc_summary_epithelial_keep.tsv"))

mix_l2 <- meta[, .(n = .N), by = .(epithelial_level2_final, sample_id, condition)]
mix_l2[, frac_in_level2 := n / sum(n), by = epithelial_level2_final]
mix_l2[, max_sample_frac := max(frac_in_level2), by = epithelial_level2_final]
write_tsv(
  mix_l2[order(epithelial_level2_final, -n)],
  file.path(out_dir, "mixing_by_level2_sample.tsv")
)

mix_cl <- meta[, .(n = .N), by = .(epithelial_clusters, epithelial_level2_final, sample_id)]
mix_cl[, frac_in_cluster := n / sum(n), by = epithelial_clusters]
mix_cl[, max_sample_frac := max(frac_in_cluster), by = epithelial_clusters]
mix_cl[, sample_dominant := max_sample_frac > 0.5]
write_tsv(
  mix_cl[order(as.integer(epithelial_clusters), -n)],
  file.path(out_dir, "mixing_by_cluster_sample.tsv")
)

dominant_clusters <- unique(mix_cl[sample_dominant == TRUE, .(
  epithelial_clusters,
  epithelial_level2_final,
  max_sample_frac
)])
if (nrow(dominant_clusters) > 0) {
  message("Clusters with >50% cells from one sample: ",
    paste(dominant_clusters$epithelial_clusters, collapse = ", "))
  write_tsv(dominant_clusters, file.path(out_dir, "mixing_dominant_clusters.tsv"))
} else {
  message("No cluster has >50% cells from a single sample.")
}

avail_qc <- intersect(qc_metrics, colnames(meta))
if (length(avail_qc) > 0) {
  save_plot(
    plot_qc_violins(meta, "sample_id", "By sample:"),
    file.path(out_dir, "violin_qc_by_sample.png"),
    12,
    max(8, length(avail_qc) * 2.5)
  )
  save_plot(
    plot_qc_violins(meta, "epithelial_level2_final", "By level2:"),
    file.path(out_dir, "violin_qc_by_level2.png"),
    12,
    max(8, length(avail_qc) * 2.5)
  )
}

epi_main_save <- subset(strip_expression_layers(epi), subset = epithelial_keep == TRUE)
qs::qsave(
  epi_main_save,
  file.path(out_dir, paste0(prefix, "_seurat_epithelial_keep.qs"))
)
saveRDS(
  epi_main_save,
  file.path(out_dir, paste0(prefix, "_seurat_epithelial_keep.rds"))
)

writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0(prefix, "_epithelial_keep_qc_sessionInfo.txt")))
message("Finished epi_main QC and batch-check.")
message("Output: ", normalizePath(out_dir))
