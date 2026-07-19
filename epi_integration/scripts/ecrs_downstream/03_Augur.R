#!/usr/bin/env Rscript
# Augur: cell-type disease response sensitivity (AUC).

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(qs)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
source(file.path(script_dir, "R", "ecrs_downstream_config.R"))
ensure_pkg("sparseMatrixStats", bioc = TRUE)
ensure_pkg("Augur", github = "neurorestore/Augur")

library(Augur)

out_dir <- file.path(OUT_BASE, "Augur_results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_threads <- 1L

seu <- qs::qread(OUT_SEURAT)
seu <- subset_celltypes(seu, CELLTYPES_MILO)
DefaultAssay(seu) <- "RNA"
if (!"data" %in% Layers(seu[["RNA"]])) {
  seu <- NormalizeData(seu, verbose = FALSE)
}

subsample_for_augur <- function(seu, label_col, max_per_ct = 150L) {
  meta <- seu@meta.data
  ct <- as.character(meta[[CELLTYPE_COL]])
  lb <- as.character(meta[[label_col]])
  keep <- unlist(lapply(split(seq_along(ct), ct), function(idx) {
    cells <- colnames(seu)[idx]
    labs <- lb[idx]
    unlist(lapply(split(cells, labs), function(cells_group) {
      n <- min(length(cells_group), max(25L, floor(max_per_ct / max(1L, length(unique(labs))))))
      if (length(cells_group) <= n) {
        cells_group
      } else {
        sample(cells_group, n)
      }
    }))
  }))
  subset(seu, cells = unique(keep))
}

run_augur <- function(seu, label_col, cell_type_col, tag) {
  message("=== Augur: ", tag, " ===")
  seu_run <- subsample_for_augur(seu, label_col)
  message("Augur cells (subsampled): ", ncol(seu_run))
  # ponytail: Augur 1.0.3 Seurat-input path breaks on Assay5 ("argument is of
  # length zero"); pass matrix + meta directly. Upgrade Augur if it gains Assay5 support.
  expr <- SeuratObject::LayerData(seu_run[["RNA"]], layer = "data")
  meta <- seu_run@meta.data[, c(label_col, cell_type_col), drop = FALSE]
  res <- tryCatch(
    calculate_auc(expr, meta = meta, label_col = label_col, cell_type_col = cell_type_col,
      n_threads = n_threads, show_progress = TRUE,
      rf_params = list(trees = 50, mtry = 2, min_n = NULL, importance = "accuracy")),
    error = function(e) {
      message("Augur failed: ", e$message)
      NULL
    }
  )
  if (is.null(res)) {
    return(NULL)
  }
  qs::qsave(res, file.path(out_dir, paste0("Augur_", tag, ".qs")))
  write.csv(res$AUC, file.path(out_dir, paste0("Augur_AUC_", tag, ".csv")), row.names = FALSE)
  print(res$AUC %>% arrange(desc(auc)))
  res
}

plot_augur_barplot <- function(augur_res, title) {
  if (is.null(augur_res)) {
    return(NULL)
  }
  data_plot <- augur_res$AUC
  data_plot$cell_type <- factor(data_plot$cell_type, levels = rev(data_plot$cell_type[order(data_plot$auc)]))
  ggplot(data_plot, aes(x = cell_type, y = auc, fill = auc)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
    scale_fill_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C", midpoint = 0.5) +
    coord_flip() +
    labs(x = "Cell type", y = "AUC", title = title) +
    theme_bw(base_size = 11) +
    theme(legend.position = "right")
}

seu$condition <- ifelse(seu[[GROUP_COL]][, 1] == GROUP_REF, "control", "disease")
augur_all <- run_augur(seu, "condition", CELLTYPE_COL, "control_vs_disease")

seu_ecrs <- subset(seu, cells = colnames(seu)[seu[[GROUP_COL]][, 1] %in% c(GROUP_REF, GROUP_STIM)])
seu_ecrs$label <- as.character(seu_ecrs[[GROUP_COL]][, 1])
augur_ecrs <- run_augur(seu_ecrs, "label", CELLTYPE_COL, "ECRSwNP_vs_control")

seu_necrs <- subset(seu, cells = colnames(seu)[seu[[GROUP_COL]][, 1] %in% c(GROUP_REF, GROUP_MID)])
seu_necrs$label <- as.character(seu_necrs[[GROUP_COL]][, 1])
augur_necrs <- run_augur(seu_necrs, "label", CELLTYPE_COL, "nECRSwNP_vs_control")

seu_en <- subset(seu, cells = colnames(seu)[seu[[GROUP_COL]][, 1] %in% c(GROUP_MID, GROUP_STIM)])
seu_en$label <- as.character(seu_en[[GROUP_COL]][, 1])
augur_en <- run_augur(seu_en, "label", CELLTYPE_COL, "ECRSwNP_vs_nECRSwNP")

for (nm in list(
  list(augur_all, "control_vs_disease"),
  list(augur_ecrs, "ECRSwNP_vs_control"),
  list(augur_necrs, "nECRSwNP_vs_control"),
  list(augur_en, "ECRSwNP_vs_nECRSwNP")
)) {
  res <- nm[[1]]
  tag <- nm[[2]]
  if (!is.null(res)) {
    p <- plot_augur_barplot(res, tag)
    ggsave(file.path(out_dir, paste0("Augur_Barplot_", tag, ".pdf")), p, width = 8, height = 6)
  }
}

combine_auc <- function(...) {
  results <- list(...)
  names_list <- c("ctrl_vs_disease", "ECRSwNP_vs_ctrl", "nECRSwNP_vs_ctrl", "ECRSwNP_vs_nECRSwNP")
  combined <- NULL
  for (i in seq_along(results)) {
    if (!is.null(results[[i]])) {
      df <- results[[i]]$AUC
      df$comparison <- names_list[i]
      combined <- bind_rows(combined, df)
    }
  }
  combined
}

auc_combined <- combine_auc(augur_all, augur_ecrs, augur_necrs, augur_en)
if (!is.null(auc_combined)) {
  write.csv(auc_combined, file.path(out_dir, "Augur_AUC_All_Comparisons.csv"), row.names = FALSE)
  if (requireNamespace("pheatmap", quietly = TRUE)) {
    hm_df <- auc_combined %>%
      select(cell_type, comparison, auc) %>%
      pivot_wider(names_from = comparison, values_from = auc)
    hm <- as.matrix(hm_df[, -1, drop = FALSE])
    rownames(hm) <- hm_df$cell_type
    hm[is.na(hm)] <- 0.5
    pdf(file.path(out_dir, "Augur_Heatmap_All_Comparisons.pdf"), width = 8, height = 6)
    pheatmap::pheatmap(hm, cluster_rows = TRUE, cluster_cols = FALSE, main = "Augur AUC")
    dev.off()
  }
}

if (!is.null(augur_all) && "umap" %in% names(seu@reductions)) {
  auc_map <- setNames(augur_all$AUC$auc, augur_all$AUC$cell_type)
  seu$augur_auc <- auc_map[as.character(seu[[CELLTYPE_COL]][, 1])]
  p <- Seurat::FeaturePlot(seu, features = "augur_auc", reduction = "umap") +
    scale_color_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C", midpoint = 0.5) +
    ggtitle("Augur AUC on UMAP")
  ggsave(file.path(out_dir, "Augur_UMAP.pdf"), p, width = 8, height = 6)
}

message("Augur results: ", normalizePath(out_dir))
