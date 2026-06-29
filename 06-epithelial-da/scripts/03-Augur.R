#### ---- Augur-like cell-type responsiveness (3-group) ---- ####
setwd("scripts")

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(qs)
})

source("../R/np_epi_da_config.R")
source("../R/np_epi_augur_like.R")

cfg <- np_epi_da_config()
out_dir <- prep_out_dir("augur", cfg)

run_augur <- function(seu, label_col, cell_type_col, tag, out_dir, cfg) {
  message("\n=== Augur-like: ", tag, " ===")
  augur_res <- tryCatch(
    augur_like_auc(seu, label_col, cell_type_col, cfg),
    error = function(e) {
      message("Error: ", e$message)
      NULL
    }
  )
  if (is.null(augur_res)) {
    return(NULL)
  }
  qs::qsave(augur_res, file.path(out_dir, paste0("Augur_", tag, ".qs")))
  write.csv(augur_res$AUC, file.path(out_dir, paste0("Augur_AUC_", tag, ".csv")), row.names = FALSE)
  print(augur_res$AUC %>% arrange(desc(.data$auc)))
  augur_res
}

plot_augur_barplot <- function(augur_res, title = "Augur AUC") {
  if (is.null(augur_res)) {
    return(NULL)
  }
  data_plot <- augur_res$AUC
  data_plot$cell_type <- factor(data_plot$cell_type, levels = rev(data_plot$cell_type))
  ggplot(data_plot, aes(x = cell_type, y = auc, fill = auc)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
    scale_fill_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C", midpoint = 0.5) +
    coord_flip() +
    labs(x = "Cell type", y = "AUC", title = title, fill = "AUC") +
    theme_bw(base_size = 11)
}

seu <- load_np_epi_da_seurat(cfg)
DefaultAssay(seu) <- "RNA"
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, nfeatures = 1000, verbose = FALSE)
seu <- subset(seu, features = VariableFeatures(seu))

if (!is.null(cfg$augur_max_cells_per_type) && cfg$augur_max_cells_per_type > 0) {
  set.seed(42)
  keep_cells <- seu@meta.data %>%
    tibble::rownames_to_column("cell") %>%
    group_by(celltype) %>%
    group_modify(~ {
      if (nrow(.x) <= cfg$augur_max_cells_per_type) {
        return(.x)
      }
      dplyr::slice_sample(.x, n = cfg$augur_max_cells_per_type)
    }) %>%
    ungroup() %>%
    pull(cell)
  seu <- subset(seu, cells = keep_cells)
  message("Augur subsampled to ", ncol(seu), " cells (max ", cfg$augur_max_cells_per_type, " per cell type)")
}

ct_counts <- table(seu$celltype)
keep_types <- names(ct_counts)[ct_counts >= 50]
if (length(keep_types) < length(ct_counts)) {
  seu <- subset(seu, subset = celltype %in% keep_types)
  message("Augur kept cell types (n>=50): ", paste(keep_types, collapse = ", "))
}

seu$condition <- ifelse(seu$group == "control", "control", "disease")

augur_all <- run_augur(seu, "condition", "celltype", "control_vs_disease", out_dir, cfg)

subset_pair <- function(groups) {
  obj <- subset(seu, subset = group %in% groups)
  obj$label <- as.character(obj$group)
  obj
}

augur_ecrs <- run_augur(subset_pair(c("control", "ECRSwNP")), "label", "celltype", "ECRSwNP_vs_control", out_dir, cfg)
augur_necrs <- run_augur(subset_pair(c("control", "nECRSwNP")), "label", "celltype", "nECRSwNP_vs_control", out_dir, cfg)
augur_ecrs_necrs <- run_augur(subset_pair(c("ECRSwNP", "nECRSwNP")), "label", "celltype", "ECRSwNP_vs_nECRSwNP", out_dir, cfg)

if (!is.null(augur_all)) {
  ggsave(file.path(out_dir, "Augur_Barplot_control_vs_disease.png"),
    plot_augur_barplot(augur_all, "Control vs Disease"), width = 8, height = 6, dpi = 300
  )
}
if (!is.null(augur_ecrs)) {
  ggsave(file.path(out_dir, "Augur_Barplot_ECRSwNP_vs_control.png"),
    plot_augur_barplot(augur_ecrs, "ECRSwNP vs Control"), width = 8, height = 6, dpi = 300
  )
}
if (!is.null(augur_necrs)) {
  ggsave(file.path(out_dir, "Augur_Barplot_nECRSwNP_vs_control.png"),
    plot_augur_barplot(augur_necrs, "nECRSwNP vs Control"), width = 8, height = 6, dpi = 300
  )
}
if (!is.null(augur_ecrs_necrs)) {
  ggsave(file.path(out_dir, "Augur_Barplot_ECRSwNP_vs_nECRSwNP.png"),
    plot_augur_barplot(augur_ecrs_necrs, "ECRSwNP vs nECRSwNP"), width = 8, height = 6, dpi = 300
  )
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

auc_combined <- combine_auc(augur_all, augur_ecrs, augur_necrs, augur_ecrs_necrs)
if (!is.null(auc_combined) && nrow(auc_combined) > 0) {
  write.csv(auc_combined, file.path(out_dir, "Augur_AUC_All_Comparisons.csv"), row.names = FALSE)
  heatmap_data <- auc_combined %>%
    select(cell_type, comparison, auc) %>%
    pivot_wider(names_from = comparison, values_from = auc) %>%
    tibble::column_to_rownames("cell_type") %>%
    as.matrix()
  heatmap_data[is.na(heatmap_data)] <- 0.5
  png(file.path(out_dir, "Augur_Heatmap_All_Comparisons.png"), width = 8, height = 10, units = "in", res = 300)
  pheatmap(
    heatmap_data, cluster_rows = TRUE, cluster_cols = FALSE,
    color = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
    breaks = seq(0.3, 0.9, length.out = 101),
    main = "Augur-like AUC - all comparisons"
  )
  dev.off()
}

if (!is.null(augur_all) && "umap" %in% Reductions(seu)) {
  auc_map <- setNames(augur_all$AUC$auc, augur_all$AUC$cell_type)
  augur_vec <- auc_map[as.character(seu$celltype)]
  names(augur_vec) <- colnames(seu)
  seu <- AddMetaData(seu, augur_vec, col.name = "augur_auc")
  p_umap <- FeaturePlot(seu, features = "augur_auc", reduction = "umap") +
    scale_color_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C", midpoint = 0.5) +
    ggtitle("Augur-like AUC on UMAP") +
    theme_minimal()
  ggsave(file.path(out_dir, "Augur_UMAP.png"), p_umap, width = 8, height = 6, dpi = 300)
}

message("Done. Results in: ", normalizePath(out_dir))
