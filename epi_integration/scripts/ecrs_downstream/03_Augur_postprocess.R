#!/usr/bin/env Rscript
# Regenerate combined Augur outputs from saved .qs objects (skip long calculate_auc).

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

out_dir <- file.path(OUT_BASE, "Augur_results")
tags <- c("control_vs_disease", "ECRSwNP_vs_control", "nECRSwNP_vs_control", "ECRSwNP_vs_nECRSwNP")
cmp_names <- c("ctrl_vs_disease", "ECRSwNP_vs_ctrl", "nECRSwNP_vs_ctrl", "ECRSwNP_vs_nECRSwNP")

load_one <- function(tag) {
  f <- file.path(out_dir, paste0("Augur_", tag, ".qs"))
  if (!file.exists(f)) {
    return(NULL)
  }
  qs::qread(f)
}

results <- lapply(tags, load_one)
names(results) <- tags

combined <- NULL
for (i in seq_along(results)) {
  if (!is.null(results[[i]])) {
    df <- results[[i]]$AUC
    df$comparison <- cmp_names[i]
    combined <- bind_rows(combined, df)
  }
}
if (is.null(combined)) {
  stop("No Augur .qs files found in ", out_dir)
}

write.csv(combined, file.path(out_dir, "Augur_AUC_All_Comparisons.csv"), row.names = FALSE)

if (requireNamespace("pheatmap", quietly = TRUE)) {
  hm_df <- combined %>%
    select(cell_type, comparison, auc) %>%
    pivot_wider(names_from = comparison, values_from = auc)
  hm <- as.matrix(hm_df[, -1, drop = FALSE])
  rownames(hm) <- hm_df$cell_type
  hm[is.na(hm)] <- 0.5
  pdf(file.path(out_dir, "Augur_Heatmap_All_Comparisons.pdf"), width = 8, height = 6)
  pheatmap::pheatmap(hm, cluster_rows = TRUE, cluster_cols = FALSE, main = "Augur AUC")
  dev.off()
}

augur_all <- results[["control_vs_disease"]]
seu <- qs::qread(OUT_SEURAT)
seu <- subset_celltypes(seu, CELLTYPES_MILO)
if (!is.null(augur_all) && "umap" %in% names(seu@reductions)) {
  auc_map <- setNames(augur_all$AUC$auc, augur_all$AUC$cell_type)
  seu$augur_auc <- auc_map[as.character(seu[[CELLTYPE_COL]][, 1])]
  p <- Seurat::FeaturePlot(seu, features = "augur_auc", reduction = "umap") +
    scale_color_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C", midpoint = 0.5) +
    ggtitle("Augur AUC on UMAP")
  ggsave(file.path(out_dir, "Augur_UMAP.pdf"), p, width = 8, height = 6)
}

message("Postprocess done: ", normalizePath(out_dir))
