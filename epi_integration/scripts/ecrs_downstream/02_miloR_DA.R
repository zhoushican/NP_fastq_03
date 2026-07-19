#!/usr/bin/env Rscript
# miloR differential abundance: omnibus + pairwise comparisons.

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(dplyr)
  library(tidyr)
  library(tibble)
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
ensure_pkg("GenomeInfoDbData", bioc = TRUE)
ensure_pkg("miloR", bioc = TRUE)

library(miloR)

set.seed(42)
out_dir <- file.path(OUT_BASE, "miloR_DA_results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

config <- list(k = 30, d = 30, prop = 0.1, fdr_cutoff = 0.1, logfc_cutoff = 0.5)

seu <- qs::qread(OUT_SEURAT)
seu <- subset_celltypes(seu, CELLTYPES_MILO)
Idents(seu) <- seu[[CELLTYPE_COL]][, 1]

message("miloR cell types:")
print(table(seu[[CELLTYPE_COL]][, 1], seu[[GROUP_COL]][, 1]))

sce <- as.SingleCellExperiment(seu, assay = "RNA")
reduc_use <- if ("harmony" %in% names(seu@reductions)) "harmony" else "pca"
emb <- Embeddings(seu, reduc_use)[, 1:min(config$d, ncol(Embeddings(seu, reduc_use))), drop = FALSE]
reducedDim(sce, "MILODIM") <- emb
if ("umap" %in% names(seu@reductions)) {
  reducedDim(sce, "UMAP") <- Embeddings(seu, "umap")
}

milo <- Milo(sce)
milo <- buildGraph(milo, k = config$k, d = ncol(reducedDim(milo, "MILODIM")), reduced.dim = "MILODIM")
milo <- makeNhoods(
  milo, prop = config$prop, k = config$k, d = ncol(reducedDim(milo, "MILODIM")),
  refined = TRUE, refinement_scheme = "graph", reduced_dims = "MILODIM"
)
milo <- countCells(milo, meta.data = as.data.frame(colData(milo)), samples = SAMPLE_COL)
milo <- calcNhoodDistance(milo, d = ncol(reducedDim(milo, "MILODIM")), reduced.dim = "MILODIM")
milo <- buildNhoodGraph(milo)
qs::qsave(milo, file.path(out_dir, "milo_object.qs"))

design.df <- as.data.frame(colData(milo)) %>%
  distinct(.data[[SAMPLE_COL]], .data[[GROUP_COL]]) %>%
  rename(sample = !!SAMPLE_COL, group = !!GROUP_COL) %>%
  mutate(group = factor(group, levels = GROUP_LEVELS)) %>%
  as.data.frame()
rownames(design.df) <- design.df$sample
design.df <- design.df[colnames(nhoodCounts(milo)), , drop = FALSE]
colnames(design.df) <- c("orig.ident", "group")

plot_volcano <- function(da_res, title, fdr_cutoff = 0.1, logfc_cutoff = 0.5) {
  da_res %>%
    filter(!is.na(logFC), !is.na(SpatialFDR)) %>%
    mutate(
      sig_status = case_when(
        SpatialFDR < fdr_cutoff & logFC > logfc_cutoff ~ "Up",
        SpatialFDR < fdr_cutoff & logFC < -logfc_cutoff ~ "Down",
        TRUE ~ "NS"
      ),
      neg_log10_fdr = -log10(pmax(SpatialFDR, 1e-50))
    ) %>%
    ggplot(aes(x = logFC, y = neg_log10_fdr, color = sig_status)) +
    geom_point(alpha = 0.5, size = 1.2) +
    scale_color_manual(values = c(Up = "#E41A1C", Down = "#377EB8", NS = "grey70")) +
    geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", color = "grey40") +
    labs(x = "log2 Fold Change", y = "-log10(SpatialFDR)", title = title) +
    theme_bw()
}

run_DA <- function(milo, contrast, tag) {
  message("=== ", tag, " ===")
  res <- testNhoods(milo, design = ~ 0 + group, design.df = design.df, model.contrasts = contrast)
  res <- annotateNhoods(milo, res, coldata_col = CELLTYPE_COL)
  write.csv(res, file.path(out_dir, paste0("DA_", tag, ".csv")), row.names = FALSE)

  if (sum(!is.na(res$logFC)) > 0) {
    tryCatch({
      p <- plotDAbeeswarm(res, group.by = CELLTYPE_COL) + ggtitle(tag) + theme_bw()
      ggsave(file.path(out_dir, paste0("Beeswarm_", tag, ".pdf")), p, width = 9, height = 6)
    }, error = function(e) message("Beeswarm failed: ", e$message))
    tryCatch({
      p <- plot_volcano(res, tag, config$fdr_cutoff, config$logfc_cutoff)
      ggsave(file.path(out_dir, paste0("Volcano_", tag, ".pdf")), p, width = 7, height = 5)
    }, error = function(e) message("Volcano failed: ", e$message))
    tryCatch({
      p <- plotNhoodGraphDA(milo, res, alpha = config$fdr_cutoff) + ggtitle(tag) + theme_minimal()
      ggsave(file.path(out_dir, paste0("UMAP_DA_", tag, ".pdf")), p, width = 7, height = 6)
    }, error = function(e) message("UMAP DA failed: ", e$message))
  }
  res
}

summarise_DA <- function(da_res, tag, fdr_cutoff = 0.1) {
  da_res %>%
    mutate(is_sig = !is.na(SpatialFDR) & SpatialFDR < fdr_cutoff) %>%
    group_by(.data[[CELLTYPE_COL]]) %>%
    summarise(
      total_nhoods = n(),
      n_sig = sum(is_sig),
      n_up = sum(is_sig & logFC > 0),
      n_down = sum(is_sig & logFC < 0),
      mean_logFC = mean(logFC, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    rename(celltype = !!CELLTYPE_COL) %>%
    mutate(comparison = tag) %>%
    arrange(desc(n_sig))
}

contr_omni <- c(
  "groupnECRSwNP - groupcontrol",
  "groupECRSwNP - groupcontrol",
  "groupECRSwNP - groupnECRSwNP"
)
da_omni <- testNhoods(milo, design = ~ 0 + group, design.df = design.df, model.contrasts = contr_omni)
da_omni <- annotateNhoods(milo, da_omni, coldata_col = CELLTYPE_COL)
write.csv(da_omni, file.path(out_dir, "DA_omnibus_3groups.csv"), row.names = FALSE)

contrasts <- list(
  ECRSwNP_vs_control = "groupECRSwNP - groupcontrol",
  nECRSwNP_vs_control = "groupnECRSwNP - groupcontrol",
  ECRSwNP_vs_nECRSwNP = "groupECRSwNP - groupnECRSwNP"
)
da_results <- lapply(names(contrasts), function(tag) {
  run_DA(milo, contrasts[[tag]], tag)
})
names(da_results) <- names(contrasts)

summary_all <- bind_rows(lapply(names(da_results), function(tag) {
  summarise_DA(da_results[[tag]], tag, config$fdr_cutoff)
}))
write.csv(summary_all, file.path(out_dir, "DA_Summary_All.csv"), row.names = FALSE)
saveRDS(da_results, file.path(out_dir, "da_results_list.rds"))

if (requireNamespace("pheatmap", quietly = TRUE) && nrow(summary_all) > 0) {
  hm <- summary_all %>%
    select(celltype, comparison, mean_logFC) %>%
    pivot_wider(names_from = comparison, values_from = mean_logFC) %>%
    column_to_rownames("celltype") %>%
    as.matrix()
  hm[is.na(hm)] <- 0
  pdf(file.path(out_dir, "Heatmap_All_Comparisons.pdf"), width = 7, height = 6)
  pheatmap::pheatmap(hm, cluster_rows = TRUE, cluster_cols = FALSE, main = "Mean logFC by cell type")
  dev.off()
}

message("miloR results: ", normalizePath(out_dir))
