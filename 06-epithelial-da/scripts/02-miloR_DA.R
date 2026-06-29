#### ---- miloR differential abundance (3-group pairwise) ---- ####
setwd("scripts")

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(miloR)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(qs)
})

source("../R/np_epi_da_config.R")

cfg <- np_epi_da_config()
out_dir <- prep_out_dir("miloR", cfg)
set.seed(42)

run_DA_pairwise <- function(milo, design.df, contrast, tag, out_dir, fdr_cutoff = 0.1, logfc_cutoff = 0.5, celltype_col = "celltype") {
  message("\n=== miloR: ", tag, " ===")
  res <- tryCatch(
    testNhoods(milo, design = ~ 0 + group, design.df = design.df, model.contrasts = contrast),
    error = function(e) {
      message("Error in testNhoods: ", e$message)
      NULL
    }
  )
  if (is.null(res)) {
    return(NULL)
  }

  res <- annotateNhoods(milo, res, coldata_col = celltype_col)
  n_valid <- sum(!is.na(res$logFC))
  n_sig <- sum(!is.na(res$SpatialFDR) & res$SpatialFDR < fdr_cutoff)
  message("  Valid neighborhoods: ", n_valid, "; significant: ", n_sig)

  write.csv(res, file.path(out_dir, paste0("DA_", tag, ".csv")), row.names = FALSE)

  if (n_valid > 0) {
    tryCatch({
      p_bee <- plotDAbeeswarm(res, group.by = celltype_col) + ggtitle(tag) + theme_bw(base_size = 11)
      ggsave(file.path(out_dir, paste0("Beeswarm_", tag, ".png")), p_bee, width = 9, height = 6, dpi = 300)
    }, error = function(e) message("  Beeswarm failed: ", e$message))

    tryCatch({
      da_plot <- res %>%
        filter(!is.na(logFC), !is.na(SpatialFDR)) %>%
        mutate(
          sig_status = case_when(
            SpatialFDR < fdr_cutoff & logFC > logfc_cutoff ~ "Up",
            SpatialFDR < fdr_cutoff & logFC < -logfc_cutoff ~ "Down",
            TRUE ~ "NS"
          ),
          neg_log10_fdr = -log10(pmax(SpatialFDR, 1e-50))
        )
      p_vol <- ggplot(da_plot, aes(x = logFC, y = neg_log10_fdr, color = sig_status)) +
        geom_point(alpha = 0.5, size = 1.2) +
        scale_color_manual(values = c(Up = "#E41A1C", Down = "#377EB8", NS = "grey70")) +
        geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed", color = "grey40") +
        labs(x = "log2 Fold Change", y = "-log10(SpatialFDR)", title = tag) +
        theme_bw()
      ggsave(file.path(out_dir, paste0("Volcano_", tag, ".png")), p_vol, width = 7, height = 5, dpi = 300)
    }, error = function(e) message("  Volcano failed: ", e$message))

    tryCatch({
      p_umap <- plotNhoodGraphDA(milo, res, alpha = fdr_cutoff) + ggtitle(tag) + theme_minimal()
      ggsave(file.path(out_dir, paste0("UMAP_DA_", tag, ".png")), p_umap, width = 7, height = 6, dpi = 300)
    }, error = function(e) message("  UMAP failed: ", e$message))
  }
  res
}

summarise_DA <- function(da_res, tag, fdr_cutoff = 0.1, celltype_col = "celltype") {
  if (is.null(da_res)) {
    return(NULL)
  }
  da_res %>%
    mutate(is_sig = !is.na(SpatialFDR) & SpatialFDR < fdr_cutoff) %>%
    group_by(.data[[celltype_col]]) %>%
    summarise(
      total_nhoods = n(),
      n_sig = sum(is_sig),
      n_up = sum(is_sig & logFC > 0),
      n_down = sum(is_sig & logFC < 0),
      mean_logFC = mean(logFC, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    rename(celltype = !!celltype_col) %>%
    mutate(
      pct_sig = round(n_sig / total_nhoods * 100, 1),
      comparison = tag,
      direction = case_when(n_up > n_down ~ "Up", n_down > n_up ~ "Down", TRUE ~ "Mixed")
    ) %>%
    arrange(desc(n_sig))
}

seu <- load_np_epi_da_seurat(cfg)
message("Sample distribution:")
print(table(seu$group, seu$sample))

sce <- as.SingleCellExperiment(seu, assay = "RNA")
reduc_use <- if (cfg$reduc_use %in% Reductions(seu)) cfg$reduc_use else "pca"
emb <- Embeddings(seu, reduc_use)[, seq_len(min(cfg$milo_d, ncol(Embeddings(seu, reduc_use)))), drop = FALSE]
reducedDim(sce, "MILODIM") <- emb
if ("umap" %in% Reductions(seu)) {
  reducedDim(sce, "UMAP") <- Embeddings(seu, "umap")
}

milo <- Milo(sce)
d <- ncol(reducedDim(milo, "MILODIM"))
milo <- buildGraph(milo, k = cfg$milo_k, d = d, reduced.dim = "MILODIM")
milo <- makeNhoods(
  milo, prop = cfg$milo_prop, k = cfg$milo_k, d = d,
  refined = TRUE, refinement_scheme = "graph", reduced_dims = "MILODIM"
)
milo <- countCells(milo, meta.data = as.data.frame(colData(milo)), samples = "sample")
milo <- calcNhoodDistance(milo, d = d, reduced.dim = "MILODIM")
milo <- buildNhoodGraph(milo)
qs::qsave(milo, file.path(out_dir, "milo_object.qs"))

design.df <- as.data.frame(colData(milo)) %>%
  distinct(sample, group) %>%
  mutate(group = factor(group, levels = cfg$group_levels)) %>%
  as.data.frame()
rownames(design.df) <- design.df$sample
design.df <- design.df[colnames(nhoodCounts(milo)), , drop = FALSE]
stopifnot(all(rownames(design.df) == colnames(nhoodCounts(milo))))

contrasts <- pairwise_contrasts(cfg)
da_results <- lapply(names(contrasts), function(tag) {
  run_DA_pairwise(milo, design.df, contrasts[[tag]], tag, out_dir, cfg$fdr_cutoff, cfg$logfc_cutoff, "celltype")
})
names(da_results) <- names(contrasts)

summary_all <- bind_rows(lapply(names(da_results), function(tag) summarise_DA(da_results[[tag]], tag, cfg$fdr_cutoff)))
write.csv(summary_all, file.path(out_dir, "DA_Summary_All.csv"), row.names = FALSE)

if (nrow(summary_all) > 0) {
  heatmap_data <- summary_all %>%
    select(celltype, comparison, mean_logFC) %>%
    pivot_wider(names_from = comparison, values_from = mean_logFC) %>%
    column_to_rownames("celltype") %>%
    as.matrix()
  heatmap_data[is.na(heatmap_data)] <- 0
  png(file.path(out_dir, "Heatmap_All_Comparisons.png"), width = 7, height = 9, units = "in", res = 300)
  pheatmap(
    heatmap_data, cluster_rows = TRUE, cluster_cols = FALSE,
    color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
    breaks = seq(-2, 2, length.out = 101),
    main = "Mean logFC by cell type (miloR)"
  )
  dev.off()

  p_bar <- summary_all %>%
    filter(n_sig > 0) %>%
    ggplot(aes(x = reorder(celltype, n_sig), y = n_sig, fill = direction)) +
    geom_col(width = 0.7) +
    facet_wrap(~comparison, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = c(Up = "#E41A1C", Down = "#377EB8", Mixed = "grey50")) +
    coord_flip() +
    labs(x = "Cell type", y = "# significant neighborhoods") +
    theme_bw(base_size = 10)
  ggsave(file.path(out_dir, "BarPlot_All_Comparisons.png"), p_bar, width = 10, height = 12, dpi = 300)
}

saveRDS(da_results, file.path(out_dir, "da_results_list.rds"))
message("Done. Results in: ", normalizePath(out_dir))
