#!/usr/bin/env Rscript
## KEGG metabolism signatures via VISION (optional; requires GMT file).

suppressPackageStartupMessages({
  library(VISION)
  library(ggplot2)
  library(dplyr)
  library(Seurat)
  library(magrittr)
  library(qs)
})

setwd("scripts")
source("../R/np_epi_program_config.R")
source("../R/plot_group_celltype_heatmap.R")

cfg <- np_epi_program_config()
gmt_file <- cfg$metabolism_gmt

if (!file.exists(gmt_file)) {
  cat(
    "Skip metabolism: GMT not found at\n  ",
    gmt_file,
    "\nPlace KEGG_metabolism_nc.gmt under 05-from-pathway-to-program/data/signatures/ and re-run.\n",
    sep = ""
  )
  quit(status = 0)
}

out_dir <- prep_program_out_dir("metabolism", cfg)
seu <- load_np_epi_program_seurat(cfg)

input_mat <- LayerData(seu, layer = "counts")
umi <- Matrix::colSums(input_mat)
scaled_counts <- Matrix::t(Matrix::t(input_mat) / umi) * stats::median(umi)

vis <- VISION(scaled_counts, signatures = gmt_file)
options(mc.cores = min(8L, parallel::detectCores()))
vis <- calcSignatureScores(vis)
sig_scores <- t(vis@SigScores)
colnames(sig_scores) <- colnames(scaled_counts)

seu[["metabolism_activity"]] <- CreateAssayObject(data = sig_scores)

meta <- data.frame(
  celltype = seu$celltype,
  group = seu$group,
  row.names = colnames(seu)
)
sig_scores_t <- t(sig_scores)
p_hm <- plot_group_celltype_heatmap(
  sig_scores_t,
  meta,
  value_name = "activity",
  facet_ncol = min(4L, length(unique(meta$celltype)))
)
ggsave(
  file.path(out_dir, "metabolism_heatmap_group_celltype.png"),
  p_hm,
  width = 16,
  height = 12,
  dpi = 300,
  bg = "white"
)

qs::qsave(list(seu = seu, sig_scores = sig_scores), file.path(out_dir, "metabolism_activity.qs"))
cat("Done: metabolism activity ->", out_dir, "\n")
