#!/usr/bin/env Rscript
## PROGENy pathway activity via decoupleR (mlm) on NP epithelial_keep.

suppressPackageStartupMessages({
  library(decoupleR)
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
out_dir <- prep_program_out_dir("pathway", cfg)

if (file.exists(cfg$progeny_rds)) {
  net <- readRDS(cfg$progeny_rds)
} else {
  dir.create(dirname(cfg$progeny_rds), recursive = TRUE, showWarnings = FALSE)
  net <- decoupleR::get_progeny(organism = "human", top = 500)
  saveRDS(net, file = cfg$progeny_rds)
}

seu <- load_np_epi_program_seurat(cfg)
seu <- NormalizeData(seu, verbose = FALSE)

pathway_method <- tolower(Sys.getenv("PATHWAY_METHOD", "wmean"))
max_genes <- as.integer(Sys.getenv("PATHWAY_MAX_GENES", "3000"))
if (max_genes > 0L) {
  seu <- FindVariableFeatures(seu, nfeatures = max_genes, verbose = FALSE)
  mat <- LayerData(seu, layer = "data")[VariableFeatures(seu), , drop = FALSE]
} else {
  mat <- LayerData(seu, layer = "data")
}

run_fn <- switch(
  pathway_method,
  mlm = decoupleR::run_mlm,
  wmean = decoupleR::run_wmean,
  stop("PATHWAY_METHOD must be 'mlm' or 'wmean', got: ", pathway_method)
)
cat(
  "decoupleR method:", pathway_method,
  "cells:", ncol(seu),
  "genes:", nrow(mat), "\n"
)

acts_cache <- file.path(out_dir, "progeny_acts_raw.csv")
if (file.exists(acts_cache) && Sys.getenv("PATHWAY_FORCE", "") != "1") {
  cat("Loading cached PROGENy scores:", acts_cache, "\n")
  acts <- read.csv(acts_cache, check.names = FALSE)
} else {
  acts <- run_fn(
    mat = mat,
    net = net,
    .source = "source",
    .target = "target",
    .mor = "weight",
    minsize = 5
  )
  write.csv(acts, acts_cache, row.names = FALSE)
}

if ("statistic" %in% colnames(acts)) {
  acts <- acts %>%
    dplyr::filter(.data$statistic %in% c("norm_wmean", "wmean", "score")) %>%
    dplyr::group_by(.data$source, .data$condition) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup()
}

acts_mat <- acts %>%
  dplyr::select(source, condition, score) %>%
  dplyr::distinct(source, condition, .keep_all = TRUE) %>%
  tidyr::pivot_wider(names_from = source, values_from = score)

rn <- acts_mat$condition
acts_mat <- as.matrix(acts_mat[, -1, drop = FALSE])
mode(acts_mat) <- "numeric"
rownames(acts_mat) <- rn
acts_mat <- t(acts_mat)

seu[["pathway_activity"]] <- CreateAssayObject(data = acts_mat)
DefaultAssay(seu) <- "pathway_activity"

umap_max_cells <- as.integer(Sys.getenv("PATHWAY_UMAP_MAX_CELLS", "8000"))
if (ncol(seu) > umap_max_cells) {
  set.seed(42)
  seu_plot <- subset(seu, cells = sample(colnames(seu), umap_max_cells))
} else {
  seu_plot <- seu
}

p <- FeaturePlot(
  seu_plot,
  reduction = cfg$umap_key,
  features = rownames(acts_mat),
  ncol = 4
)
ggsave(
  file.path(out_dir, "progeny_umap.png"),
  p,
  width = 14,
  height = 3 * ceiling(nrow(acts_mat) / 4),
  units = "in",
  dpi = 300,
  limitsize = FALSE
)

focus_pw <- intersect(rownames(acts_mat), cfg$focus_pathways)
if (length(focus_pw) > 0) {
  p_split <- FeaturePlot(
    seu_plot,
    reduction = cfg$umap_key,
    features = focus_pw,
    split.by = "group",
    ncol = length(levels(seu_plot$group))
  )
  ggsave(
    file.path(out_dir, "progeny_umap_focus_split_by_group.png"),
    p_split,
    width = 4 * length(levels(seu_plot$group)),
    height = 4 * length(focus_pw),
    units = "in",
    dpi = 300,
    limitsize = FALSE
  )
}

meta <- data.frame(
  celltype = seu$celltype,
  group = seu$group,
  row.names = colnames(seu)
)
acts_mat_t <- t(acts_mat)
p_hm <- plot_group_celltype_heatmap(
  acts_mat_t,
  meta,
  value_name = "activity",
  facet_ncol = min(4L, length(unique(meta$celltype)))
)
ggsave(
  file.path(out_dir, "progeny_heatmap_group_celltype.png"),
  p_hm,
  width = 14,
  height = 5,
  dpi = 300,
  bg = "white"
)

focus <- cfg$focus_celltypes
if (length(focus) > 0) {
  focus <- intersect(focus, unique(meta$celltype))
  meta_f <- meta[meta$celltype %in% focus, , drop = FALSE]
  acts_f <- acts_mat_t[rownames(meta_f), , drop = FALSE]
  p_focus <- plot_group_celltype_heatmap(
    acts_f,
    meta_f,
    value_name = "activity",
    facet_ncol = length(focus)
  )
  ggsave(
    file.path(out_dir, "progeny_heatmap_focus_celltypes.png"),
    p_focus,
    width = 3 * length(focus) + 4,
    height = 5,
    dpi = 300,
    bg = "white"
  )
}

write.table(
  as.data.frame(acts_mat),
  file.path(out_dir, "progeny_scores_by_cell.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

qs::qsave(list(seu = seu, acts = acts), file.path(out_dir, "pathway_activity.qs"))
cat("Done: pathway activity ->", out_dir, "\n")
