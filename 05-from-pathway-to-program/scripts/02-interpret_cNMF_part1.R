#!/usr/bin/env Rscript
## cNMF program usage: violin by group, variance decomposition, group x celltype heatmap.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(magrittr)
  library(ggrepel)
})

setwd("scripts")
source("../R/np_epi_program_config.R")
source("../R/plot_group_celltype_heatmap.R")
source("../R/variance_decompose.R")

cfg <- np_epi_program_config()
cnmf_dir <- prep_program_out_dir("cnmf", cfg)
input_dir <- prep_program_out_dir("cnmf_input", cfg)

usage_file <- file.path(cnmf_dir, "usage.csv")
spectra_file <- file.path(cnmf_dir, "spectra_tpm.csv")
if (!file.exists(usage_file)) {
  stop("Missing ", usage_file, ". Run scripts/01-run_cNMF_np.py first.")
}

seu <- load_np_epi_program_seurat(cfg)

usage <- read.csv(usage_file, header = TRUE, row.names = 1, check.names = FALSE)
spectra_tpm <- read.csv(spectra_file, header = TRUE, row.names = 1, check.names = FALSE)
colnames(usage) <- paste0("cnmf_", seq_len(ncol(usage)))
colnames(spectra_tpm) <- paste0("cnmf_", seq_len(ncol(spectra_tpm)))

common <- intersect(rownames(usage), colnames(seu))
usage <- usage[common, , drop = FALSE]
seu <- seu[, common]

seu[["cnmf"]] <- CreateDimReducObject(
  embeddings = as.matrix(usage),
  loadings = as.matrix(spectra_tpm),
  key = "cnmf_",
  assay = DefaultAssay(seu)
)

for (col in colnames(usage)) {
  vec <- usage[, col]
  names(vec) <- rownames(usage)
  seu <- AddMetaData(seu, vec, col.name = col)
}

data_vln <- as.data.frame(usage) %>%
  mutate(group = seu$group[match(rownames(.), colnames(seu))]) %>%
  pivot_longer(
    cols = dplyr::all_of(colnames(usage)),
    names_to = "program",
    values_to = "usage"
  )
data_vln$group <- factor(data_vln$group, levels = cfg$group_levels)
data_vln$program <- factor(data_vln$program, levels = colnames(usage))

p_vln <- ggplot(data_vln, aes(x = group, y = usage, fill = group)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.3) +
  facet_wrap(~program, ncol = 4) +
  scale_fill_brewer(palette = "Set2") +
  theme_classic() +
  labs(x = "np_endotype", y = "Program usage", title = "cNMF program usage by group") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 9)
  )

ggsave(
  file.path(cnmf_dir, "cnmf_usage_violin_by_group.png"),
  p_vln,
  width = 12,
  height = 10,
  units = "in",
  dpi = 300,
  bg = "white"
)

vd_res <- VarDecompose(
  usage,
  seu@meta.data,
  vd.vars = c("group", "celltype"),
  cores = 1
)
write.table(vd_res, file.path(cnmf_dir, "variance_decomposition.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

p_vd <- ggplot(vd_res, aes(x = group, y = celltype)) +
  geom_point(size = 2, shape = 21, fill = "lightblue", color = "black") +
  geom_text_repel(aes(label = gene), size = 3, max.overlaps = 15) +
  theme_linedraw() +
  labs(
    x = "Fraction of Variance Explained by Group (np_endotype)",
    y = "Fraction of Variance Explained by Cell Type"
  )
ggsave(file.path(cnmf_dir, "variance_decomposition.png"), p_vd, width = 5, height = 5, dpi = 300)

meta <- data.frame(
  celltype = seu$celltype,
  group = seu$group,
  row.names = colnames(seu)
)
p_hm <- plot_group_celltype_heatmap(
  as.matrix(usage),
  meta,
  value_name = "usage",
  facet_ncol = min(4L, length(unique(meta$celltype)))
)
ggsave(
  file.path(cnmf_dir, "cnmf_usage_heatmap_group_celltype.png"),
  p_hm,
  width = 14,
  height = 5,
  dpi = 300,
  bg = "white"
)

qs::qsave(list(seu = seu, usage = usage, vd_res = vd_res), file.path(cnmf_dir, "interpret_part1.qs"))
cat("Done: interpret cNMF part1 ->", cnmf_dir, "\n")
