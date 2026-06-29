## 理解cnmf programs从两个方面入手
## 1. programs的activity pattern （表达模式）
## 2. programs中的high rank genes的功能 （特征基因的功能）
## part1旨在解决1，part2旨在解决2
setwd("scripts")
library(Seurat)
library(ggplot2)
library(magrittr)
library(dplyr)

#### ---- Load data ---- ####
output_dir <- "../data/ifnb_pbmc_cNMF"

counts <- Matrix::readMM("../data/ifnb_pbmc/counts.mtx.gz")
feat <- readLines("../data/ifnb_pbmc/genes.tsv.gz")
metadata <- read.table("../data/ifnb_pbmc/metadata.tsv.gz", header = TRUE, sep = "\t")
head(metadata)
rownames(counts) <- feat
colnames(counts) <- rownames(metadata)

seu <- CreateSeuratObject(counts, meta.data = metadata)
seu

## import cNMF results
usage <- read.csv("../data/ifnb_pbmc_cNMF/usage.csv", header = TRUE, row.names = 1)
spectra_tpm <- read.csv("../data/ifnb_pbmc_cNMF/spectra_tpm.csv", header = TRUE, row.names = 1)

colnames(usage) <- paste0("cnmf_", 1:ncol(usage))
colnames(spectra_tpm) <- paste0("cnmf_", 1:ncol(spectra_tpm))
head(usage)
head(spectra_tpm)

seu[["cnmf"]] <- CreateDimReducObject(
  embeddings = as.matrix(usage),
  loadings = as.matrix(spectra_tpm),
  key = "cnmf_",
  assay = "RNA"
)

seu[["umap"]] <- CreateDimReducObject(
  embeddings = as.matrix(metadata[, c("umap_1", "umap_2")]),
  key = "umap_",
  assay = "RNA"
)

p <- FeaturePlot(seu, reduction = "umap", features = colnames(usage), split.by = "group")
fn <- paste0(output_dir, "/cnmf_usage.png")
ggsave(fn, p, width = 6, height = 3 * ncol(usage), units = "in", dpi = 300, limitsize = FALSE)

#### ---- 方差分解 ---- ####
source("../R/variance_decompose.R")

vd_res <- VarDecompose(usage, seu@meta.data, vd.vars = c("group", "celltype"), cores = 1)
head(vd_res)

## plot vd_res
p <- ggplot(vd_res, aes(x = group, y = celltype)) +
  geom_point(size = 2, shape = 21, fill = "lightblue", color = "black") +
  ggrepel::geom_text_repel(aes(label = gene), size = 3, max.overlaps = 10) +
  theme_linedraw() +
  labs(
    x = "Fraction of Variance Explained by Group",
    y = "Fraction of Variance Explained by Cell Type"
  )
fn <- file.path(output_dir, "variance_decomposition.png")
ggsave(fn, p, width = 4, height = 4, units = "in", dpi = 300)


#### ---- Heatmap ---- ####
celltypes <- setdiff(unique(seu$celltype), "Mono/Mk Doublets")
program_cols <- colnames(usage)

data_plot <- as.data.frame(usage) %>%
  mutate(
    celltype = seu$celltype[match(rownames(.), colnames(seu))],
    group = seu$group[match(rownames(.), colnames(seu))]
  ) %>%
  filter(celltype %in% celltypes) %>%
  group_by(group, celltype) %>%
  summarise(across(all_of(program_cols), mean), .groups = "drop") %>%
  tidyr::pivot_longer(
    cols = all_of(program_cols),
    names_to = "program",
    values_to = "usage"
  )

data_plot$program <- factor(data_plot$program, levels = program_cols)
data_plot$celltype <- factor(data_plot$celltype, levels = celltypes)

colors <- rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu"))
colors_use <- grDevices::colorRampPalette(colors = colors)(100)

p <- ggplot(data_plot, aes(x = group, y = program, fill = usage)) +
  geom_tile(color = "white") +
  facet_wrap(~celltype, nrow = 1) +
  scale_fill_gradientn(colors = colors_use) +
  theme_classic() +
  labs(x = "", y = "", fill = "Program\nusage") +
  Seurat::RotatedAxis() +
  theme(
    strip.text.x = element_text(size = 8),
    strip.background = element_blank()
  )

fn <- file.path(output_dir, "usage_heatmap.png")
ggsave(fn, p, width = 12, height = 4, units = "in", dpi = 300, bg = "white")
