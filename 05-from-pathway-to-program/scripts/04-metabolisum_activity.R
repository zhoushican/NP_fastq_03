#### ---- Setup ---- ####
setwd("scripts")
library(VISION)
library(ggplot2)
library(dplyr)
library(Seurat)
library(magrittr)

gmt_file <- "../data/signatures/KEGG_metabolism_nc.gmt"
output_dir <- "../data/ifnb_pbmc_metabolism_activity"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

#### ---- Load data ---- ####

counts <- Matrix::readMM("../data/ifnb_pbmc/counts.mtx.gz")
feat <- readLines("../data/ifnb_pbmc/genes.tsv.gz")
metadata <- read.table("../data/ifnb_pbmc/metadata.tsv.gz", header = TRUE, sep = "\t")
rownames(counts) <- feat
colnames(counts) <- rownames(metadata)

seu <- CreateSeuratObject(counts, meta.data = metadata)
seu[["umap"]] <- CreateDimReducObject(
  embeddings = as.matrix(metadata[, c("umap_1", "umap_2")]),
  key = "umap_",
  assay = "RNA"
)
seu

#### ---- VISION score ---- ####
input_mat <- LayerData(seu, layer = "counts")
umi <- colSums(input_mat)
scaled_counts <- t(t(input_mat) / umi) * median(umi)
dim(scaled_counts)
vis <- Vision(scaled_counts, signatures = gmt_file)
options(mc.cores = 8)
vis <- calcSignatureScores(vis)
sig_scores <- t(vis@SigScores)
colnames(sig_scores) <- colnames(scaled_counts)
dim(sig_scores)

seu[["metabolism_activity"]] <- CreateAssayObject(data = sig_scores)
DefaultAssay(seu) <- "metabolism_activity"

#### ---- Heatmap ---- ####
celltypes <- setdiff(unique(seu$celltype), "Mono/Mk Doublets")
sig_scores_t <- t(sig_scores)
pathway_cols <- colnames(sig_scores_t)

data_plot <- as.data.frame(sig_scores_t) %>%
  mutate(
    celltype = seu$celltype[match(rownames(.), colnames(seu))],
    group = seu$group[match(rownames(.), colnames(seu))]
  ) %>%
  filter(celltype %in% celltypes) %>%
  group_by(group, celltype) %>%
  summarise(across(all_of(pathway_cols), mean), .groups = "drop") %>%
  tidyr::pivot_longer(
    cols = all_of(pathway_cols),
    names_to = "pathway",
    values_to = "activity"
  )

data_plot$pathway <- factor(data_plot$pathway, levels = pathway_cols)
data_plot$celltype <- factor(data_plot$celltype, levels = celltypes)

colors <- rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu"))
colors_use <- grDevices::colorRampPalette(colors = colors)(100)

p <- ggplot(data_plot, aes(x = group, y = pathway, fill = activity)) +
  geom_tile(color = "white") +
  facet_wrap(~celltype, nrow = 1) +
  scale_fill_gradientn(colors = colors_use) +
  theme_classic() +
  labs(x = "", y = "", fill = "Pathway\nactivity") +
  Seurat::RotatedAxis() +
  theme(
    strip.text.x = element_text(size = 8),
    strip.background = element_blank()
  )

fn <- file.path(output_dir, "pathway_activity_heatmap.png")
ggsave(fn, p, width = 16, height = 12, units = "in", dpi = 300, bg = "white")
