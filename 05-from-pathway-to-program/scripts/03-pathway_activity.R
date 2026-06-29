#### ---- Setup ---- ####
setwd("scripts")
library(decoupleR)
library(ggplot2)
library(dplyr)
library(Seurat)
library(magrittr)

output_dir <- "../data/ifnb_pbmc_pathway_activity"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

net_data <- "../data/progeny_net.rds"
if (file.exists(net_data)) {
  net <- readRDS(net_data)
} else {
  net <- decoupleR::get_progeny(organism = "human", top = 500)
  saveRDS(net, file = net_data)
}
head(net)

#### ---- Load data ---- ####
output_dir <- "../data/ifnb_pbmc_cNMF"

counts <- Matrix::readMM("../data/ifnb_pbmc/counts.mtx.gz")
feat <- readLines("../data/ifnb_pbmc/genes.tsv.gz")
metadata <- read.table("../data/ifnb_pbmc/metadata.tsv.gz", header = TRUE, sep = "\t")
head(metadata)
rownames(counts) <- feat
colnames(counts) <- rownames(metadata)

seu <- CreateSeuratObject(counts, meta.data = metadata)
seu[["umap"]] <- CreateDimReducObject(
  embeddings = as.matrix(metadata[, c("umap_1", "umap_2")]),
  key = "umap_",
  assay = "RNA"
)
seu

#### ---- 推断通路活性 ---- ####

seu <- NormalizeData(seu)
mat <- LayerData(seu, layer = "data")

acts <- decoupleR::run_mlm(
  mat = mat,
  net = net,
  .source = "source",
  .target = "target",
  .mor = "weight",
  minsize = 5
)
head(acts)

acts_mat <- acts %>%
  select(source, condition, score) %>%
  tidyr::pivot_wider(names_from = source, values_from = score)
head(acts_mat)

rn <- acts_mat$condition
acts_mat <- as.matrix(acts_mat[, -1])
rownames(acts_mat) <- rn
acts_mat <- t(acts_mat)
dim(acts_mat)

seu[["pathway_activity"]] <- CreateAssayObject(data = acts_mat)
seu

DefaultAssay(seu) <- "pathway_activity"
p <- FeaturePlot(seu, reduction = "umap", features = rownames(acts_mat), split.by = "group")
fn <- file.path(output_dir, "pathway_activity_umap.png")
ggsave(fn, p, width = 6, height = 3 * nrow(acts_mat), units = "in", dpi = 300, limitsize = FALSE)


#### ---- Heatmap ---- ####
celltypes <- setdiff(unique(seu$celltype), "Mono/Mk Doublets")
acts_mat_t <- t(acts_mat)
pathway_cols <- colnames(acts_mat_t)

data_plot <- as.data.frame(acts_mat_t) %>%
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
ggsave(fn, p, width = 12, height = 4, units = "in", dpi = 300, bg = "white")
