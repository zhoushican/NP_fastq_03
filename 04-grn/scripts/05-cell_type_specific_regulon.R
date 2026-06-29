## 只是最常见的场景：找到给定细胞类型（状态）最特异的TF

#### ---- Setup ---- ####
setwd("scripts")
library(Seurat)
library(glue)
library(magrittr)
library(ggplot2)
source("../R/themes.R")
source("../R/regulon_specificity.R")

out_dir <- "../data/ifnb_pbmc_after_pyscenic/5-cell_type_specific_regulon"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#### ---- Load data ---- ####
seu <- qs::qread("../data/ifnb_pbmc_pyscenic/seurat_object.qs")
ras_mat <- qs::qread("../data/ifnb_pbmc_pyscenic/regulon_activity_score.qs")
dim(ras_mat)

seu[["Regulon"]] <- CreateAssayObject(data = t(ras_mat))

#### ---- Main ---- ####
## calculate the regulon specificity matrix
ind_mat <- calIndMat(seu$celltype)
dim(ind_mat)
dim(ras_mat)
nrow(ras_mat) == nrow(ind_mat)

rss_mat <- calRSSMat(ras_mat, ind_mat)
rss_mat[1:5, 1:5]

for (ct in colnames(rss_mat)) {
  p <- PlotRegulonRank(rss_mat, ct)
  ct <- gsub("/", "_", ct)
  ct <- gsub(" ", "_", ct)
  fn <- file.path(out_dir, glue("regulon_rank_{ct}.png"))
  ggsave(fn, p, width = 3, height = 5, units = "in", dpi = 300)
}

## visualize the topN regulons for each cell type
topN <- 3
DefaultAssay(seu) <- "Regulon"
for (ct in colnames(rss_mat)) {
  p1 <- DimPlot2(seu, reduction = "umap", group.by = "celltype", group.highlight = ct) + theme_general()
  topN_regulons <- sort(rss_mat[, ct]) %>%
    tail(n = topN) %>%
    names()
  ct_name <- gsub("/", "_", ct)
  ct_name <- gsub(" ", "_", ct_name)
  for (regulon in topN_regulons) {
    p2 <- FeaturePlot(seu, reduction = "umap", features = regulon) + theme_general()
    p <- p1 + p2
    fn <- file.path(out_dir, glue("umap_{ct_name}_{regulon}.png"))
    ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)
  }
}

## Show the case
ct_show <- "NK"
regulon_show <- "GFI1(+)"
threshold <- 0.08
p1 <- DimPlot2(seu, reduction = "umap", group.by = "celltype", group.highlight = ct_show) + theme_general()
p2 <- DimPlot2(seu, reduction = "umap", regulon = regulon_show, threshold = threshold) + theme_general()
p <- p1 + p2
fn <- file.path(out_dir, glue("umap_highlight_{ct_show}_{regulon_show}.png"))
ggsave(fn, p, width = 7, height = 4, units = "in", dpi = 300)
