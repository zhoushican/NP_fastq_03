# 扰动scRNA-seq数据的核心问题：
# - 哪一类细胞受到的扰动最大？ (关键细胞)
# - 哪些pathway发生了改变？ (细胞表型-分子表型)
# - 哪一类转录因子响应了扰动因素，介导了转录组重塑？ (关键分子-分子表型)
# - 某些pathway发生变化背后的关键转录因子是什么？ (分子机制)
# - 扰动因素是否影响了细胞通信？ (Ecosystem)
#
# 扰动(treatment) -> 信号转导(sensor) -> 转录因子(TFs) ->
# 转录组变化(target genes) -> 功能变化(pathways)
#
# 具体到课程中的数据 Data: PBMC (ctrl vs IFNB simulated)
# 可分析的问题：
# 1. 受到IFNB影响最大的PBMC细胞类型是什么（扰动变量作用的细胞靶点）?
# 2. 哪些TF驱动了IFNB simulated PBMC的转录组变化（扰动变量作用的分子靶点）?
# 3. 哪些TF驱动了哪些细胞类型的什么样的变化（分子靶点的潜在机制）?

#### ---- Setup ---- ####
setwd("scripts")
library(magrittr)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(Seurat)
library(transport)
library(patchwork)
library(ggsci)
library(qs)
library(pbapply)

source("../R/plot_utils.R")
source("../R/themes.R")
source("../R/np_epi_main_config.R")

cfg <- get_np_epi_config()
NP_EPI <- cfg
prep_np_epi_dirs(cfg)

input_dir <- cfg$pyscenic_dir
input_seurat_file <- get_np_epi_seurat_file(cfg)
input_regulon_activity_file <- file.path(input_dir, "regulon_activity_score.qs")

out_dir <- file.path(cfg$after_pyscenic_dir, "4.1-hypothesis_driven_partI")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

set.seed(123)

#### ---- Q1: NP vs Control 扰动响应最大的上皮 level2 是什么？ ---- ####

seu <- load_np_epi_seurat(input_seurat_file, cfg)

seu <- NormalizeData(seu)
DefaultAssay(seu) <- "RNA"
seu <- FindVariableFeatures(seu, nfeatures = 2000)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, features = VariableFeatures(seu), verbose = FALSE)

celltypes <- sort(unique(seu$celltype))
seu$celltype <- factor(seu$celltype, levels = celltypes)
seu$group <- factor(seu$group, levels = sort(unique(seu$group)))
ct_colors <- ggsci::pal_d3("category20")(length(celltypes))
names(ct_colors) <- celltypes

contrast_celltypes <- function(meta, cfg) {
  keep <- meta %>%
    count(celltype, group, name = "n") %>%
    tidyr::pivot_wider(names_from = group, values_from = n, values_fill = 0)
  required <- c(cfg$condition_ctrl, cfg$condition_case)
  keep <- keep[, c("celltype", intersect(required, colnames(keep))), drop = FALSE]
  keep$celltype[rowSums(keep[, required, drop = FALSE] > 0) == length(required)]
}

#### ---- Q1.0 先检查细胞丰度的变化 ---- ####

p <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "celltype",
  split.by = "group",
  label = TRUE,
  label.size = 3
) &
  scale_color_manual(values = ct_colors) &
  theme_bw() &
  theme(axis.title = element_blank(), plot.title = element_blank())

plot_file <- file.path(out_dir, "umap_celltype_split_by_group.png")
ggsave(plot_file, p, bg = "white", width = 8, height = 4, units = "in", dpi = 300)

p <- AlluviaPlot(seu@meta.data, by = "group", fill = "celltype") +
  scale_fill_manual(values = ct_colors)
plot_file <- file.path(out_dir, "alluvia_group_by_celltype.png")
ggsave(plot_file, p, bg = "white", width = 4, height = 4, units = "in", dpi = 300)

#### ---- Q1.1 方法1：差异基因数量 ---- ####

seu$new.group <- paste0(seu$celltype, "_", seu$group)
Idents(seu) <- "new.group"

seu_ds <- subset(seu, downsample = 200)
celltypes <- contrast_celltypes(seu_ds@meta.data, cfg)

DEGs <- lapply(celltypes, function(ct) {
  ident.1 <- paste0(ct, "_", cfg$condition_case)
  ident.2 <- paste0(ct, "_", cfg$condition_ctrl)
  degs <- FindMarkers(seu_ds, ident.1 = ident.1, ident.2 = ident.2)
  degs$gene <- rownames(degs)
  degs$celltype <- ct
  degs
}) %>%
  do.call(rbind, .)

DEGs_stat <- DEGs %>%
  filter(p_val_adj < 1e-3) %>%
  filter(abs(avg_log2FC) > log2(1.5)) %>%
  group_by(celltype) %>%
  reframe(
    num.up.genes = sum(avg_log2FC > 0),
    num.dn.genes = sum(avg_log2FC < 0)
  ) %>%
  pivot_longer(
    cols = c(num.up.genes, num.dn.genes),
    names_to = "type",
    values_to = "num"
  ) %>%
  mutate(type = recode(type, "num.up.genes" = "up", "num.dn.genes" = "down"))

DEGs_stat <- DEGs_stat %>%
  arrange(desc(num)) %>%
  mutate(celltype = factor(celltype, levels = unique(celltype)))

p <- ggplot(DEGs_stat, aes(celltype, num, fill = type)) +
  geom_col() +
  labs(x = NULL, y = "Number of DEGs") +
  theme_graphpad() +
  Seurat::RotatedAxis() +
  theme(
    plot.title = element_blank(),
    legend.position = c(1, 1),
    legend.justification = c(1, 1),
    legend.title = element_blank(),
    legend.text = element_text(size = 13)
  )

plot_file <- file.path(out_dir, "num_degs_by_celltype.png")
ggsave(plot_file, p, bg = "white", width = 5, height = 4, units = "in", dpi = 300)

#### ---- Q1.2 方法2：PCA空间距离（基于转录组） ---- ####
## 基于最优传输(OT): Wasserstein距离

coords <- Embeddings(seu_ds, reduction = "pca")
coords <- coords[, 1:20, drop = FALSE]

cell_info <- FetchData(seu_ds, vars = c("group", "celltype"))
stopifnot(all(rownames(cell_info) == rownames(coords)))
cell_info <- cbind(coords, cell_info)

results <- lapply(celltypes, function(ct) {
  points_1 <- cell_info %>%
    filter(celltype == ct & group == cfg$condition_ctrl) %>%
    select(1:20)
  points_2 <- cell_info %>%
    filter(celltype == ct & group == cfg$condition_case) %>%
    select(1:20)

  w1 <- rep(1 / nrow(points_1), nrow(points_1))
  w2 <- rep(1 / nrow(points_2), nrow(points_2))
  dist1 <- wpp(coordinates = points_1, mass = w1)
  dist2 <- wpp(coordinates = points_2, mass = w2)
  d1 <- wasserstein(a = dist1, b = dist2, p = 1)
  d2 <- wasserstein(a = dist2, b = dist1, p = 1)

  data.frame(celltype = ct, d = (d1 + d2) / 2)
}) %>%
  do.call(rbind, .)

data_plot <- results %>%
  arrange(desc(d)) %>%
  mutate(celltype = factor(celltype, levels = celltype))

p <- ggplot(data_plot, aes(celltype, d, fill = celltype)) +
  geom_col() +
  scale_fill_manual(values = ct_colors) +
  labs(x = NULL, y = "Wasserstein distance") +
  theme_graphpad() +
  Seurat::RotatedAxis() +
  Seurat::NoLegend()

plot_file <- file.path(out_dir, "wasserstein_distance_pca_by_celltype.png")
ggsave(plot_file, p, bg = "white", width = 5, height = 4, units = "in", dpi = 300)

## bootstrap：估计 Wasserstein 距离分布
bootstrap_wasserstein <- function(ct, B = 100, prop = 0.8, ndim = 20) {
  points_1_all <- cell_info %>%
    filter(celltype == ct & group == cfg$condition_ctrl) %>%
    select(1:ndim)
  points_2_all <- cell_info %>%
    filter(celltype == ct & group == cfg$condition_case) %>%
    select(1:ndim)
  n1 <- nrow(points_1_all)
  n2 <- nrow(points_2_all)
  if (n1 < 5 || n2 < 5) {
    return(NULL)
  }

  get_resample_idx <- function(n, prop) {
    sample(seq_len(n), size = floor(n * prop), replace = FALSE)
  }

  replicate(B, {
    idx1 <- get_resample_idx(n1, prop)
    idx2 <- get_resample_idx(n2, prop)

    points_1 <- points_1_all[idx1, , drop = FALSE]
    points_2 <- points_2_all[idx2, , drop = FALSE]

    w1 <- rep(1 / nrow(points_1), nrow(points_1))
    w2 <- rep(1 / nrow(points_2), nrow(points_2))

    dist1 <- wpp(points_1, mass = w1)
    dist2 <- wpp(points_2, mass = w2)

    d1 <- wasserstein(dist1, dist2, p = 1)
    d2 <- wasserstein(dist2, dist1, p = 1)
    (d1 + d2) / 2
  }) %>%
    as.data.frame() %>%
    pivot_longer(cols = everything(), names_to = NULL, values_to = "d") %>%
    mutate(celltype = ct)
}

results_boot <- pbapply::pblapply(celltypes, bootstrap_wasserstein, B = 100)
results_boot <- bind_rows(results_boot)

results_grouped <- results_boot %>%
  group_by(celltype) %>%
  reframe(d = mean(d)) %>%
  arrange(desc(d))

results_boot <- results_boot %>%
  mutate(celltype = factor(celltype, levels = results_grouped$celltype))

p <- ggplot(results_boot, aes(celltype, d, fill = celltype)) +
  geom_violin(scale = "width") +
  scale_fill_manual(values = ct_colors) +
  labs(x = NULL, y = "Wasserstein distance") +
  theme_graphpad() +
  Seurat::RotatedAxis() +
  Seurat::NoLegend()

plot_file <- file.path(out_dir, "wasserstein_distance_pca_by_celltype_bootstrap_violin.png")
ggsave(plot_file, p, bg = "white", width = 5, height = 4, units = "in", dpi = 300)

#### ---- Q1.3 方法3：PCA空间距离（基于regulon活性） ---- ####

ras_mat <- qs::qread(input_regulon_activity_file)
seu[["RAS"]] <- CreateAssayObject(data = t(ras_mat))
DefaultAssay(seu) <- "RAS"
seu <- ScaleData(seu)

seu <- RunPCA(
  object = seu,
  features = rownames(seu),
  reduction.name = "pca.ras"
)

p <- DimPlot(seu, reduction = "pca.ras", group.by = "celltype", split.by = "group") &
  scale_color_manual(values = ct_colors) &
  theme_bw() &
  labs(x = "PC_1", y = "PC_2") &
  theme(plot.title = element_blank())

plot_file <- file.path(out_dir, "pca_ras_celltype_split_by_group.png")
ggsave(plot_file, p, bg = "white", width = 8, height = 4, units = "in", dpi = 300)

seu <- RunUMAP(
  object = seu,
  features = rownames(seu),
  metric = "correlation",
  reduction.name = "umap.ras"
)

p <- DimPlot(seu, reduction = "umap.ras", group.by = "celltype", split.by = "group") &
  scale_color_manual(values = ct_colors) &
  theme_bw() &
  labs(x = "UMAP_1", y = "UMAP_2") &
  theme(plot.title = element_blank())

plot_file <- file.path(out_dir, "umap_ras_celltype_split_by_group.png")
ggsave(plot_file, p, bg = "white", width = 8, height = 4, units = "in", dpi = 300)

Idents(seu) <- "new.group"
seu_ds <- subset(seu, downsample = 200)

p <- ElbowPlot(seu, reduction = "pca.ras")
plot_file <- file.path(out_dir, "elbowplot_pca_ras.png")
ggsave(plot_file, p, bg = "white", width = 5, height = 4, units = "in", dpi = 300)

coords <- Embeddings(seu_ds, reduction = "pca.ras")
coords <- coords[, 1:10, drop = FALSE]

cell_info <- FetchData(seu_ds, vars = c("group", "celltype"))
stopifnot(all(rownames(cell_info) == rownames(coords)))
cell_info <- cbind(coords, cell_info)

celltypes <- contrast_celltypes(cell_info, cfg)
results_boot <- pbapply::pblapply(celltypes, bootstrap_wasserstein, B = 100, ndim = 10)
results_boot <- bind_rows(results_boot)

results_grouped <- results_boot %>%
  group_by(celltype) %>%
  reframe(d = mean(d)) %>%
  arrange(desc(d))

results_boot <- results_boot %>%
  mutate(celltype = factor(celltype, levels = results_grouped$celltype))

p <- ggplot(results_boot, aes(celltype, d, fill = celltype)) +
  geom_violin(scale = "width") +
  scale_fill_manual(values = ct_colors) +
  labs(x = NULL, y = "Wasserstein distance") +
  theme_graphpad() +
  RotatedAxis() +
  NoLegend()

plot_file <- file.path(out_dir, "wasserstein_distance_pca_ras_by_celltype_bootstrap_violin.png")
ggsave(plot_file, p, bg = "white", width = 5, height = 4, units = "in", dpi = 300)


#### ---- 结论 ---- ####
# 1. 对IFNB刺激反应最敏感的细胞类型为：
#    - CD14+ Mono（单核细胞）
#    - Mono/Mk Doublets（可能为双细胞混合）
#    - DC（树突状细胞）
#    - CD16+ Mono
#    这些细胞的Wasserstein距离最大，表明其在IFNB处理后发生了最
#    显著的转录组重构，是响应最强烈的“关键细胞类型”。
#
# 2. 中等响应细胞包括：
#    - pDC（浆细胞样树突状细胞）
#    - Eryth（红细胞）
#    - T activated（活化T细胞）
#    这些细胞对干扰素有部分应答，但明显弱于单核细胞类。
#
# 3. 响应较弱的细胞有：
#    B cells、NK cells、CD8/CD4 T cells、Megakaryocytes（Mk）等。
#    此类细胞的Wasserstein距离较小，说明其在IFNB刺激下转录组变化
#    较小，可能不是主要靶细胞。
#
# 生物学解释：
# - IFNB属于I型干扰素，主要诱发抗病毒免疫反应，尤其作用于先天免
#   疫细胞（如单核细胞、树突细胞）。T细胞和B细胞作为适应性免疫成
#   分，对初始IFNB刺激响应较弱较为合理。
#
# 有趣现象：
# - CD14 Mono对IFNB刺激的响应强于CD16 Mono。
# - Eryth（红细胞）表现出中等水平的响应。
