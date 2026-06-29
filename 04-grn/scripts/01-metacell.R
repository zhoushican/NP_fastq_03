#### ---- Setup ---- ####
setwd("scripts")
library(Seurat)
library(ggplot2)

in_dir <- "../data/ifnb_pbmc"
out_dir <- "../data/ifnb_pbmc_pyscenic"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#### ---- Load data ---- ####
counts <- Matrix::readMM(file.path(in_dir, "counts.mtx.gz"))
genes <- readLines(file.path(in_dir, "genes.tsv.gz"))
barcodes <- readLines(file.path(in_dir, "barcodes.tsv.gz"))
metadata <- read.table(file.path(in_dir, "metadata.tsv.gz"),
  header = TRUE, row.names = 1, sep = "\t"
)
rownames(counts) <- genes
colnames(counts) <- barcodes

seu <- CreateSeuratObject(counts = counts, meta.data = metadata)
coords <- FetchData(seu, vars = c("umap_1", "umap_2"))
coords <- as.matrix(coords)
seu[["umap"]] <- CreateDimReducObject(embeddings = coords)

qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))


## meta cell
seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
seu <- ScaleData(seu)
seu <- RunPCA(seu, npcs = 50)
ElbowPlot(seu, ndims = 50)

#### ---- step1 ---- ####
## step1: overclustering (过度聚类)
npcs <- 30
seu <- FindNeighbors(seu, reduction = "pca", dims = 1:npcs, k.param = 20)

resolutions <- c(10, 20, 30, 40, 50)
seu <- FindClusters(seu, resolution = resolutions)

#### ---- step2 ---- ####
## step2: viz overclustering results for choosing a resolution (选择合适的聚类分辨率)
# 1. violin plot: x resolution, y number of cells in each cluster (metacell)
# 2. bar plot: x resolution, y number of clusters
cluster_cols <- paste0("RNA_snn_res.", resolutions)
stopifnot(all(cluster_cols %in% colnames(seu[[]])))

cluster_size_df <- do.call(
  rbind,
  lapply(seq_along(cluster_cols), function(i) {
    tbl <- table(seu[[cluster_cols[i]]][, 1])
    data.frame(
      resolution = factor(resolutions[i], levels = resolutions),
      cluster = names(tbl),
      n_cells = as.integer(tbl),
      stringsAsFactors = FALSE
    )
  })
)

cluster_count_df <- aggregate(cluster ~ resolution, data = cluster_size_df, FUN = length)
colnames(cluster_count_df)[2] <- "n_clusters"

nature_theme <- theme_classic(base_size = 11) +
  theme(
    axis.title = element_text(size = 11, face = "plain", color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(color = "black", linewidth = 0.3),
    panel.border = element_blank(),
    legend.position = "none",
    plot.title = element_text(size = 12, face = "bold", hjust = 0)
  )

p_violin <- ggplot(cluster_size_df, aes(x = resolution, y = n_cells, fill = resolution)) +
  geom_violin(trim = FALSE, scale = "width", color = "black", linewidth = 0.25, alpha = 0.9) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", color = "black", linewidth = 0.25) +
  geom_jitter(width = 0.08, height = 0, size = 0.55, alpha = 0.4, color = "black") +
  geom_hline(yintercept = 0, color = "blue", linewidth = 0.3, linetype = "dashed") +
  scale_fill_grey(start = 0.85, end = 0.45) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    title = "A  Cells per metacell across resolutions",
    x = "Resolution",
    y = "Cells per metacell"
  ) +
  nature_theme

p_bar <- ggplot(cluster_count_df, aes(x = resolution, y = n_clusters)) +
  geom_col(width = 0.7, fill = "#4D4D4D", color = "black", linewidth = 0.25) +
  geom_text(aes(label = n_clusters), vjust = -0.4, size = 3.2, color = "black") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "B  Number of clusters by resolution",
    x = "Resolution",
    y = "Number of clusters"
  ) +
  nature_theme

p <- p_violin / p_bar
plot_path <- file.path(out_dir, "metacell_violin_bar.png")
ggsave(plot_path, p, width = 6, height = 6, units = "in", dpi = 300)

##
## 3. umap plot:
## bg: data: single cells, x umap_1, y umap_2, 2d density
## fg: data: center of metacells, x umap_1, y umap_2, color in by number of cells in the metacell
## no facet; combine a list of per-resolution plots
umap_df <- FetchData(seu, vars = c("umap_1", "umap_2"))
umap_df$cell <- rownames(umap_df)

metacell_center_df <- do.call(
  rbind,
  lapply(seq_along(cluster_cols), function(i) {
    resolution_value <- resolutions[i]
    cluster_vec <- as.character(seu[[cluster_cols[i]]][, 1])
    tmp <- data.frame(
      umap_1 = umap_df$umap_1,
      umap_2 = umap_df$umap_2,
      cluster = cluster_vec
    )
    centers <- aggregate(cbind(umap_1, umap_2) ~ cluster, data = tmp, FUN = mean)
    centers$cluster <- as.character(centers$cluster)
    centers$resolution <- factor(resolution_value, levels = resolutions)
    cell_counts <- subset(
      cluster_size_df,
      resolution == factor(resolution_value, levels = resolutions),
      select = c("cluster", "n_cells")
    )
    cell_counts$cluster <- as.character(cell_counts$cluster)
    centers <- merge(centers, cell_counts, by = "cluster", all.x = TRUE, sort = FALSE)
    centers
  })
)

p_umap_list <- lapply(resolutions, function(r) {
  center_sub <- subset(metacell_center_df, resolution == factor(r, levels = resolutions))
  q99 <- unname(stats::quantile(center_sub$n_cells, probs = 0.99, na.rm = TRUE))
  min_val <- min(center_sub$n_cells, na.rm = TRUE)
  if (!is.finite(q99) || q99 <= min_val) {
    q99 <- min_val + 1e-6
  }

  ggplot() +
    stat_density_2d(
      data = umap_df,
      mapping = aes(x = umap_1, y = umap_2, fill = after_stat(level)),
      geom = "polygon",
      bins = 14,
      contour = TRUE,
      alpha = 0.55,
      color = NA
    ) +
    scale_fill_gradient(low = "grey98", high = "black", guide = "none") +
    geom_point(
      data = center_sub,
      mapping = aes(x = umap_1, y = umap_2, color = n_cells),
      size = 0.5,
      alpha = 0.95
    ) +
    scale_color_viridis_c(
      option = "D",
      end = 0.95,
      limits = c(min_val, q99),
      oob = scales::squish,
      name = paste0("Cells/metacell\n(res=", r, ", q99)")
    ) +
    labs(
      title = paste0("Resolution ", r),
      x = "UMAP 1",
      y = "UMAP 2"
    ) +
    coord_equal() +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8)
    )
})

p_umap_metacell <- patchwork::wrap_plots(p_umap_list, ncol = 3)

ggsave(
  filename = file.path(out_dir, "metacell_umap_by_resolution.png"),
  plot = p_umap_metacell,
  width = 12,
  height = 5.5,
  units = "in",
  dpi = 300
)

##
## 4. meta cell purity
## purity = 1 - normalized entropy of category distribution in the metacell
## calculate purity on 'celltype' and 'group'
## violin plot: x is resolution, y is purity
## plot1: celltype; plot2: group
meta_df <- seu@meta.data
celltype_col <- "celltype"
group_col <- "group"

calc_purity_by_metacell <- function(cluster_col, anno_col, resolution_value) {
  cluster_vec <- as.character(seu[[cluster_col]][, 1])
  anno_vec <- as.character(seu[[anno_col]][, 1])
  tbl <- table(cluster_vec, anno_vec)
  k <- ncol(tbl)

  entropy_vec <- apply(tbl, 1, function(x) {
    p <- x / sum(x)
    p <- p[p > 0]
    -sum(p * log2(p))
  })

  max_entropy <- log2(k)
  purity_vec <- if (is.finite(max_entropy) && max_entropy > 0) {
    1 - (entropy_vec / max_entropy)
  } else {
    rep(1, length(entropy_vec))
  }

  data.frame(
    resolution = factor(resolution_value, levels = resolutions),
    metacell = names(entropy_vec),
    purity = as.numeric(purity_vec),
    stringsAsFactors = FALSE
  )
}

purity_celltype_df <- do.call(
  rbind,
  lapply(seq_along(cluster_cols), function(i) {
    calc_purity_by_metacell(cluster_cols[i], celltype_col, resolutions[i])
  })
)

purity_group_df <- do.call(
  rbind,
  lapply(seq_along(cluster_cols), function(i) {
    calc_purity_by_metacell(cluster_cols[i], group_col, resolutions[i])
  })
)

plot_purity_violin <- function(df, title_text) {
  ggplot(df, aes_string(x = "resolution", y = "purity", fill = "resolution")) +
    geom_violin(trim = FALSE, scale = "width", color = "black", linewidth = 0.25, alpha = 0.9) +
    geom_boxplot(width = 0.13, outlier.shape = NA, fill = "white", color = "black", linewidth = 0.25) +
    geom_jitter(width = 0.08, height = 0, size = 0.55, alpha = 0.35, color = "black") +
    scale_fill_grey(start = 0.85, end = 0.45) +
    labs(
      title = title_text,
      x = "Resolution",
      y = "Purity (1 - normalized entropy)"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(size = 12, face = "bold", hjust = 0),
      axis.title = element_text(size = 11, color = "black"),
      axis.text = element_text(size = 10, color = "black"),
      legend.position = "none"
    )
}

p_purity_celltype <- plot_purity_violin(purity_celltype_df, "A  Metacell purity by celltype")
p_purity_group <- plot_purity_violin(purity_group_df, "B  Metacell purity by group")
p_purity <- p_purity_celltype / p_purity_group

ggsave(
  filename = file.path(out_dir, "metacell_purity.png"),
  plot = p_purity,
  width = 6,
  height = 6,
  units = "in",
  dpi = 300
)

#### ---- step3 ---- ####
## step 3: make metacell
Idents(seu) <- "RNA_snn_res.50"
metacells <- CellsByIdentities(seu)
names(metacells) <- paste0("metacell_", names(metacells))

head(sort(sapply(metacells, length), decreasing = TRUE))

counts <- LayerData(seu, layer = "counts")
meta_counts <- sapply(metacells, function(x) {
  rowSums(counts[, x, drop = FALSE])
})

dim(meta_counts)
colnames(meta_counts) <- names(metacells)
meta_counts[1:5, 1:5]

#### ---- step4 ---- ####
## step 4: prepare input for pyscenic
## matrix: rows are metacells, columns are genes
meta_counts <- t(meta_counts)
dim(meta_counts)
meta_counts[1:5, 1:5]

## filter unexpressed genes (过滤低表达基因)
min_expr_in_metacells <- 3
expr_in_metacells <- colSums(meta_counts > 0)
meta_counts <- meta_counts[, expr_in_metacells >= min_expr_in_metacells]
dim(meta_counts)
meta_counts[1:5, 1:5]

## filter genes not in cistarget database (neccessary for pyscenic)
## (过滤不在cistarget数据库中的基因)
## (2.2) 过滤不在cisTargetDB中的基因(必须要做)
cisdb_path <- "../data/cistarget/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
cisdb <- arrow::read_feather(cisdb_path)
dim(cisdb)
cisdb[1:5, 1:5]

cisdb_genes <- colnames(cisdb)
meta_counts <- meta_counts[, colnames(meta_counts) %in% cisdb_genes]
dim(meta_counts)
meta_counts[1:5, 1:5]

## save the data
write.csv(meta_counts, file.path(out_dir, "metacell_counts.csv"), row.names = TRUE)
