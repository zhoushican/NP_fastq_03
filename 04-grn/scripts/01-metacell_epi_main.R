#### ---- NP epi_main metacell (harmony epithelial_keep) ---- ####
setwd("scripts")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

source("../R/np_epi_main_config.R")

cfg <- NP_EPI
prep_np_epi_dirs(cfg)

input_file <- cfg$input_qs
out_dir <- cfg$pyscenic_dir
resolutions <- cfg$resolutions
metacell_resolution <- cfg$metacell_resolution
celltype_col <- cfg$celltype_col
group_col <- cfg$group_col
cisdb_path <- file.path(
  cfg$cistarget_dir,
  "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
)

message("Loading epi_main: ", input_file)
stopifnot(file.exists(input_file))
stopifnot(file.exists(cisdb_path))

seu <- qs::qread(input_file)
DefaultAssay(seu) <- "RNA"
seu <- repair_epi_main_seurat(seu)
seu <- attach_umap_metadata(seu)
seu <- alias_celltype_group(seu)

if (!"counts" %in% SeuratObject::Layers(seu[["RNA"]])) {
  stop("RNA counts layer missing in epi_main object.")
}

qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))
message("Saved working Seurat object: ", ncol(seu), " cells")

seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
seu <- ScaleData(seu)
seu <- RunPCA(seu, npcs = 50)

#### ---- step1: overclustering ---- ####
npcs <- 30
seu <- FindNeighbors(seu, reduction = "pca", dims = 1:npcs, k.param = 20)
seu <- FindClusters(seu, resolution = resolutions)

#### ---- step2: visualize resolution choice ---- ####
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
    title = "A  Cells per metacell across resolutions (epi_main)",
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

ggsave(
  file.path(out_dir, "metacell_violin_bar.png"),
  p_violin / p_bar,
  width = 6,
  height = 6,
  units = "in",
  dpi = 300
)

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
    merge(centers, cell_counts, by = "cluster", all.x = TRUE, sort = FALSE)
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
    labs(title = paste0("Resolution ", r), x = "UMAP 1", y = "UMAP 2") +
    coord_equal() +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8)
    )
})

ggsave(
  file.path(out_dir, "metacell_umap_by_resolution.png"),
  patchwork::wrap_plots(p_umap_list, ncol = 3),
  width = 12,
  height = 5.5,
  units = "in",
  dpi = 300
)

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
  ggplot(df, aes(x = resolution, y = purity, fill = resolution)) +
    geom_violin(trim = FALSE, scale = "width", color = "black", linewidth = 0.25, alpha = 0.9) +
    geom_boxplot(width = 0.13, outlier.shape = NA, fill = "white", color = "black", linewidth = 0.25) +
    geom_jitter(width = 0.08, height = 0, size = 0.55, alpha = 0.35, color = "black") +
    scale_fill_grey(start = 0.85, end = 0.45) +
    labs(title = title_text, x = "Resolution", y = "Purity (1 - normalized entropy)") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(size = 12, face = "bold", hjust = 0),
      legend.position = "none"
    )
}

ggsave(
  file.path(out_dir, "metacell_purity.png"),
  plot_purity_violin(purity_celltype_df, paste0("A  Metacell purity by ", celltype_col)) /
    plot_purity_violin(purity_group_df, paste0("B  Metacell purity by ", group_col)),
  width = 6,
  height = 6,
  units = "in",
  dpi = 300
)

#### ---- step3: aggregate metacells ---- ####
counts <- SeuratObject::LayerData(seu, layer = "counts")
manifest_rows <- list()

if (isTRUE(cfg$metacell_within_sample_parent)) {
  message("Building metacells within each sample_id × parent stratum")
  sample_col <- cfg$sample_col
  parent_col <- cfg$celltype_col
  min_stratum <- cfg$min_cells_per_stratum
  loc_res <- cfg$stratum_resolution
  meta <- seu@meta.data
  meta$cell <- rownames(meta)
  meta$stratum <- paste(meta[[sample_col]], meta[[parent_col]], sep = "||")
  stratum_cells <- split(meta$cell, meta$stratum)

  meta_counts_list <- list()
  for (stratum in sort(names(stratum_cells))) {
    cells <- stratum_cells[[stratum]]
    n_cells <- length(cells)
    parts <- strsplit(stratum, "\\|\\|", fixed = FALSE)[[1]]
    sid <- parts[1]
    parent <- parts[2]
    if (n_cells < min_stratum) {
      message("  skip ", stratum, " (n=", n_cells, " < ", min_stratum, ")")
      manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
        sample_id = sid,
        epithelial_parent_final = parent,
        n_cells = n_cells,
        n_metacells = 0L,
        status = "skipped_low_n",
        stringsAsFactors = FALSE
      )
      next
    }
    sub <- subset(seu, cells = cells)
    sub <- NormalizeData(sub, verbose = FALSE)
    n_hvg <- min(2000L, max(500L, nrow(sub) - 1L))
    sub <- FindVariableFeatures(sub, nfeatures = n_hvg, verbose = FALSE)
    sub <- ScaleData(sub, verbose = FALSE)
    npcs <- min(20L, ncol(sub) - 1L, length(VariableFeatures(sub)))
    if (npcs < 5L) {
      message("  skip ", stratum, " (npcs=", npcs, ")")
      next
    }
    sub <- RunPCA(sub, npcs = npcs, verbose = FALSE)
    sub <- FindNeighbors(sub, dims = 1:npcs, verbose = FALSE)
    sub <- FindClusters(sub, resolution = loc_res, verbose = FALSE)
    Idents(sub) <- "seurat_clusters"
    mcells <- CellsByIdentities(sub)
    sub_counts <- SeuratObject::LayerData(sub, layer = "counts")
    n_mc <- 0L
    for (cl in names(mcells)) {
      mc_cells <- mcells[[cl]]
      if (length(mc_cells) < 3L) next
      mc_name <- paste0("mc_", sid, "_", parent, "_", cl)
      meta_counts_list[[mc_name]] <- Matrix::rowSums(sub_counts[, mc_cells, drop = FALSE])
      n_mc <- n_mc + 1L
    }
    manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
      sample_id = sid,
      epithelial_parent_final = parent,
      n_cells = n_cells,
      n_metacells = n_mc,
      status = if (n_mc > 0L) "ok" else "no_metacell",
      stringsAsFactors = FALSE
    )
    message("  ", stratum, ": ", n_cells, " cells -> ", n_mc, " metacells")
  }
  if (!length(meta_counts_list)) {
    stop("No metacells produced in any sample×parent stratum.")
  }
  meta_counts <- do.call(cbind, meta_counts_list)
  colnames(meta_counts) <- names(meta_counts_list)
} else {
  res_col <- paste0("RNA_snn_res.", metacell_resolution)
  stopifnot(res_col %in% colnames(seu[[]]))
  Idents(seu) <- res_col
  metacells <- CellsByIdentities(seu)
  names(metacells) <- paste0("metacell_", names(metacells))
  message("Metacells at resolution ", metacell_resolution, ": ", length(metacells))
  print(head(sort(sapply(metacells, length), decreasing = TRUE)))
  meta_counts <- sapply(metacells, function(x) {
    rowSums(counts[, x, drop = FALSE])
  })
  colnames(meta_counts) <- names(metacells)
}

#### ---- step4: pySCENIC input matrix ---- ####
meta_counts <- t(meta_counts)

min_expr_in_metacells <- 3
expr_in_metacells <- colSums(meta_counts > 0)
meta_counts <- meta_counts[, expr_in_metacells >= min_expr_in_metacells, drop = FALSE]

cisdb <- arrow::read_feather(cisdb_path)
cisdb_genes <- colnames(cisdb)
meta_counts <- meta_counts[, colnames(meta_counts) %in% cisdb_genes, drop = FALSE]

if (length(manifest_rows)) {
  manifest <- do.call(rbind, manifest_rows)
  utils::write.table(
    manifest,
    file.path(out_dir, "metacell_stratum_manifest.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}

write.csv(meta_counts, file.path(out_dir, "metacell_counts.csv"), row.names = TRUE)
qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))

message("Wrote metacell_counts.csv: ", nrow(meta_counts), " metacells x ", ncol(meta_counts), " genes")
message("Output: ", normalizePath(out_dir))
