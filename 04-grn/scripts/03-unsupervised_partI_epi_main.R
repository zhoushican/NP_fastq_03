## 核心问题：如何归纳regulon的类型？

# 思路1: 按照转录活性聚类
# 思路2：按照调控网络聚类
# 聚类：(1)距离；(2)聚类算法

#### ---- setup (NP epi_main) ---- ####
setwd("scripts")
library(magrittr)
library(dplyr)
library(Seurat)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)

source("../R/np_epi_main_config.R")
prep_np_epi_dirs(NP_EPI)

# 计算Connection Specificity Index (CSI)
CSI <- function(pccMat, r1, r2) {
  delta <- pccMat[r1, r2]
  r.others <- setdiff(colnames(pccMat), c(r1, r2))
  N <- sum(pccMat[r1, r.others] < delta) + sum(pccMat[r2, r.others] < delta)
  M <- length(r.others) * 2
  return(N / M)
}

#### ---- 按照转录活性聚类 ---- ####
input_dir <- NP_EPI$pyscenic_dir
out_dir <- file.path(NP_EPI$after_pyscenic_dir, "3.1-unsupervised_partI")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ras_mat <- qs::qread(file.path(input_dir, "regulon_activity_score.qs"))
dim(ras_mat) # 行为细胞，列为regulon
ras_mat[1:5, 1:5]

pcc_mat <- cor(ras_mat) # 对列计算相关性
pcc_mat[1:5, 1:5]
png(
  file.path(out_dir, "pcc_mat.png"),
  width = 6, height = 5.3, units = "in", res = 300
)
Heatmap(
  pcc_mat,
  show_row_names = FALSE,
  show_column_names = FALSE,
  name = "PCC"
)
dev.off()


## dist: 1-cis.mat
d <- as.dist(1 - pcc_mat)
column_dend <- hclust(d, method = "ward.D2")

png(
  file.path(out_dir, "pcc_mat_ward.D2_dend.png"),
  width = 6, height = 5.3, units = "in", res = 300
)
Heatmap(pcc_mat,
  name = "PCC",
  show_row_names = FALSE, show_column_names = FALSE,
  cluster_columns = column_dend, cluster_rows = column_dend
)
dev.off()

## CSI: connection specificity index
csi_mat <- pbapply::pblapply(rownames(pcc_mat), function(i) sapply(colnames(pcc_mat), function(j) CSI(pcc_mat, i, j)))
csi_mat <- do.call(rbind, csi_mat)
rownames(csi_mat) <- rownames(pcc_mat)
png(
  file.path(out_dir, "csi_mat.png"),
  width = 6, height = 5.3, units = "in", res = 300
)
Heatmap(
  csi_mat,
  show_row_names = FALSE,
  show_column_names = FALSE,
  name = "CSI"
)
dev.off()

## dist: 1-cis.mat
d <- as.dist(1 - csi_mat)
h_methods <- c(
  "ward.D2",
  "single",
  "complete",
  "average",
  "mcquitty",
  "median",
  "centroid"
)
for (m_name in h_methods) {
  column_dend <- hclust(d, method = m_name)
  col_range <- c(0.7, 1)
  col_fun <- circlize::colorRamp2(col_range, c("#E3D9D3", "#5A0B0F"))

  ht <- Heatmap(csi_mat,
    name = "CSI", column_title = m_name, column_title_side = "top",
    col = col_fun,
    show_row_names = FALSE, show_column_names = FALSE,
    cluster_columns = column_dend, cluster_rows = column_dend,
    column_split = 5, row_split = 5
  )
  png(
    file.path(out_dir, paste0("csi_mat_", m_name, "_dend.png")),
    width = 6, height = 5.3, units = "in", res = 300
  )
  draw(ht)
  dev.off()
}

#### ---- 核心步骤：确定聚类结果 ---- ####
if (TRUE) {
  ## 确定层次聚类方法
  h_method <- "complete"
  ## 聚类数量
  K <- 40
  ## 是否在矩形旁标记cluster name
  is_label_clusters <- TRUE
  ## cluster过滤参数：
  ## 最小cluster size
  min_cluster_size <- 5
  ## 最小cluster内CSI平均值
  min_cluster_avg_csi <- 0.75

  column_dend <- hclust(d, method = h_method)
  col_range <- c(0.7, 1)
  col_fun <- circlize::colorRamp2(col_range, c("#E3D9D3", "#5A0B0F"))

  tree <- as.dendrogram(column_dend)
  cluster_id <- cutree(column_dend, k = K)[order.dendrogram(tree)]
  clusters <- names(table(cluster_id))
  avg_csi <- sapply(clusters, function(x) {
    regulons_use <- names(cluster_id)[cluster_id == x]
    sub_mat <- csi_mat[regulons_use, regulons_use]
    mean(sub_mat)
  })
  regulon_num <- table(cluster_id)
  clusters_by_avg_csi <- names(avg_csi)[avg_csi >= min_cluster_avg_csi]
  clusters_by_size <- names(regulon_num)[regulon_num >= min_cluster_size]
  filtered_clusters <- intersect(clusters_by_avg_csi, clusters_by_size)

  cluster_result <- data.frame(
    regulon = names(cluster_id),
    cluster = as.integer(cluster_id),
    cluster_size = as.integer(regulon_num[as.character(cluster_id)]),
    cluster_avg_csi = as.numeric(avg_csi[as.character(cluster_id)]),
    pass_filter = as.character(cluster_id) %in% filtered_clusters
  )
  write.table(
    cluster_result,
    file.path(out_dir, paste0("csi_", h_method, "_", K, "_clusters.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  ht <- Heatmap(csi_mat,
    name = "CSI",
    column_title = paste0("h_method = ", h_method, ", K = ", K),
    column_title_side = "top",
    col = col_fun,
    border = TRUE,
    show_row_names = FALSE, show_column_names = FALSE,
    cluster_columns = column_dend, cluster_rows = column_dend
  )
  png(
    file.path(out_dir, paste0("csi_mat_", h_method, "_", K, "_dend.png")),
    width = 6, height = 5.3, units = "in", res = 300
  )
  draw(ht)
  decorate_heatmap_body("CSI", {
    first_index <- function(l) which(l)[1]
    last_index <- function(l) {
      x <- which(l)
      x[length(x)]
    }

    if (length(filtered_clusters) > 0) {
      x1 <- sapply(filtered_clusters, function(x) first_index(cluster_id == x)) - 1
      x2 <- sapply(filtered_clusters, function(x) last_index(cluster_id == x))
      x1 <- x1 / length(cluster_id)
      x2 <- x2 / length(cluster_id)
      grid::grid.rect(
        x = x1, width = x2 - x1, y = 1 - x1, height = x1 - x2,
        hjust = 0, vjust = 0, default.units = "npc",
        gp = grid::gpar(fill = NA, col = "#FCB800", lwd = 2)
      )

      if (is_label_clusters) {
        label_x <- pmin(x2 + 0.005, 0.995)
        grid::grid.text(
          label = paste0("C", filtered_clusters),
          x = label_x,
          y = 1 - x1 - (x2 - x1) / 2,
          hjust = 0, vjust = 0.5, default.units = "npc",
          gp = grid::gpar(fontsize = 8, fontface = "bold", col = "black")
        )
      }
    }
  })
  dev.off()
}

### 解释聚类结果
if (TRUE) {
  regulon_clusters <- cluster_result %>%
    filter(pass_filter) %>%
    mutate(module = paste0("C", cluster))
  if (nrow(regulon_clusters) == 0) {
    stop("No regulon clusters passed the filters. Please lower min_cluster_size or min_cluster_avg_csi.")
  }

  module_id <- unique(regulon_clusters$module)
  ras_mat_avg <- lapply(module_id, function(module) {
    regulons_use <- regulon_clusters %>%
      filter(module == !!module) %>%
      pull(regulon)
    rowMeans(ras_mat[, regulons_use, drop = FALSE])
  }) %>% do.call(cbind, .)
  colnames(ras_mat_avg) <- module_id

  seu <- load_np_epi_seurat(file.path(input_dir, "seurat_object.qs"))
  cell_info <- FetchData(seu, vars = c("umap_1", "umap_2", "group"))
  stopifnot(all(rownames(cell_info) == rownames(ras_mat_avg)))
  cell_info <- cbind(cell_info, ras_mat_avg)

  p_list <- lapply(module_id, function(module) {
    data_use <- cell_info
    expression_color <- c("darkblue", "lightblue", "green", "yellow", "red")
    max_val <- quantile(data_use[[module]], 0.99, na.rm = TRUE)
    low_val <- quantile(data_use[[module]], 0.1, na.rm = TRUE)
    data_use$module_activity <- pmin(pmax(data_use[[module]], low_val), max_val)
    ggplot(data_use, aes(umap_1, umap_2, color = module_activity)) +
      geom_point(size = 0.05) +
      theme_bw(base_size = 15) +
      ggtitle(module) +
      facet_wrap(~group) +
      scale_color_gradientn(name = NULL, colors = expression_color) +
      theme(
        legend.position = "right",
        legend.title = element_blank(),
        plot.title = element_text(hjust = .5, face = "bold", size = 20),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "black")
      )
  })

  plot_file <- file.path(out_dir, "regulon_mean_activity_by_clusters.png")
  n_col <- 4
  n_row <- ceiling(length(p_list) / n_col)
  p <- cowplot::plot_grid(plotlist = p_list, ncol = n_col)
  ggsave(plot_file, p, width = 24, height = n_row * 4, units = "in", dpi = 600)
}
