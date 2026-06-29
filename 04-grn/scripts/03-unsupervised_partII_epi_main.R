#### ---- setup (NP epi_main) ---- ####
setwd("scripts")
library(dplyr)
library(ggplot2)
library(magrittr)

source("../R/np_epi_main_config.R")
prep_np_epi_dirs(NP_EPI)

input_dir <- NP_EPI$pyscenic_dir
out_dir <- file.path(NP_EPI$after_pyscenic_dir, "3.2-unsupervised_partII")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## 导入TF-target的调控信息
regulon_file <- file.path(input_dir, "regulon_list.rds")
regulon_list <- readRDS(regulon_file)
tf2target <- stack(regulon_list)
names(tf2target) <- c("target", "regulon")
tf2target$TF <- sub("(+)", "", tf2target$regulon, fixed = TRUE)
tf2target$id <- paste0(tf2target$TF, "-", tf2target$target)
head(tf2target)

## 导入TF-target的可信度 (valued by feature importance)
adj_file <- file.path(input_dir, "01-step1_adj.tsv")
adj <- data.table::fread(adj_file, sep = "\t", header = T)
head(adj)
adj$id <- paste0(adj$TF, "-", adj$target)
adj <- subset(adj, id %in% tf2target$id)

##
length(setdiff(tf2target$id, adj$id))
length(setdiff(adj$id, tf2target$id)) ## should be 0
head(setdiff(tf2target$id, adj$id))

## 合并调控信息和相关性信息
data_use <- left_join(adj, tf2target, by = c("id", "TF", "target"))
head(data_use)

summary(data_use$importance)
dim(data_use)
data_use <- subset(data_use, importance >= 1) # cut.off by importance
dim(data_use)

## 统计每个TF有多少个target
regulators <- data_use %>%
  group_by(TF) %>%
  summarise(num_target = n()) %>%
  arrange(desc(num_target)) %>%
  as.data.frame()
rownames(regulators) <- regulators$TF
head(regulators)

p <- ggplot(regulators, aes(num_target)) +
  geom_histogram(fill = "grey", color = "black") +
  geom_vline(xintercept = 100, linetype = "dashed") +
  xlab("Number of targets") +
  ylab("Number of TFs") +
  theme_linedraw()

plot_file <- file.path(out_dir, "num_target_histogram.png")
ggsave(plot_file, p, width = 3, height = 2, units = "in", dpi = 300)

#### ---- TF图聚类 ---- ####
## 建立TF之间的调控关系图
hub_genes <- regulators$TF ## TFs
edge_list <- data_use %>% subset(target %in% hub_genes & TF %in% hub_genes)
edge_igraph <- igraph::make_undirected_graph(
  edges = mapply(c, edge_list$TF, edge_list$target, SIMPLIFY = F) %>% Reduce(f = c)
)

## 降维：force directed layout
set.seed(1024)
fr_layout <- igraph::layout_with_fr(edge_igraph)
nodes_in_graph <- igraph::vertex_attr(edge_igraph)[[1]]
regulators[nodes_in_graph, "fr1"] <- fr_layout[, 1]
regulators[nodes_in_graph, "fr2"] <- fr_layout[, 2]
head(regulators)

edge_list$x_start <- regulators[edge_list$TF, "fr1"]
edge_list$y_start <- regulators[edge_list$TF, "fr2"]
edge_list$x_end <- regulators[edge_list$target, "fr1"]
edge_list$y_end <- regulators[edge_list$target, "fr2"]

## 图聚类
## Louvain算法
set.seed(1024)
resolutions <- c(0.4, 0.8, 1.2)

for (res in resolutions) {
  clusters <- igraph::cluster_louvain(edge_igraph, resolution = res)
  regulators[clusters$names, paste0("Louvain_", res)] <- LETTERS[clusters$membership]
}

head(regulators)

## 可视化图聚类结果
source("../R/network_plot.R")

for (res in resolutions) {
  regulators$cluster <- regulators[[paste0("Louvain_", res)]] # 可视化必须的
  if (res > 1) {
    p <- RegNetVis(regulators, edge_list, size.by = "num_target", topN = 3)
  } else {
    p <- RegNetVis(regulators, edge_list, size.by = "num_target", topN = 5)
  }
  p <- p + ggtitle(paste0("Resolution: ", res))
  plot_file <- file.path(
    out_dir,
    paste0("tf_network_louvain_cluster_res_", res, ".png")
  )
  ggsave(plot_file, p,
    bg = "white",
    width = 6, height = 5, units = "in", dpi = 300
  )
}

## 保存聚类结果
regulator_file <- file.path(out_dir, "regulon_tf_graph_louvain.tsv")
write.table(regulators, regulator_file,
  sep = "\t", row.names = FALSE, quote = FALSE
)
