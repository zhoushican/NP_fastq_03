## 回顾：靶细胞已经锁定(髓系细胞)，潜在分子表型已经锁定(氧化磷酸化通路)，开始锁机制
## Q1: 受到IFNB影响最大的PBMC细胞类型是什么？
## A1: 髓系细胞，包括CD14+ Mono，DC，CD16+ Mono

## Q2: 哪些pathway发生了改变？
## A2: 符合预期的通路：干扰素通路（在所有细胞类型中最强激活）
## 预料之外的结果：氧化磷酸化通路（在髓系细胞，尤其是CD14 Mono, CD16 Mono和DC中被抑制）

# 下一个问题：
# 上游 | 哪一个关键分子调控了氧化磷酸化？
# 下游 | 为什么氧化磷酸化被抑制（氧化磷酸化被抑制的生物学功能）？

# 干湿结合的地方：
# 1. 证明变化（正交实验证据）
# 2. 找关键分子（转录因子）

#### ---- Setup ---- ####
setwd("scripts")
library(Seurat)
library(dplyr)
library(magrittr)
library(ggplot2)
source("../R/themes.R")

out_dir <- "../data/ifnb_pbmc_after_pyscenic/4.3-hypothesis_driven_partIII"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#### ---- 筛选TF: 1. 相关性入手 ---- ####
ras_mat <- qs::qread("../data/ifnb_pbmc_pyscenic/regulon_activity_score.qs")
seu <- qs::qread("../data/ifnb_pbmc_after_pyscenic/4.2-hypothesis_driven_partII/seurat_object.qs")

cor_res <- cor(
  seu$Oxidative_phosphorylation,
  ras_mat
)
cor_res <- cor_res[1, ]
data_use <- data.frame(
  regulon = sub("(+)", "", names(cor_res), fixed = TRUE),
  PCC = cor_res
)
data_use <- data_use %>%
  arrange(desc(PCC)) %>%
  mutate(rank = 1:nrow(.))

topN <- 5
data_plot <- rbind(
  head(data_use, topN),
  tail(data_use, topN)
)
data_plot <- data_plot %>%
  arrange(rank) %>%
  mutate(regulon = factor(regulon, levels = regulon))

p <- ggplot(data_plot, aes(regulon, PCC)) +
  geom_col(color = "black", fill = "lightblue") +
  xlab(NULL) +
  ggtitle("Oxidative phosphorylation") +
  coord_flip() +
  theme_general()
fn <- file.path(out_dir, "Oxidative_phosphorylation_TF_correlation.png")
ggsave(fn, p, width = 4, height = 4, units = "in", dpi = 300)


#### ---- 筛选TF: 2. 加入调控信息 ---- ####
## 通路基因集和regulon的基因重合比例
gsea_res_df <- read.table("../data/ifnb_pbmc_after_pyscenic/4.2-hypothesis_driven_partII/gsea_res.tsv", header = TRUE, sep = "\t")
gs <- gsea_res_df %>%
  filter(ID == "Oxidative_phosphorylation") %>%
  pull(core_enrichment)
gs <- strsplit(gs, split = "/") %>% unlist()
gs

regulons <- readRDS("../data/ifnb_pbmc_pyscenic/regulon_list.rds")

n_overlaps <- sapply(regulons, function(xx) {
  intersect(gs, xx) %>% length()
})

data_use2 <- data.frame(
  regulon = sub("(+)", "", names(n_overlaps), fixed = TRUE),
  n_overlaps = n_overlaps,
  regulon_size = sapply(regulons, length)
)
data_use2 <- data_use2 %>% mutate(frac_of_hits = n_overlaps / regulon_size)
head(data_use2)

## 综合两个指标进行筛选
data_plot <- left_join(data_use, data_use2, by = "regulon")
arrange(data_plot, n_overlaps)
regulons_label <- c("ILF2", "BCLAF1")
data_label <- data_plot %>% filter(regulon %in% regulons_label)

p <- ggplot(data_plot %>% filter(n_overlaps > 0), aes(PCC, n_overlaps, size = frac_of_hits)) +
  geom_point(shape = 21, color = "black", fill = "lightblue", stroke = .5) +
  ggrepel::geom_text_repel(data = data_label, mapping = aes(label = regulon), show.legend = FALSE, size = 4) +
  labs(
    y = "Number of overlapped targets",
    size = "Frac. of hits"
  ) +
  theme_general()
fn <- file.path(out_dir, "Oxidative_phosphorylation_TF_screen.png")
ggsave(fn, p, width = 5, height = 4, units = "in", dpi = 300)


#### ---- 验证关键分子 ---- ####
## 当然是数据层面
seu <- NormalizeData(seu)
seu[["Regulon"]] <- CreateAssayObject(data = t(ras_mat))

n_celltypes <- length(unique(seu$celltype))

library(glue)
pathway_name <- "Oxidative_phosphorylation"
p <- VlnPlot(seu, features = pathway_name, group.by = "celltype", split.by = "group", pt.size = 0) +
  geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
  xlab(NULL) +
  ylab("Average expression")
fn <- file.path(out_dir, glue("{pathway_name}_VlnPlot.png"))
ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)

TF_show <- "ILF2"
p <- VlnPlot(seu, features = TF_show, group.by = "celltype", split.by = "group", pt.size = 0) +
  geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
  xlab(NULL)
fn <- file.path(out_dir, glue("{TF_show}_VlnPlot.png"))
ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)

p <- VlnPlot(seu, features = glue("{TF_show}(+)"), group.by = "celltype", split.by = "group", pt.size = 0) +
  geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
  xlab(NULL) +
  ylab("AUCell score")
fn <- file.path(out_dir, glue("{TF_show}(+)_VlnPlot.png"))
ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)

TF_show <- "BCLAF1"
p <- VlnPlot(seu, features = TF_show, group.by = "celltype", split.by = "group", pt.size = 0) +
  geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
  xlab(NULL) +
  ylab("Average expression")
fn <- file.path(out_dir, glue("{TF_show}_VlnPlot.png"))
ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)

p <- VlnPlot(seu, features = glue("{TF_show}(+)"), group.by = "celltype", split.by = "group", pt.size = 0) +
  geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
  xlab(NULL) +
  ylab("AUCell score")
fn <- file.path(out_dir, glue("{TF_show}(+)_VlnPlot.png"))
ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)

#### ---- 发表级的调控图 ---- ####
source("../R/network_plot.R")
source("../R/IO.R")
scenic <- LoadpySCENICOutput(
  regulon.gmt = "../data/ifnb_pbmc_pyscenic/02-step2_regulons.gmt",
  adj.mat.file = "../data/ifnb_pbmc_pyscenic/01-step1_adj.tsv"
)
head(scenic)

fc <- readRDS("../data/ifnb_pbmc_after_pyscenic/4.2-hypothesis_driven_partII/CD14_Mono_FC.rds")

if (TRUE) {
  tf_show <- c("ILF2", "BCLAF1")
  data_plot <- scenic %>%
    filter(TF %in% tf_show & target %in% gs)
  # plots parameters
  data <- data_plot
  edge_alpha <- 0.6
  edge_color <- "lightblue"
  color_palette <- c("grey", "orange")

  edges <- data[, c("TF", "target", "importance")]
  names(edges)[1:2] <- c("from", "to")
  edges <- edges %>%
    group_by(from) %>%
    arrange(desc(importance))
  targets_show_df <- edges
  targets_show <- data$target

  nodes <- data.frame(name = unique(union(edges$from, edges$to)))
  nodes$annot <- ifelse(nodes$name %in% unique(data$TF), "TF", "target")
  nodes$fc <- fc[nodes$name]

  g <- tbl_graph(nodes = nodes, edges = edges)

  lw_breaks <- quantile(edges$importance, c(.01, .5, .99))
  lw_ranges <- c(.3, 2)

  p <- ggraph(g, layout = "stress") +
    geom_edge_link(aes(width = importance), alpha = edge_alpha, color = edge_color) +
    geom_node_point(aes(filter = name %in% targets_show_df$to), size = 5, color = "black") +
    geom_node_point(aes(color = fc, size = annot)) +
    geom_node_text(aes(filter = annot == "TF" & name %notin% targets_show, label = name), size = 4, color = "black", repel = TRUE) +
    geom_node_text(aes(filter = annot == "TF" & name %in% targets_show, label = name), size = 4, color = "red", repel = TRUE) +
    geom_node_text(aes(filter = name %in% targets_show_df$to & name %notin% tf_show, label = name), size = 3, color = "red", repel = TRUE) +
    scale_color_gradientn(colors = c("blue", "white", "red"), limits = c(-2, 2)) +
    scale_size_manual(values = c(4, 10)) +
    scale_edge_width_continuous(breaks = lw_breaks, labels = round(lw_breaks, 1), range = lw_ranges) +
    guides(
      color = guide_legend(title = "log2FC", override.aes = list(size = 4, alpha = 1)),
      size = guide_legend(title = "")
    ) +
    labs(title = "Oxidative phosphorylation regulatory network") +
    theme_graph() +
    theme(plot.title = element_text(hjust = .5))
  fn <- file.path(out_dir, "Oxidative_phosphorylation_regulatory_network.png")
  ggsave(fn, p, width = 8, height = 5, units = "in", dpi = 300)
}

#### ---- 结论 ---- ####
# 在CD14 monocyte中

# `IFNB刺激后，ILF2的活性下降(数据支持)，氧化磷酸化被抑制(数据支持)`
# `氧化磷酸化通路的基因富集了ILF2调控的靶基因(相关性证据)`
# ILF2促进氧化磷酸化(文献支持) (扰动的证据，因果关系)
# PMID: 31908894 Figure 2 H446/H82细胞系(小细胞肺癌细胞系)
# 假说：`IFNB刺激导致的CD14 monocyte的氧化磷酸化被抑制可能是ILF2介导的`

# 问题：ILF2的活性为什么被抑制？
# 1. 转录层面的调控？翻译层面的调控？

# 分析的局限性：`这种方案无法筛选到氧化磷酸化通路的负调控因子`
