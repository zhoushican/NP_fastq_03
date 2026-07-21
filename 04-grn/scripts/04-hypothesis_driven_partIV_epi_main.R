## 让我们尝试另一个通路（干扰素通路）

#### ---- Setup ---- ####
setwd("scripts")
library(Seurat)
library(dplyr)
library(magrittr)
library(ggplot2)
library(stringr)
source("../R/themes.R")
source("../R/np_epi_main_config.R")

cfg <- get_np_epi_config()
NP_EPI <- cfg
partII_dir <- file.path(cfg$after_pyscenic_dir, "4.2-hypothesis_driven_partII")
out_dir <- file.path(cfg$after_pyscenic_dir, "4.4-hypothesis_driven_partIV")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#### ---- Load data ---- ####
ras_mat <- qs::qread(file.path(cfg$pyscenic_dir, "regulon_activity_score.qs"))
seu <- qs::qread(file.path(partII_dir, "seurat_object.qs"))
seu <- NormalizeData(seu)

gsea_res_df <- read.table(file.path(partII_dir, "gsea_res.tsv"), header = TRUE, sep = "\t")
focal_primary <- readLines(file.path(partII_dir, "focal_pathway.txt"), warn = FALSE)
secondary_pathway <- gsea_res_df %>%
  filter(ID != focal_primary, p.adjust < 0.05) %>%
  arrange(desc(abs(NES))) %>%
  slice(1) %>%
  pull(ID)
if (length(secondary_pathway) == 0 || is.na(secondary_pathway)) {
  secondary_pathway <- gsea_res_df %>%
    filter(NES < 0, ID != focal_primary) %>%
    arrange(NES) %>%
    slice(1) %>%
    pull(ID)
}
if (length(secondary_pathway) == 0 || is.na(secondary_pathway)) {
  secondary_pathway <- cfg$secondary_pathway_fallback
  message("Using fallback secondary pathway: ", secondary_pathway)
}
message("Secondary pathway for part IV: ", secondary_pathway)
pathway_col <- make.names(secondary_pathway)

gs <- gsea_res_df %>%
  filter(ID == secondary_pathway) %>%
  pull(core_enrichment)
if (length(gs) == 0 || is.na(gs)) {
  stopifnot(file.exists(cfg$hallmark_gmt))
  hallmark <- clusterProfiler::read.gmt(cfg$hallmark_gmt)
  hallmark$term <- sub("HALLMARK_", "", hallmark$term)
  hallmark$term <- stringr::str_to_title(stringr::str_to_lower(hallmark$term))
  gs <- hallmark %>%
    filter(term == secondary_pathway) %>%
    pull(gene)
}
gs <- strsplit(gs, split = "/") %>% unlist()
gs <- intersect(gs, rownames(seu))
if (length(gs) < 5) {
  stop("Too few genes (", length(gs), ") for secondary pathway: ", secondary_pathway)
}
gs

old_cols <- colnames(seu@meta.data)
seu <- AddModuleScore(seu, features = list(gs))
new_cols <- c(old_cols, pathway_col)
colnames(seu@meta.data) <- new_cols

cor_res <- cor(
  seu[[pathway_col, drop = TRUE]],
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
  ggtitle(secondary_pathway) +
  coord_flip() +
  theme_general()
fn <- file.path(out_dir, paste0(pathway_col, "_TF_correlation.png"))
ggsave(fn, p, width = 4, height = 4, units = "in", dpi = 300)

#### ---- 筛选TF: 2. 加入调控信息 ---- ####
## 通路基因集和regulon的基因重合比例
regulons <- readRDS(file.path(cfg$pyscenic_dir, "regulon_list.rds"))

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
data_label <- data_plot %>% filter(n_overlaps > 25)

data_plot$candidate <- data_plot$regulon %in% data_label$regulon
fn <- file.path(out_dir, paste0(pathway_col, "_TF_screen.tsv"))
write.table(data_plot, fn, sep = "\t", row.names = FALSE, quote = FALSE)

p <- ggplot(data_plot %>% filter(n_overlaps > 0), aes(PCC, n_overlaps, size = frac_of_hits)) +
  geom_point(shape = 21, color = "black", fill = "lightblue", stroke = .5) +
  ggrepel::geom_text_repel(data = data_label, mapping = aes(label = regulon), show.legend = F, size = 3.5) +
  labs(
    y = "Number of overlapped targets",
    size = "Frac. of hits"
  ) +
  theme_general()
fn <- file.path(out_dir, paste0(pathway_col, "_TF_screen.png"))
ggsave(fn, p, width = 5, height = 4, units = "in", dpi = 300)

## <干湿结合>
## 关键分子？
# 差异化
# 方案1：挑别人没做过的
# 方案2：Hub factors
# 方案3：Cell type specific的变化

####  ---- 关键TF: Hub factors ---- ####
## 导入TF-target的调控信息
tf2target <- clusterProfiler::read.gmt(file.path(cfg$pyscenic_dir, "02-step2_regulons.gmt"))
tf2target$TF <- sub("\\([0-9]+g\\)", "", tf2target$term)
colnames(tf2target)[1:2] <- c("regulon", "target")
tf2target$id <- paste0(tf2target$TF, "-", tf2target$target)
head(tf2target)

## 导入TF-target的可信度 (valued by feature importance)
adj <- data.table::fread(file.path(cfg$pyscenic_dir, "01-step1_adj.tsv"), sep = "\t", header = T)
head(adj)
adj$id <- paste0(adj$TF, "-", adj$target)
adj <- subset(adj, id %in% tf2target$id)

## 合并调控信息和相关性信息
data_use <- left_join(adj, tf2target, by = c("id", "TF", "target"))
data_use <- subset(data_use, importance >= 1) # cut.off by importance

data_use <- subset(data_use, TF %in% data_label$regulon)
data_use <- subset(data_use, target %in% data_label$regulon)
head(data_use)

## 统计每个TF有多少个target
regulators <- data_use %>%
  group_by(TF) %>%
  summarise(num_target = n()) %>%
  arrange(desc(num_target)) %>%
  as.data.frame()
rownames(regulators) <- regulators$TF
head(regulators)

regulators <- regulators %>%
  arrange(num_target) %>%
  mutate(TF = factor(TF, levels = TF))
p <- ggplot(regulators, aes(TF, num_target)) +
  geom_col(fill = "orange") +
  xlab(NULL) +
  ylab("Degree") +
  coord_flip() +
  theme_general()
fn <- file.path(out_dir, paste0(pathway_col, "_hub_TFs_screen.png"))
ggsave(fn, p, width = 4, height = 4, units = "in", dpi = 300)

####  ---- 关键TF: Cell type specific的变化 ---- ####
source("../R/variance_decompose.R")
vd_vars <- c("celltype", "group")
metadata <- seu@meta.data[, vd_vars]
vd_res <- VarDecompose(data = ras_mat, meta.data = metadata, vd.vars = vd_vars, cores = 5)
vd_res$regulon <- sub("(+)", "", vd_res$gene, fixed = TRUE)

data_final <- left_join(vd_res, data_plot, by = "regulon")
head(data_final)

p <- ggplot(data_final %>% filter(candidate), aes(celltype, group)) +
  geom_point(size = 5, shape = 21, fill = "orange") +
  ggrepel::geom_text_repel(mapping = aes(label = regulon), show.legend = F, size = 3.5) +
  xlab("Fraction of variance by cell type") +
  ylab("Fraction of variance by group") +
  theme_general()
fn <- file.path(out_dir, paste0(pathway_col, "_cell_type_specific_TFs_screen.png"))
ggsave(fn, p, width = 4, height = 4, units = "in", dpi = 300)

fn <- file.path(out_dir, paste0(pathway_col, "_cell_type_specific_TFs_screen.tsv"))
write.table(data_final, fn, sep = "\t", row.names = FALSE, quote = FALSE)

#### ---- 可视化关键TF ---- ####
seu <- NormalizeData(seu)
seu[["Regulon"]] <- CreateAssayObject(data = t(ras_mat))

n_celltypes <- length(unique(seu$celltype))
p <- VlnPlot(seu, features = pathway_col, group.by = "celltype", split.by = "group", pt.size = 0) +
  geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
  xlab(NULL) +
  ylab("Average expression")
fn <- file.path(out_dir, paste0(pathway_col, "_VlnPlot.png"))
ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)

## IRF2
library(glue)
TF_show <- "IRF2"
p <- VlnPlot(seu, features = TF_show, group.by = "celltype", split.by = "group", pt.size = 0) +
  geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
  xlab(NULL)
fn <- file.path(out_dir, glue("{TF_show}_VlnPlot.png"))
ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)

fn <- file.path(out_dir, glue("{TF_show}(+)_VlnPlot.png"))
reg_feat <- glue("{TF_show}(+)")
if (reg_feat %in% rownames(seu[["Regulon"]])) {
  p <- VlnPlot(seu, features = reg_feat, assay = "Regulon", group.by = "celltype", split.by = "group", pt.size = 0) +
    geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
    xlab(NULL) +
    ylab("AUCell score")
  ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)
} else {
  message("Skip regulon VlnPlot, not found: ", reg_feat)
}

## IRF9
TF_show <- "IRF9"
p <- VlnPlot(seu, features = TF_show, group.by = "celltype", split.by = "group", pt.size = 0) +
  geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
  xlab(NULL)
fn <- file.path(out_dir, glue("{TF_show}_VlnPlot.png"))
ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)

fn <- file.path(out_dir, glue("{TF_show}(+)_VlnPlot.png"))
reg_feat <- glue("{TF_show}(+)")
if (reg_feat %in% rownames(seu[["Regulon"]])) {
  p <- VlnPlot(seu, features = reg_feat, assay = "Regulon", group.by = "celltype", split.by = "group", pt.size = 0) +
    geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
    xlab(NULL) +
    ylab("AUCell score")
  ggsave(fn, p, width = 8, height = 4, units = "in", dpi = 300)
} else {
  message("Skip regulon VlnPlot, not found: ", reg_feat)
}
