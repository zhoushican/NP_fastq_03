## 回顾：靶细胞已经锁定(髓系细胞)，开始锁分子表型(Pathway)
## Q1: 受到IFNB影响最大的PBMC细胞类型是什么？
## A1: 髓系细胞，包括CD14+ Mono，DC，CD16+ Mono

## Q2: 靶细胞的哪些pathway发生了改变？

#### ---- Setup ---- ####
setwd("scripts")
library(Seurat)
library(clusterProfiler)
library(stringr)
library(ggplot2)
library(dplyr)
library(magrittr)
source("../R/plot_utils.R")
source("../R/themes.R")
source("../R/np_epi_main_config.R")
library(ComplexHeatmap)

cfg <- get_np_epi_config()
NP_EPI <- cfg
prep_np_epi_dirs(cfg)

out_dir <- file.path(cfg$after_pyscenic_dir, "4.2-hypothesis_driven_partII")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

contrast_celltypes <- function(meta, cfg) {
  keep <- meta %>%
    count(celltype, group, name = "n") %>%
    tidyr::pivot_wider(names_from = group, values_from = n, values_fill = 0)
  required <- c(cfg$condition_ctrl, cfg$condition_case)
  keep$celltype[rowSums(keep[, required, drop = FALSE] > 0) == length(required)]
}


#### ---- GSEA on epithelial level2 (NP vs Control) ---- ####

seu <- load_np_epi_seurat(cfg = cfg)
seu <- NormalizeData(seu)

seu$new.group <- paste(seu$celltype, seu$group, sep = "_")
Idents(seu) <- "new.group"

focus_ct <- cfg$focus_level2
idents <- ident_for_contrast(focus_ct, cfg)

### 基于差异分析的GSEA分析策略
fc <- FindMarkers(
  object = seu,
  ident.1 = idents["case"],
  ident.2 = idents["ctrl"],
  logfc.threshold = 0
)
head(fc, n = 15)

genes_fc <- fc$avg_log2FC
names(genes_fc) <- rownames(fc)
genes_fc <- sort(genes_fc, decreasing = TRUE)
head(genes_fc)

fc_rds <- file.path(out_dir, paste0(focus_ct, "_FC.rds"))
saveRDS(genes_fc, fc_rds)

stopifnot(file.exists(cfg$hallmark_gmt))
geneset <- read.gmt(cfg$hallmark_gmt)
geneset$term <- sub("HALLMARK_", "", geneset$term)
geneset$term <- str_to_title(str_to_lower(geneset$term))

gsea_res <- GSEA(genes_fc, TERM2GENE = geneset, eps = 0)
gsea_res_df <- gsea_res %>% as.data.frame()

fn <- file.path(out_dir, "gsea_res.tsv")
write.table(gsea_res_df, file = fn, sep = "\t", quote = FALSE)

p <- dotplot(gsea_res, showCategory = 10, split = ".sign", label_format = 50) +
  facet_grid(~.sign) +
  theme(strip.text = element_text(size = 15, face = "bold"))
ggsave(file.path(out_dir, "gsea_res_dotplot.png"), p,
  width = 7, height = 5, units = "in", dpi = 300
)

focal_pathway <- select_focal_pathway(gsea_res_df, cfg)
focal_col <- make.names(focal_pathway)

if (focal_pathway %in% gsea_res_df$ID) {
  p <- enrichplot::gseaplot2(gsea_res, geneSetID = focal_pathway)
  ggsave(file.path(out_dir, paste0("gsea_res_gseaplot_", focal_col, ".png")), p,
    width = 7, height = 5, units = "in", dpi = 300
  )
} else {
  warning("Focal pathway not found in GSEA results: ", focal_pathway, call. = FALSE)
}

#### ---- GSEA multiple cell types ---- ####
celltypes <- contrast_celltypes(seu@meta.data, cfg)

input_data <- pbapply::pblapply(celltypes, function(ct) {
  idents <- ident_for_contrast(ct, cfg)
  fc <- FindMarkers(seu, ident.1 = idents["case"], ident.2 = idents["ctrl"], logfc.threshold = 0)
  genes_fc <- fc$avg_log2FC
  names(genes_fc) <- rownames(fc)
  sort(genes_fc, decreasing = TRUE)
})
names(input_data) <- celltypes

gsea_res_all <- compareCluster(input_data,
  fun = GSEA, pvalueCutoff = 0.05, TERM2GENE = geneset, eps = 0
)
gsea_res_all_df <- gsea_res_all %>% as.data.frame()

p <- dotplot(gsea_res_all,
  facet = ".sign", showCategory = 10,
  split = ".sign", label_format = 60
) +
  aes(shape = I(22)) +
  theme(strip.text = element_text(size = 15, face = "bold")) +
  xlab(NULL) +
  RotatedAxis()
ggsave(file.path(out_dir, "gsea_res_all_dotplot.png"), p,
  width = 10, height = 7, units = "in", dpi = 300
)

#### ----检查特定通路基因的表达变化---- ####
gs <- gsea_res_all_df %>%
  filter(ID == focal_pathway) %>%
  pull(core_enrichment)
gs <- strsplit(gs, split = "/") %>% unlist()

gex_mat <- AverageExpression(seu, features = gs, assays = "RNA", layer = "data")$RNA
gex_mat <- as.matrix(gex_mat)
gex_mat <- log2(gex_mat + 0.01)
fn <- file.path(out_dir, paste0(focal_col, "_gene_expression_heatmap.png"))
png(fn, width = 5, height = 8, units = "in", res = 300)
Heatmap(
  gex_mat[, grep(focus_ct, colnames(gex_mat), value = TRUE)],
  name = "log2(CPM/100+0.01)",
  show_row_names = FALSE,
  cluster_columns = FALSE
)
dev.off()

old_cols <- colnames(seu@meta.data)
seu <- AddModuleScore(seu, features = list(gs))
new_cols <- c(old_cols, focal_col)
colnames(seu@meta.data) <- new_cols

n_celltypes <- length(unique(seu$celltype))

p <- VlnPlot(seu,
  features = focal_col,
  group.by = "celltype", split.by = "group",
  pt.size = 0
) +
  geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
  ggtitle(focal_pathway) +
  xlab(NULL) +
  ylab("Average expression")
fn <- file.path(out_dir, paste0(focal_col, "_average_expression.png"))
ggsave(fn, p, width = 9, height = 5, units = "in", dpi = 300)

writeLines(focal_pathway, file.path(out_dir, "focal_pathway.txt"))

## 保存结果
seu[["RNA"]]@layers$data <- NULL
qs::qsave(seu, file.path(out_dir, "seurat_object.qs"))

#### ---- 结论 ---- ####

# 符合预期的通路
# 最强激活：干扰素通路（在所有细胞类型中）
# 预料之外的结果：氧化磷酸化通路（在髓系细胞，尤其是CD14 Mono, CD16 Mono和DC中被抑制）
# 代谢重塑？在CD14 Mono, CD16 Mono和DC的IFNB处理组中，氧化磷酸化被抑制

# 可能的解释：
# 1. 代谢重编程 | IFN-β诱导从OxPhos向糖酵解转变，支持免疫活化
# 2. 线粒体功能抑制 | IFN-β可能诱导线粒体损伤
# 3. 免疫活化需求 | 活化单核/DC需要快速能量和生物合成前体
# 4. 抗病毒适应 | 抑制OxPhos可能限制病毒复制

# 下一个问题：
# 上游 | 哪一个关键分子调控了氧化磷酸化？
# 下游 | 为什么氧化磷酸化被抑制（氧化磷酸化被抑制的生物学功能）？
