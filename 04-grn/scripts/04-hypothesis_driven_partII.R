## 回顾：靶细胞已经锁定(髓系细胞)，开始锁分子表型(Pathway)
## Q1: 受到IFNB影响最大的PBMC细胞类型是什么？
## A1: 髓系细胞，包括CD14+ Mono，DC，CD16+ Mono

## Q2: 靶细胞的哪些pathway发生了改变？

#### ---- Setup ---- ####
if (!requireNamespace("GO.db", quietly = TRUE)) {
  BiocManager::install("GO.db", update = FALSE)
}

setwd("scripts")
library(Seurat)
library(clusterProfiler)
library(stringr)
library(ggplot2)
library(dplyr)
library(magrittr)
source("../R/plot_utils.R")
source("../R/themes.R")

out_dir <- "../data/ifnb_pbmc_after_pyscenic/4.2-hypothesis_driven_partII"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


#### ---- GSEA on cell type ---- ####

seu <- qs::qread("../data/ifnb_pbmc_pyscenic/seurat_object.qs")
seu <- NormalizeData(seu)

seu$new.group <- paste(seu$celltype, seu$group, sep = "_")
Idents(seu) <- "new.group"

### 基于差异分析的GSEA分析策略(对接GZ00技能)
## 注意，fold change = ident.1 / ident.2
fc <- FindMarkers(
  object = seu,
  ident.1 = "CD14 Mono_STIM",
  ident.2 = "CD14 Mono_CTRL",
  logfc.threshold = 0
)
head(fc, n = 15)

## 1.获取基因logFC
genes_fc <- fc$avg_log2FC
## 2.命名
names(genes_fc) <- rownames(fc)
## 3.排序很重要
genes_fc <- sort(genes_fc, decreasing = TRUE)
head(genes_fc)

## 保存这里的计算结果，part III会用到
saveRDS(genes_fc, file.path(out_dir, "CD14_Mono_FC.rds"))

## gene set
geneset <- read.gmt("../data/resource/h.all.v2022.1.Hs.symbols.gmt")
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

p <- enrichplot::gseaplot2(gsea_res, geneSetID = "Oxidative_phosphorylation")
ggsave(file.path(out_dir, "gsea_res_gseaplot_Oxidative_phosphorylation.png"), p,
  width = 7, height = 5, units = "in", dpi = 300
)

#### ---- GSEA multiple cell types ---- ####
celltypes <- unique(seu$celltype)
celltypes <- setdiff(celltypes, c("Mono/Mk Doublets"))
input_data <- pbapply::pblapply(celltypes, function(ct) {
  ident_1 <- paste0(ct, "_STIM")
  ident_2 <- paste0(ct, "_CTRL")
  fc <- FindMarkers(seu, ident.1 = ident_1, ident.2 = ident_2, logfc.threshold = 0)
  genes_fc <- fc$avg_log2FC
  names(genes_fc) <- rownames(fc)
  genes_fc <- sort(genes_fc, decreasing = TRUE)
  genes_fc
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
  filter(ID == "Oxidative_phosphorylation") %>%
  pull(core_enrichment)
gs <- strsplit(gs, split = "/") %>% unlist()

gex_mat <- AverageExpression(seu, features = gs, assays = "RNA", layer = "data")$RNA
gex_mat <- as.matrix(gex_mat)
gex_mat <- log2(gex_mat + 0.01)
fn <- file.path(out_dir, "Oxidative_phosphorylation_gene_expression_heatmap.png")
png(fn, width = 3, height = 8, units = "in", res = 300)
Heatmap(gex_mat[, c("CD14 Mono-CTRL", "CD14 Mono-STIM")],
  name = "log2(CPM/100+0.01)",
  show_row_names = FALSE, cluster_columns = FALSE
)
dev.off()

old_cols <- colnames(seu@meta.data)
old_cols
seu <- AddModuleScore(seu, features = list(gs))
new_cols <- c(old_cols, "Oxidative_phosphorylation")
colnames(seu@meta.data) <- new_cols

n_celltypes <- length(unique(seu$celltype))

p <- VlnPlot(seu,
  features = "Oxidative_phosphorylation",
  group.by = "celltype", split.by = "group",
  pt.size = 0
) +
  geom_vline(xintercept = 1:n_celltypes + 0.5, color = "gray80", linetype = "dashed") +
  ggtitle("Oxidative phosphorylation") +
  xlab(NULL) +
  ylab("Average expression")
fn <- file.path(out_dir, "Oxidative_phosphorylation_average_expression.png")
ggsave(fn, p, width = 9, height = 5, units = "in", dpi = 300)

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
