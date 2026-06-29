setwd("scripts")

#### ---- Setup ---- ####
pkgs <- c("GenomeInfoDb", "GO.db", "org.Hs.eg.db")
for (pkg in pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, update = FALSE)
  }
}
library(clusterProfiler)
library(ggplot2)
library(org.Hs.eg.db)

output_dir <- "../data/ifnb_pbmc_cNMF"

#### ---- 富集分析 ---- ####
top_genes <- read.csv("../data/ifnb_pbmc_cNMF/top_genes.csv", header = TRUE, row.names = 1)
colnames(top_genes) <- paste0("cnmf_", 1:ncol(top_genes))
head(top_genes)

ego <- compareCluster(
  geneCluster = top_genes,
  fun = "enrichGO",
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

wrap_labels <- function(x, width = 40) {
  vapply(strwrap(x, width = width, simplify = FALSE), paste, collapse = "\n", FUN.VALUE = character(1))
}
View(as.data.frame(ego))
p <- dotplot(ego, showCategory = 3) +
  ggtitle("GO BP enrichment across cNMF programs") +
  scale_x_discrete(labels = function(x) sub("\\s*\\([^)]*\\)$", "", x)) +
  scale_y_discrete(labels = function(x) wrap_labels(x, width = 60)) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)
  )
fn <- file.path(output_dir, "enrichGO_dotplot.png")
ggsave(fn, p, width = 10, height = 16, units = "in", dpi = 300)
