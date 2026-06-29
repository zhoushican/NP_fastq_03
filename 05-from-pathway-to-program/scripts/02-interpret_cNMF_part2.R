#!/usr/bin/env Rscript
## Hallmark enrichment for cNMF program top genes (offline; aligns with 04-grn).

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(ggplot2)
})

setwd("scripts")
source("../R/np_epi_program_config.R")

cfg <- np_epi_program_config()
cnmf_dir <- prep_program_out_dir("cnmf", cfg)

top_genes_file <- file.path(cnmf_dir, "top_genes.csv")
if (!file.exists(top_genes_file)) {
  stop("Missing ", top_genes_file, ". Run scripts/01-run_cNMF_np.py first.")
}
stopifnot(file.exists(cfg$hallmark_gmt))

top_genes <- read.csv(top_genes_file, header = TRUE, row.names = 1, check.names = FALSE)
colnames(top_genes) <- paste0("cnmf_", seq_len(ncol(top_genes)))

hallmark <- clusterProfiler::read.gmt(cfg$hallmark_gmt)
hallmark$term <- sub("^HALLMARK_", "", hallmark$term)
hallmark$term <- gsub("_", " ", hallmark$term)

ego <- compareCluster(
  geneCluster = top_genes,
  fun = "enricher",
  TERM2GENE = hallmark[, c("term", "gene")],
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  minGSSize = 5
)

write.table(
  as.data.frame(ego),
  file.path(cnmf_dir, "enrichHallmark_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

wrap_labels <- function(x, width = 40) {
  vapply(strwrap(x, width = width, simplify = FALSE), paste, collapse = "\n", FUN.VALUE = character(1))
}

p <- dotplot(ego, showCategory = 3) +
  ggtitle("Hallmark enrichment across cNMF programs (NP epithelial)") +
  scale_x_discrete(labels = function(x) sub("\\s*\\([^)]*\\)$", "", x)) +
  scale_y_discrete(labels = function(x) wrap_labels(x, width = 50)) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

ggsave(
  file.path(cnmf_dir, "enrichHallmark_dotplot.png"),
  p,
  width = 10,
  height = max(8, ncol(top_genes) * 0.8),
  units = "in",
  dpi = 300
)

if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  ego_go <- compareCluster(
    geneCluster = top_genes,
    fun = "enrichGO",
    OrgDb = org.Hs.eg.db::org.Hs.eg.db,
    keyType = "SYMBOL",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    readable = TRUE
  )
  write.table(
    as.data.frame(ego_go),
    file.path(cnmf_dir, "enrichGO_results.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  p_go <- dotplot(ego_go, showCategory = 3) +
    ggtitle("GO BP enrichment across cNMF programs (NP epithelial)") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  ggsave(
    file.path(cnmf_dir, "enrichGO_dotplot.png"),
    p_go,
    width = 10,
    height = max(8, ncol(top_genes) * 0.8),
    units = "in",
    dpi = 300
  )
} else {
  cat("Skip GO: org.Hs.eg.db not installed; Hallmark enrichment only.\n")
}

cat("Done: interpret cNMF part2 ->", cnmf_dir, "\n")
