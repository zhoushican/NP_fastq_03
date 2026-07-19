#!/usr/bin/env Rscript
# Export NP epithelial (ECRS 3-group) for cNMF / pathway / metabolism pipelines.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
source("R/np_program_config.R")

dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)

seu <- load_np_seurat()
message("Export cells: ", ncol(seu))
print(table(seu@meta.data$group, seu@meta.data$celltype))

counts <- get_counts_matrix(seu)
if (!inherits(counts, "dgCMatrix")) {
  counts <- as(counts, "dgCMatrix")
}

umap_mat <- if ("umap" %in% names(seu@reductions)) {
  seu@reductions$umap@cell.embeddings[, 1:2, drop = FALSE]
} else if (all(c("UMAP_1", "UMAP_2") %in% colnames(seu@meta.data))) {
  as.matrix(seu@meta.data[, c("UMAP_1", "UMAP_2")])
} else {
  stop("No UMAP coordinates in Seurat object", call. = FALSE)
}

meta <- data.frame(
  sample_id = as.character(seu@meta.data[[SAMPLE_COL]]),
  group = as.character(seu@meta.data[[GROUP_COL]]),
  celltype = as.character(seu@meta.data[[CELLTYPE_COL]]),
  umap_1 = umap_mat[, 1],
  umap_2 = umap_mat[, 2],
  row.names = colnames(seu),
  check.names = FALSE
)

mtx_plain <- sub("\\.gz$", "", COUNTS_MTX)
Matrix::writeMM(counts, mtx_plain)
system2("gzip", c("-f", mtx_plain), stdout = FALSE, stderr = FALSE)
writeLines(rownames(counts), gzfile(GENES_TSV))
write.table(meta, gzfile(METADATA_TSV), sep = "\t", quote = FALSE, row.names = TRUE)

message("Written: ", COUNTS_MTX, " (", nrow(counts), " x ", ncol(counts), ")")
