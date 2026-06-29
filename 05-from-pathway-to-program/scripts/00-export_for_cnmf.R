#!/usr/bin/env Rscript
## Export epithelial_keep counts + metadata for cNMF (scanpy / cnmf input).

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(qs)
})

setwd("scripts")
source("../R/np_epi_program_config.R")

cfg <- np_epi_program_config()
out_dir <- prep_program_out_dir("cnmf_input", cfg)

seu <- load_np_epi_program_seurat(cfg)
counts <- Seurat::GetAssayData(seu, assay = "RNA", layer = "counts")
if (!inherits(counts, "dgCMatrix")) {
  counts <- as(counts, "dgCMatrix")
}

meta <- data.frame(
  sample_id = seu$sample,
  np_endotype = as.character(seu$group),
  celltype = seu$celltype,
  umap_1 = seu$umap_1,
  umap_2 = seu$umap_2,
  row.names = colnames(seu)
)

genes_file <- file.path(out_dir, "genes.tsv.gz")
mtx_file <- file.path(out_dir, "counts.mtx")
mtx_gz <- paste0(mtx_file, ".gz")
meta_file <- file.path(out_dir, "metadata.tsv.gz")

writeLines(rownames(counts), con = gzfile(genes_file))
Matrix::writeMM(counts, file = mtx_file)
if (file.exists(mtx_gz)) {
  unlink(mtx_gz)
}
status <- system2("gzip", c("-f", mtx_file), stdout = FALSE, stderr = FALSE)
if (!identical(status, 0L) || !file.exists(mtx_gz)) {
  stop("Failed to gzip counts matrix: ", mtx_file)
}
write.table(meta, file = gzfile(meta_file), sep = "\t", quote = FALSE, col.names = NA)

qs::qsave(seu, file.path(out_dir, "seurat_reference.qs"))

cat("Exported cNMF input to:", out_dir, "\n")
cat("  cells:", ncol(counts), " genes:", nrow(counts), "\n")
