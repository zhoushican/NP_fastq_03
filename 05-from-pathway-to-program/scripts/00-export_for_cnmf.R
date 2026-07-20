#!/usr/bin/env Rscript
## Export main5 (optionally balanced sample×parent) counts + metadata for cNMF.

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
counts <- tryCatch(
  SeuratObject::LayerData(seu, assay = "RNA", layer = "counts"),
  error = function(e) Seurat::GetAssayData(seu, assay = "RNA", layer = "counts")
)
if (!inherits(counts, "dgCMatrix")) {
  counts <- as(counts, "dgCMatrix")
}

meta <- data.frame(
  sample_id = seu$sample,
  np_endotype = as.character(seu$group),
  celltype = seu$celltype,
  epithelial_subtype_final = if (cfg$subtype_col %in% colnames(seu@meta.data)) {
    as.character(seu@meta.data[[cfg$subtype_col]])
  } else {
    NA_character_
  },
  umap_1 = seu$umap_1,
  umap_2 = seu$umap_2,
  row.names = colnames(seu)
)

## stratum census after balancing
stratum <- as.data.frame(table(
  sample_id = meta$sample_id,
  celltype = meta$celltype
), stringsAsFactors = FALSE)
stratum <- stratum[stratum$Freq > 0, , drop = FALSE]
utils::write.table(
  stratum,
  file.path(out_dir, "sample_x_parent_counts_exported.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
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
system2("gzip", c("-f", mtx_file), stdout = FALSE, stderr = FALSE)
gz_ok <- file.exists(mtx_gz) &&
  file.info(mtx_gz)$size > 0L &&
  identical(system2("gzip", c("-t", mtx_gz), stdout = FALSE, stderr = FALSE), 0L)
if (!gz_ok) {
  stop("Failed to gzip counts matrix: ", mtx_file)
}
write.table(meta, file = gzfile(meta_file), sep = "\t", quote = FALSE, col.names = NA)

qs::qsave(seu, file.path(out_dir, "seurat_reference.qs"))

manifest <- data.frame(
  key = c(
    "scope", "input_qs", "n_cells", "n_genes", "n_samples",
    "parents", "balanced", "max_per_sample_parent", "created_at"
  ),
  value = c(
    cfg$scope,
    normalizePath(cfg$input_qs, mustWork = FALSE),
    as.character(ncol(counts)),
    as.character(nrow(counts)),
    as.character(length(unique(meta$sample_id))),
    paste(sort(unique(meta$celltype)), collapse = ","),
    as.character(cfg$balance_sample_parent),
    as.character(cfg$max_cells_per_sample_parent),
    format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  ),
  stringsAsFactors = FALSE
)
utils::write.table(
  manifest, file.path(out_dir, "EXPORT_MANIFEST.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("Exported cNMF input to:", out_dir, "\n")
cat("  cells:", ncol(counts), " genes:", nrow(counts), "\n")
cat("  scope:", cfg$scope, " balanced:", cfg$balance_sample_parent, "\n")
