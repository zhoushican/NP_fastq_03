setwd("scripts")
library(Seurat)
library(Matrix)

input_file <- "../../results/integration/no_correction/seurat_object.qs"
out_dir <- "../../results/integration/data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(input_file))

seu <- qs::qread(input_file)
DefaultAssay(seu) <- "RNA"

message("Input object")
print(seu)

counts <- LayerData(seu, layer = "counts")
counts <- t(counts) # row: cells, column: genes (for scanpy)

matrix_file <- file.path(out_dir, "counts.mtx")
Matrix::writeMM(counts, matrix_file)
R.utils::gzip(matrix_file, overwrite = TRUE)

features <- colnames(counts)
features_file <- file.path(out_dir, "features.tsv")
writeLines(features, features_file)
R.utils::gzip(features_file, overwrite = TRUE)

barcodes <- rownames(counts)
barcodes_file <- file.path(out_dir, "barcodes.tsv")
writeLines(barcodes, barcodes_file)
R.utils::gzip(barcodes_file, overwrite = TRUE)

metadata <- seu@meta.data
drop_cols <- intersect(c("orig.ident", "nCount_RNA", "nFeature_RNA"), colnames(metadata))
metadata <- metadata[, setdiff(colnames(metadata), drop_cols), drop = FALSE]
metadata$cell_barcode <- rownames(metadata)
metadata <- metadata[, c("cell_barcode", setdiff(colnames(metadata), "cell_barcode")), drop = FALSE]

metadata_file <- file.path(out_dir, "metadata.tsv")
write.table(
  metadata,
  metadata_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
R.utils::gzip(metadata_file, overwrite = TRUE)

object_summary <- data.frame(
  n_cells = nrow(counts),
  n_genes = ncol(counts),
  n_nonzero = length(counts@x),
  n_metadata_cols = ncol(metadata)
)
write.table(
  object_summary,
  file = file.path(out_dir, "object_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("Export finished: ", normalizePath(out_dir))
