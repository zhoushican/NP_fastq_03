setwd("scripts")
library(Seurat)
library(Matrix)

project_dir <- normalizePath("../..", mustWork = TRUE)
integration_root <- file.path(project_dir, "results/epi_integration/NP_epithelial_integrated")
out_dir <- file.path(integration_root, "data")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

seu <- qs::qread(file.path(integration_root, "harmony/seurat_object.qs"))

counts <- LayerData(seu, layer = "counts")
counts <- t(counts)

matrix_file <- file.path(out_dir, "counts.mtx")
Matrix::writeMM(counts, matrix_file)
system2("gzip", c("-f", matrix_file))

features <- colnames(counts)
features_file <- file.path(out_dir, "features.tsv")
writeLines(features, features_file)
system2("gzip", c("-f", features_file))

metadata <- seu@meta.data
metadata$orig.ident <- NULL
metadata$nCount_RNA <- NULL
metadata$nFeature_RNA <- NULL

metadata_file <- file.path(out_dir, "metadata.tsv")
write.table(metadata, metadata_file, sep = "\t", quote = FALSE)
system2("gzip", c("-f", metadata_file))

message("Exported epithelial integrated data to ", out_dir)
