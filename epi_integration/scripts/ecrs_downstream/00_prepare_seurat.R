#!/usr/bin/env Rscript
# Prepare main5 epithelial object with ECRS 3-group labels (NP_fastq_01-compatible).

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
source(file.path(script_dir, "R", "ecrs_downstream_config.R"))

dir.create(OUT_BASE, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(INPUT_SEURAT)) {
  stop("Input not found (mode=", INPUT_MODE, "): ", INPUT_SEURAT)
}

message("Reading [", INPUT_MODE, "]: ", INPUT_SEURAT)
seu <- qs::qread(INPUT_SEURAT)

if (INPUT_MODE == "0725") {
  if (MAIN5_KEEP_COL %in% colnames(seu@meta.data)) {
    keep <- seu[[MAIN5_KEEP_COL]][, 1] == TRUE
    seu <- subset(seu, cells = colnames(seu)[keep])
    message("Filtered to main5: ", ncol(seu), " cells")
  }
} else {
  if (!TRACKB_CELLTYPE_COL %in% colnames(seu@meta.data)) {
    stop("Missing ", TRACKB_CELLTYPE_COL, " in Track B object")
  }
  main5 <- collapse_to_main5(as.character(seu[[TRACKB_CELLTYPE_COL]][, 1]))
  keep <- main5 != "_exclude"
  seu <- subset(seu, cells = colnames(seu)[keep])
  main5 <- main5[keep]
  seu[[CELLTYPE_COL]] <- main5
  seu[[MAIN5_KEEP_COL]] <- main5 %in% MAIN5_LEVELS
  message("Track B -> main5: ", ncol(seu), " cells")
}

seu <- assign_ecrs_group(seu)
ct <- as.character(seu[[CELLTYPE_COL]][, 1])
ct[ct == "Cycling_Basal"] <- "Basal"
seu[[CELLTYPE_COL]] <- ct
seu$celltype <- ct
seu <- subset_celltypes(seu, CELLTYPES_PROPORTION)

message("Groups:")
print(table(seu[[GROUP_COL]][, 1], seu[[SAMPLE_COL]][, 1]))
message("Cell types:")
print(sort(table(seu[[CELLTYPE_COL]][, 1]), decreasing = TRUE))

qs::qsave(seu, OUT_SEURAT)
message("Saved: ", OUT_SEURAT)
