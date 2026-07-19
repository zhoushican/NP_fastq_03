if (!requireNamespace("GenomeInfoDb", quietly = TRUE)) {
  BiocManager::install("GenomeInfoDb", update = FALSE)
}
library(Matrix)
library(glue)
library(celda)
library(Seurat)
library(ggplot2)
setwd("scripts")

## NP project: sample sheet replaces hard-coded sample_id in course script
sample_sheet <- if (file.exists("../metadata/samples.tsv")) {
  "../metadata/samples.tsv"
} else {
  "../../metadata/samples.tsv"
}
samples <- read.delim(
  sample_sheet,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  samples <- samples[samples$sample_id %in% args, , drop = FALSE]
}
if (!nrow(samples)) {
  stop("No samples to process.")
}

project_root <- if (identical(sample_sheet, "../metadata/samples.tsv")) {
  normalizePath("..")
} else {
  normalizePath("../..")
}
resolve_dir <- function(path) {
  if (grepl("^/", path)) {
    normalizePath(path, mustWork = FALSE)
  } else {
    normalizePath(file.path(project_root, path), mustWork = FALSE)
  }
}

for (si in seq_len(nrow(samples))) {
  sample_id <- samples$sample_id[si]
  matrix_dir <- resolve_dir(samples$matrix_dir[si])
  velocity_dir <- resolve_dir(samples$velocity_dir[si])

  ## course layout:
  ## sample_dir <- glue("../data/cellranger/{sample_id}/outs")
  ## matrix_dir <- glue("{sample_dir}/raw_feature_bc_matrix")

  matrix_mtx <- file.path(matrix_dir, "matrix.mtx.gz")
  if (!file.exists(matrix_mtx)) {
    matrix_mtx <- file.path(matrix_dir, "matrix.mtx")
  }
  barcodes_path <- file.path(matrix_dir, "barcodes.tsv.gz")
  if (!file.exists(barcodes_path)) {
    barcodes_path <- file.path(matrix_dir, "barcodes.tsv")
  }
  features_path <- file.path(matrix_dir, "features.tsv.gz")
  if (!file.exists(features_path)) {
    features_path <- file.path(matrix_dir, "features.tsv")
  }

  counts_raw <- Matrix::readMM(matrix_mtx)
  counts_raw <- as(counts_raw, "CsparseMatrix")
  dim(counts_raw)
  barcodes <- read.table(barcodes_path, header = FALSE)
  features <- read.table(features_path, header = FALSE)
  rownames(counts_raw) <- make.unique(features$V2)
  colnames(counts_raw) <- barcodes$V1
  counts_raw[1:5, 1:5]
  n_genes <- Matrix::colSums(counts_raw > 0)
  counts <- counts_raw[, n_genes >= 50]

  ## QC metrics
  ### (1) n_genes & n_UMIs
  metadata <- data.frame(
    row.names = colnames(counts),
    n_genes = Matrix::colSums(counts > 0),
    n_UMIs = Matrix::colSums(counts)
  )
  head(metadata)

  ### (2) mito_frac
  mito_genes <- grep("^MT-", rownames(counts), value = TRUE)
  mito_genes
  mito_counts <- Matrix::colSums(counts[mito_genes, ])
  metadata$mito_frac <- mito_counts / metadata$n_UMIs
  head(metadata)

  ### (3) chrY_frac
  genes <- readLines("../data/chrY_genes.txt")
  genes <- intersect(genes, rownames(counts))
  metadata$chrY_frac <- Matrix::colSums(counts[genes, ]) / metadata$n_UMIs
  head(metadata)
  summary(metadata$chrY_frac)

  ### (4) nuclear_frac = intron reads / (intron reads + exon reads)
  ### course: results from STARsolo
  ### NP: results from velocyto matrix (spliced / unspliced)
  s_mtx <- file.path(velocity_dir, "spliced.mtx.gz")
  if (!file.exists(s_mtx)) {
    s_mtx <- file.path(velocity_dir, "spliced.mtx")
  }
  u_mtx <- file.path(velocity_dir, "unspliced.mtx.gz")
  if (!file.exists(u_mtx)) {
    u_mtx <- file.path(velocity_dir, "unspliced.mtx")
  }
  velo_barcodes_path <- file.path(velocity_dir, "barcodes.tsv.gz")
  if (!file.exists(velo_barcodes_path)) {
    velo_barcodes_path <- file.path(velocity_dir, "barcodes.tsv")
  }
  barcodes <- read.table(velo_barcodes_path, header = FALSE)
  # View(barcodes)  # disabled for Rscript batch run
  s_counts <- Matrix::readMM(s_mtx)
  u_counts <- Matrix::readMM(u_mtx)
  s_counts <- as(s_counts, "CsparseMatrix")
  u_counts <- as(u_counts, "CsparseMatrix")

  exon_counts_per_cell <- Matrix::colSums(s_counts)
  intron_counts_per_cell <- Matrix::colSums(u_counts)

  nuclear_frac <- intron_counts_per_cell /
    (exon_counts_per_cell + intron_counts_per_cell)
  ## course (Cell Ranger + STARsolo): names(nuclear_frac) <- paste0(barcodes$V1, "-1")
  names(nuclear_frac) <- barcodes$V1
  nuclear_frac <- nuclear_frac[!is.na(nuclear_frac)]
  summary(nuclear_frac)

  metadata$nuclear_frac <- NA_real_
  barcodes_inter <- intersect(rownames(metadata), names(nuclear_frac))
  metadata[barcodes_inter, "nuclear_frac"] <- nuclear_frac[barcodes_inter]
  head(metadata)

  ### (5) ambient_frac
  metadata$is_HQ <- metadata$n_genes >= 500
  sce <- SingleCellExperiment(
    assays = list(counts = counts[, metadata$is_HQ]),
    colData = metadata[metadata$is_HQ, ]
  )
  sce <- decontX(sce)
  metadata$ambient_frac_decontx <- NA_real_
  metadata[rownames(colData(sce)), "ambient_frac_decontx"] <-
    colData(sce)$decontX_contamination
  head(metadata)

  ### (6) doublet_score
  source("../R/doubletFinder.R")
  seu <- CreateSeuratObject(
    counts = counts[, metadata$is_HQ],
    meta.data = metadata[metadata$is_HQ, ]
  )
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)

  df <- doubletFinder(
    data = counts[, metadata$is_HQ],
    select.genes = VariableFeatures(seu)
  )
  doublet_score <- df[[1]]
  metadata$doublet_score <- NA_real_
  metadata[names(doublet_score), "doublet_score"] <- doublet_score
  head(metadata)

  ### (7) cell cycle
  seu <- NormalizeData(seu)
  s_genes <- cc.genes.updated.2019$s.genes
  g2m_genes <- cc.genes.updated.2019$g2m.genes
  s_genes <- intersect(s_genes, rownames(counts))
  g2m_genes <- intersect(g2m_genes, rownames(counts))
  seu <- CellCycleScoring(seu, s.features = s_genes, g2m.features = g2m_genes)

  metadata$phase <- NA_character_
  metadata[rownames(seu@meta.data), "phase"] <- seu@meta.data$Phase
  metadata$s_score <- NA_real_
  metadata$g2m_score <- NA_real_
  metadata[rownames(seu@meta.data), "s_score"] <- seu@meta.data$S.Score
  metadata[rownames(seu@meta.data), "g2m_score"] <- seu@meta.data$G2M.Score
  head(metadata)

  ### (8) HBB score
  # 人类血红蛋白基因
  hbb_genes_human <- c("HBA1", "HBA2", "HBB", "HBD", "HBE1", "HBG1", "HBG2", "HBM", "HBQ1", "HBZ")
  hbb_genes_human <- intersect(hbb_genes_human, rownames(counts))
  hbb_counts <- Matrix::colSums(counts[hbb_genes_human, ])
  metadata$hbb_score <- hbb_counts / metadata$n_UMIs
  head(metadata)

  ### save data
  out_dir <- file.path("../data/processed", sample_id)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  ## counts
  mtx_path <- file.path(out_dir, "counts.mtx")
  Matrix::writeMM(counts, mtx_path)
  R.utils::gzip(mtx_path, overwrite = TRUE)

  ## features
  features_path <- file.path(out_dir, "features.tsv")
  write.table(features, features_path,
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
  R.utils::gzip(features_path, overwrite = TRUE)

  ## metadata
  metadata_path <- file.path(out_dir, "metadata.tsv")
  write.table(metadata, metadata_path,
    sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE
  )
  R.utils::gzip(metadata_path, overwrite = TRUE)

  ## plots
  plot_file <- file.path(out_dir, "emptydrops_diagnosis.png")
  fg_data <- metadata[metadata$is_HQ, ]
  bg_data <- metadata[!metadata$is_HQ, ]
  p <- ggplot(bg_data, aes(x = nuclear_frac, y = n_UMIs)) +
    geom_point(size = .1, alpha = 0.2) +
    geom_point(data = fg_data, color = "red", size = .1, alpha = 1) +
    scale_y_log10() +
    xlab("Nuclear fraction") +
    ylab("Number of UMIs") +
    ggtitle(sample_id) +
    theme_linedraw() +
    theme(plot.title = element_text(hjust = 0.5))
  ggsave(plot_file, p, width = 4, height = 4, units = "in", dpi = 300)
}
