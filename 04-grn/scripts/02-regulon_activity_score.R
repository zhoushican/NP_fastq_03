#' Calculate regulon activity scores with AUCell.
#'
#' @param x Gene expression matrix, rows are genes, columns are cells.
#' @param gene.sets A named list of regulon gene sets.
#' @param bg.genes Background genes for calculating signature score, NULL means use
#' all genes. Default: NULL.
#' @param min.size The minimal genes of the gene sets. Gene sets smaller than this
#' value are ignored. Default: 20.
#' @param batch.size The number of cells calculated for each batch. Default: 500.
#' @param cores Number of threads for parallel computing. Default: 1.
#' @return A regulon activity score data frame with cells as rows and regulons as columns.
ComputeAUCellScore <- function(x, gene.sets, bg.genes = NULL,
                               min.size = 20, batch.size = 500, cores = 1) {
  if (!requireNamespace("AUCell", quietly = TRUE)) {
    stop("AUCell package is not installed. Please install the package using BiocManager::install('AUCell').")
  }
  if (!is.list(gene.sets)) {
    stop("'gene.sets' should be a list!")
  }
  # filter the gene sets
  gene.sets <- gene.sets[sapply(gene.sets, length) >= min.size]
  # check the bg.genes
  if (!is.null(bg.genes)) {
    genes.use <- intersect(bg.genes, rownames(x))
    matched.ratio <- length(genes.use) / length(bg.genes)
    matched.ratio <- round(matched.ratio, 4) * 100
    if (matched.ratio < 50) {
      stop(sprintf("Too less background genes (%s%%) were matched between query and reference. Please check the gene names in 'x'", matched.ratio))
    }
    if (matched.ratio < 70) {
      warning(sprintf("Only %s%% background genes were matched between query and reference", matched.ratio))
    } else {
      message(sprintf("%s%% background genes were matched between query and reference", matched.ratio))
    }
    x <- x[genes.use, ]
  }
  n.cells <- ncol(x)
  batches <- floor((seq_len(n.cells) - 1) / batch.size)
  batch.levels <- unique(batches)
  aucell <- function(i) {
    dge.tmp <- x[, batches == i, drop = FALSE]
    cr <- AUCell::AUCell_buildRankings(dge.tmp, nCores = 1, plotStats = FALSE, verbose = FALSE)
    auc <- AUCell::AUCell_calcAUC(gene.sets, cr, nCores = 1, verbose = FALSE)
    AUCell::getAUC(auc)
  }
  auc_scores <- parallel::mclapply(batch.levels, aucell, mc.cores = cores)
  auc_scores <- do.call(cbind, auc_scores)
  auc_scores <- as.data.frame(t(auc_scores))
  colnames(auc_scores) <- names(gene.sets)
  return(auc_scores)
}

#### ---- Main ---- ####
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript 02-regulon_activity_score.R <seurat-file> <regulon-file> <cores> <aucell-out-dir>")
}

seurat_file <- args[[1]]
regulon_file <- args[[2]]
cores <- as.integer(args[[3]])
aucell_out_dir <- args[[4]]

regulon_list_file <- file.path(aucell_out_dir, "regulon_list.rds")
ras_mat_file <- file.path(aucell_out_dir, "regulon_activity_score.qs")

seu <- qs::qread(seurat_file)
regulons <- read.table(regulon_file)
colnames(regulons) <- c("regulon", "motif", "target")
rgnames <- unique(regulons$regulon)
regulon_list <- lapply(rgnames, function(rg) {
  unlist(strsplit(subset(regulons, regulon == rg)$target, ","))
})
names(regulon_list) <- sub("[0-9]+g", "\\+", rgnames)

ras_mat <- ComputeAUCellScore(
  SeuratObject::LayerData(seu, layer = "counts"),
  gene.sets = regulon_list,
  min.size = 20,
  cores = cores,
  batch.size = 500
)

saveRDS(regulon_list, regulon_list_file)
qs::qsave(ras_mat, ras_mat_file)
