cpm <- function(counts) {
  sf <- Matrix::colSums(counts) / 1e6

  if (is.matrix(counts)) {
    return(t(t(counts) / sf))
  } else if (class(counts) == "dgCMatrix") {
    sep <- counts@p
    sep <- sep[-1] - sep[-length(sep)]
    j <- S4Vectors::Rle(1:length(sep), sep)
    counts@x <- counts@x / sf[as.integer(j)]
  } else if (class(counts) == "dgTMatrix") {
    j <- counts@j
    counts@x <- counts@x / sf[j + 1]
  } else {
    stop(paste("cpm function for", class(counts)[1], "not supported"))
  }
  return(counts)
}


logCPM <- function(counts) {
  norm.dat <- cpm(counts)

  if (is.matrix(norm.dat)) {
    norm.dat <- log2(norm.dat + 1)
  } else {
    norm.dat@x <- log2(norm.dat@x + 1)
  }

  norm.dat
}

rd_PCA <- function(norm.dat, select.genes = row.names(norm.dat), select.cells = colnames(norm.dat), sampled.cells = select.cells, max.pca = 10, th = 2) {
  library(Matrix)
  library(stats)

  pca <- stats::prcomp(t(as.matrix(norm.dat[select.genes, sampled.cells])), tol = 0.01)
  pca.importance <- summary(pca)$importance
  v <- pca.importance[2, ]

  select <- which((v - mean(v)) / sd(v) > th)
  tmp <- head(select, max.pca)
  if (length(tmp) == 0) {
    return(NULL)
  }
  if (length(sampled.cells) < length(select.cells)) {
    rot <- pca$rotatio[, tmp, drop = F]
    tmp.dat <- norm.dat[row.names(rot), select.cells, drop = F]
    rd.dat <- as.matrix(Matrix::t(tmp.dat) %*% rot)
  } else {
    rd.dat <- pca$x[, tmp, drop = F]
  }
  return(list(rd.dat = rd.dat, pca = pca))
}


#' Doublet detection in single-cell RNA sequencing data
#'
#' Adopted from https://www.cell.com/cell-systems/fulltext/S2405-4712(19)30073-0
#' (https://github.com/chris-mcginnis-ucsf/DoubletFinder)
#'
#' This function generates artificial nearest neighbors from existing single-cell RNA
#' sequencing data. First, real and artificial data are merged. Second, dimension reduction
#' is performed on the merged real-artificial dataset using PCA. Third, the proportion of
#' artificial nearest neighbors is defined for each real cell. Finally, real cells are rank-
#' ordered and predicted doublets are defined via thresholding based on the expected number
#' of doublets.
#'
#'
#' @param data gene x sample matrix with counts (non-normalized)
#' @param select.genes list of genes with highest variance between samples
#' @param proportion.artificial The proportion (from 0-1) of the merged real-artificial dataset
#' that is artificial. In other words, this argument defines the total number of artificial doublets.
#' Default is set to 20\%
#' @param k The number of nearest neighbours of the merged real-artificial dataset used to define
#' each cell's neighborhood in PC space. Value is the minimum of 1% of cells sampled or 100.
#'
#'
#' @param plot
#'
#' @return An list of doublet.scores per samples and plots depicting the doublet scores for cells and artificial doublets.
#'
doubletFinder <- function(
  data,
  select.genes,
  proportion.artificial = 0.20,
  k = NULL,
  plot = FALSE
) {
  if (is.null(k)) {
    k <- round(pmin(100, ncol(data) * 0.01))
    k <- round(pmax(10, k))
  }


  library(RANN)

  ## Step 1: Generate artificial doublets from Seurat object input
  print("Creating artificial doublets...")
  real.cells <- colnames(data)

  n_real.cells <- length(real.cells)
  n_doublets <- round(n_real.cells / (1 - proportion.artificial) - n_real.cells)
  real.cells1 <- sample(real.cells, n_doublets, replace = TRUE)
  real.cells2 <- sample(real.cells, n_doublets, replace = TRUE)
  doublets <- (data[, real.cells1] + data[, real.cells2])
  colnames(doublets) <- paste("X", 1:n_doublets, sep = "")

  data_wdoublets <- cbind(data, doublets)
  norm.dat <- logCPM(data_wdoublets)

  print("Running PCA")
  if (ncol(data) > 10000) {
    sampled.cells <- sample(1:ncol(data), pmin(ncol(data), 10000))
    rd.dat <- rd_PCA(norm.dat, select.genes = select.genes, select.cells = colnames(data_wdoublets), th = 0, max.pca = 50, sampled.cells = sampled.cells)
  } else {
    rd.dat <- rd_PCA(norm.dat, select.genes = select.genes, select.cells = colnames(data_wdoublets), th = 0, max.pca = 50)
  }
  rd.dat <- rd.dat$rd.dat
  print("Initialize pANN structure")
  knn.result <- RANN::nn2(rd.dat, k = k)
  knn.idx <- knn.result[[1]]
  knn.dist <- knn.result[[2]]

  num <- ncol(data)
  knn.result1 <- RANN::nn2(rd.dat[1:num, ], rd.dat[(num + 1):nrow(rd.dat), ], k = 10)
  knn.dist1 <- knn.result1[[2]]

  dist.th <- mean(as.vector(knn.dist1)) + 1.64 * sd(as.vector(knn.dist1))

  doublet.freq <- knn.idx > ncol(data) & knn.dist < dist.th
  doublet.score <- pmax(rowMeans(doublet.freq), rowMeans(doublet.freq[, 1:ceiling(k / 2)]))
  names(doublet.score) <- row.names(rd.dat)
  artificial.doublet.score <- doublet.score[colnames(doublets)]
  doublet.score <- doublet.score[colnames(data)]

  if (plot == TRUE) {
    print("plotting")
    ds <- pmax(rowMeans(doublet.freq), rowMeans(doublet.freq[, 1:ceiling(k / 2)]))
    ds <- as.data.frame(ds)
    ds$sample <- colnames(data_wdoublets)

    ds$group <- ""
    idx <- startsWith(ds$sample, "X")
    ds[idx, "group"] <- "artifical doublets"
    idx <- !startsWith(ds$sample, "X")
    ds[idx, "group"] <- "samples"

    plot.title <- gsub("^.*?-", "", ds[1, 2])

    p <- ggplot2::ggplot(ds, aes(x = ds, fill = group, color = group)) +
      geom_density(alpha = 0.4) +
      scale_color_manual(values = c("#F9627D", "#2F3061")) +
      scale_fill_manual(values = c("#F9627D", "#2F3061")) +
      labs(title = plot.title)

    return(list(doublet.score, artificial.doublet.score, p))
  } else {
    return(list(doublet.score, artificial.doublet.score))
  }
}
