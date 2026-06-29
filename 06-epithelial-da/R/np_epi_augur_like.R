## Augur-like cell-type responsiveness (RF AUC), compatible with Seurat v5.

augur_like_auc <- function(seu, label_col, celltype_col, cfg) {
  if (!requireNamespace("randomForest", quietly = TRUE)) {
    install.packages("randomForest", repos = "https://cloud.r-project.org", quiet = TRUE)
  }
  library(randomForest, quietly = TRUE)

  meta <- seu@meta.data
  cells_all <- rownames(meta)

  celltypes <- sort(unique(as.character(meta[[celltype_col]])))
  auc_rows <- vector("list", length(celltypes))
  detail_rows <- vector("list", length(celltypes))

  for (i in seq_along(celltypes)) {
    ct <- celltypes[i]
    cells <- cells_all[as.character(meta[[celltype_col]]) == ct]
    y <- as.character(meta[cells, label_col])
    tab <- table(y)
    if (length(tab) < 2L || any(tab < 10L)) {
      next
    }

    mat <- SeuratObject::LayerData(seu, assay = DefaultAssay(seu), layer = "data")
    if (is.null(mat)) {
      mat <- Seurat::GetAssayData(seu, assay = DefaultAssay(seu), slot = "data")
    }
    x <- t(as.matrix(mat[, cells, drop = FALSE]))
    auc_vec <- numeric(cfg$augur_n_subsamples)
    for (j in seq_len(cfg$augur_n_subsamples)) {
      idx <- unlist(lapply(names(tab), function(lb) {
        pool <- cells[y == lb]
        n <- min(length(pool), cfg$augur_subsample_size)
        sample(pool, n)
      }))
      xj <- x[idx, , drop = FALSE]
      yj <- factor(as.character(meta[idx, label_col]))
      fit <- randomForest::randomForest(
        x = xj, y = yj,
        ntree = cfg$augur_rf_trees,
        mtry = max(1L, floor(sqrt(ncol(xj)))),
        importance = FALSE
      )
      prob <- predict(fit, type = "prob")
      pos <- levels(yj)[2L]
      auc_vec[j] <- compute_auc(yj == pos, prob[, pos])
    }

    auc_rows[[i]] <- data.frame(
      cell_type = ct,
      auc = mean(auc_vec, na.rm = TRUE),
      auc_sd = stats::sd(auc_vec, na.rm = TRUE),
      n_cells = length(cells),
      stringsAsFactors = FALSE
    )
    detail_rows[[i]] <- data.frame(
      cell_type = ct,
      subsample = seq_along(auc_vec),
      auc = auc_vec,
      stringsAsFactors = FALSE
    )
  }

  auc <- dplyr::bind_rows(auc_rows)
  if (nrow(auc) == 0L) {
    stop("No cell types passed Augur-like filters.")
  }
  auc <- auc %>% dplyr::arrange(dplyr::desc(.data$auc))
  details <- dplyr::bind_rows(detail_rows)
  list(AUC = auc, results = details)
}

compute_auc <- function(truth, score) {
  truth <- as.logical(truth)
  if (length(unique(truth)) < 2L) {
    return(0.5)
  }
  n_pos <- sum(truth)
  n_neg <- sum(!truth)
  ranks <- rank(score, ties.method = "average")
  u <- sum(ranks[truth]) - n_pos * (n_pos + 1) / 2
  u / (n_pos * n_neg)
}
