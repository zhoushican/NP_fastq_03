## Augur-like cell-type responsiveness with sample-blocked cross-validation.
## Cells from the same sample_id never appear in both train and test of a fold.

augur_like_auc <- function(seu, label_col, celltype_col, cfg) {
  if (!requireNamespace("randomForest", quietly = TRUE)) {
    install.packages("randomForest", repos = "https://cloud.r-project.org", quiet = TRUE)
  }
  library(randomForest, quietly = TRUE)

  meta <- seu@meta.data
  cells_all <- rownames(meta)
  sample_col <- if ("sample" %in% colnames(meta)) "sample" else cfg$sample_col
  block_by_sample <- isTRUE(cfg$augur_block_by_sample)

  mat <- tryCatch(
    SeuratObject::LayerData(seu, assay = DefaultAssay(seu), layer = "data"),
    error = function(e) NULL
  )
  if (is.null(mat)) {
    mat <- Seurat::GetAssayData(seu, assay = DefaultAssay(seu), slot = "data")
  }

  celltypes <- sort(unique(as.character(meta[[celltype_col]])))
  auc_rows <- vector("list", length(celltypes))
  detail_rows <- vector("list", length(celltypes))

  for (i in seq_along(celltypes)) {
    ct <- celltypes[i]
    cells <- cells_all[as.character(meta[[celltype_col]]) == ct]
    y <- as.character(meta[cells, label_col])
    samples <- as.character(meta[cells, sample_col])
    tab <- table(y)
    if (length(tab) < 2L || any(tab < 10L)) {
      next
    }

    ## optional cap per cell type; CV itself is sample-blocked
    set.seed(42L + i)
    cells_use <- cells
    if (!is.null(cfg$augur_max_cells_per_type) && length(cells_use) > cfg$augur_max_cells_per_type) {
      cells_use <- sample(cells_use, cfg$augur_max_cells_per_type)
    }
    y_use <- as.character(meta[cells_use, label_col])
    samp_use <- as.character(meta[cells_use, sample_col])
    x_use <- t(as.matrix(mat[, cells_use, drop = FALSE]))

    if (block_by_sample) {
      fold_auc <- sample_blocked_rf_auc(
        x = x_use,
        y = factor(y_use),
        sample_id = samp_use,
        n_folds = cfg$augur_folds,
        ntree = cfg$augur_rf_trees,
        n_reps = cfg$augur_n_subsamples
      )
    } else {
      fold_auc <- replicate_rf_auc_unblocked(
        x = x_use,
        y = factor(y_use),
        subsample_size = cfg$augur_subsample_size,
        n_reps = cfg$augur_n_subsamples,
        ntree = cfg$augur_rf_trees
      )
    }

    if (length(fold_auc) == 0L || all(is.na(fold_auc))) {
      next
    }

    auc_rows[[i]] <- data.frame(
      cell_type = ct,
      auc = mean(fold_auc, na.rm = TRUE),
      auc_sd = stats::sd(fold_auc, na.rm = TRUE),
      n_cells = length(cells_use),
      n_samples = length(unique(samp_use)),
      blocked_by_sample = block_by_sample,
      stringsAsFactors = FALSE
    )
    detail_rows[[i]] <- data.frame(
      cell_type = ct,
      replicate = seq_along(fold_auc),
      auc = fold_auc,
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

## Assign each sample to a fold; evaluate RF with sample-blocked CV.
sample_blocked_rf_auc <- function(x, y, sample_id, n_folds, ntree, n_reps) {
  samples <- unique(sample_id)
  ## need both classes in train and preferably in test
  label_by_sample <- tapply(as.character(y), sample_id, function(z) unique(z)[1])
  if (length(unique(label_by_sample)) < 2L) {
    return(NA_real_)
  }

  out <- numeric(0)
  for (rep in seq_len(n_reps)) {
    set.seed(1000L + rep)
    ## stratify fold assignment by sample label when possible
    fold_of_sample <- assign_sample_folds(label_by_sample, n_folds = n_folds, seed = 1000L + rep)
    fold_aucs <- numeric(0)
    for (f in sort(unique(fold_of_sample))) {
      test_samples <- names(fold_of_sample)[fold_of_sample == f]
      train_samples <- setdiff(names(fold_of_sample), test_samples)
      train_idx <- which(sample_id %in% train_samples)
      test_idx <- which(sample_id %in% test_samples)
      if (length(train_idx) < 10L || length(test_idx) < 5L) {
        next
      }
      y_train <- droplevels(y[train_idx])
      y_test <- droplevels(y[test_idx])
      if (nlevels(y_train) < 2L || nlevels(y_test) < 2L) {
        next
      }
      ## require both classes in train
      if (any(table(y_train) < 3L)) {
        next
      }
      fit <- randomForest::randomForest(
        x = x[train_idx, , drop = FALSE],
        y = y_train,
        ntree = ntree,
        mtry = max(1L, floor(sqrt(ncol(x)))),
        importance = FALSE
      )
      prob <- predict(fit, newdata = x[test_idx, , drop = FALSE], type = "prob")
      pos <- levels(y_train)[2L]
      if (!pos %in% colnames(prob)) {
        next
      }
      fold_aucs <- c(fold_aucs, compute_auc(y_test == pos, prob[, pos]))
    }
    if (length(fold_aucs)) {
      out <- c(out, mean(fold_aucs, na.rm = TRUE))
    }
  }
  out
}

assign_sample_folds <- function(label_by_sample, n_folds, seed = 1L) {
  set.seed(seed)
  folds <- integer(length(label_by_sample))
  names(folds) <- names(label_by_sample)
  for (lb in unique(label_by_sample)) {
    sids <- names(label_by_sample)[label_by_sample == lb]
    sids <- sample(sids)
    folds[sids] <- rep_len(seq_len(n_folds), length(sids))
  }
  folds
}

replicate_rf_auc_unblocked <- function(x, y, subsample_size, n_reps, ntree) {
  tab <- table(y)
  auc_vec <- rep(NA_real_, n_reps)
  for (j in seq_len(n_reps)) {
    idx <- unlist(lapply(names(tab), function(lb) {
      pool <- which(as.character(y) == lb)
      n <- min(length(pool), subsample_size)
      sample(pool, n)
    }), use.names = FALSE)
    yj <- droplevels(y[idx])
    if (nlevels(yj) < 2L) {
      next
    }
    fit <- randomForest::randomForest(
      x = x[idx, , drop = FALSE],
      y = yj,
      ntree = ntree,
      mtry = max(1L, floor(sqrt(ncol(x)))),
      importance = FALSE
    )
    prob <- predict(fit, type = "prob")
    pos <- levels(yj)[2L]
    auc_vec[j] <- compute_auc(yj == pos, prob[, pos])
  }
  auc_vec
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
