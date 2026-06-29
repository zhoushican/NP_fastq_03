.validate_metric_matrix <- function(x, name) {
  if (!(is.matrix(x) || inherits(x, "Matrix"))) {
    stop(sprintf("%s must be a matrix-like object", name), call. = FALSE)
  }
  if (!is.numeric(x)) {
    stop(sprintf("%s must contain numeric values", name), call. = FALSE)
  }

  row_names <- rownames(x)
  col_names <- colnames(x)

  if (is.null(row_names) || anyNA(row_names) || any(row_names == "")) {
    stop(sprintf("%s must have non-empty rownames", name), call. = FALSE)
  }
  if (anyDuplicated(row_names)) {
    stop(sprintf("%s must not have duplicated rownames", name), call. = FALSE)
  }

  if (is.null(col_names) || anyNA(col_names) || any(col_names == "")) {
    stop(sprintf("%s must have non-empty colnames", name), call. = FALSE)
  }
  if (anyDuplicated(col_names)) {
    stop(sprintf("%s must not have duplicated colnames", name), call. = FALSE)
  }

  invisible(NULL)
}

.validate_markers <- function(markers) {
  if (!is.data.frame(markers)) {
    stop("markers must be a data.frame", call. = FALSE)
  }
  required_cols <- c("cell_type", "gene")
  missing_cols <- setdiff(required_cols, colnames(markers))
  if (length(missing_cols) > 0) {
    stop(
      sprintf("markers is missing required columns: %s", paste(missing_cols, collapse = ", ")),
      call. = FALSE
    )
  }

  cell_type <- as.character(markers$cell_type)
  gene <- as.character(markers$gene)
  if (anyNA(cell_type) || any(cell_type == "")) {
    stop("markers$cell_type must not contain NA or empty strings", call. = FALSE)
  }
  if (anyNA(gene) || any(gene == "")) {
    stop("markers$gene must not contain NA or empty strings", call. = FALSE)
  }

  invisible(NULL)
}

.validate_scalar_numeric <- function(x, name, lower_bound = NULL, whole_number = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) {
    stop(sprintf("%s must be a numeric scalar", name), call. = FALSE)
  }
  if (!is.null(lower_bound) && x < lower_bound) {
    if (whole_number) {
      stop(sprintf("%s must be a single whole number >= %s", name, format(lower_bound, trim = TRUE)), call. = FALSE)
    }
    stop(sprintf("%s must be a numeric scalar >= %s", name, format(lower_bound, trim = TRUE)), call. = FALSE)
  }
  if (whole_number && x != floor(x)) {
    stop(sprintf("%s must be a single whole number >= %s", name, format(lower_bound, trim = TRUE)), call. = FALSE)
  }
  invisible(NULL)
}

.align_inputs <- function(auc_mat, expr_mat, markers) {
  common_genes <- intersect(rownames(auc_mat), rownames(expr_mat))
  common_clusters <- intersect(colnames(auc_mat), colnames(expr_mat))

  if (length(common_genes) == 0) {
    stop("auc_mat and expr_mat must share at least one gene", call. = FALSE)
  }
  if (length(common_clusters) == 0) {
    stop("auc_mat and expr_mat must share at least one cluster", call. = FALSE)
  }

  auc_aligned <- auc_mat[common_genes, common_clusters, drop = FALSE]
  expr_aligned <- expr_mat[common_genes, common_clusters, drop = FALSE]
  marker_aligned <- unique(markers[, c("cell_type", "gene"), drop = FALSE])

  list(
    auc_mat = auc_aligned,
    expr_mat = expr_aligned,
    markers = marker_aligned
  )
}

.score_cluster <- function(cluster_name, auc_mat, expr_mat, marker_groups, auc_weight, expr_weight, min_markers, unassigned_label) {
  candidates <- lapply(names(marker_groups), function(cell_type) {
    genes <- unique(marker_groups[[cell_type]])
    genes <- genes[genes %in% rownames(auc_mat)]

    if (length(genes) < min_markers) {
      return(NULL)
    }

    auc_values <- as.numeric(auc_mat[genes, cluster_name, drop = TRUE])
    expr_values <- as.numeric(expr_mat[genes, cluster_name, drop = TRUE])
    valid <- is.finite(auc_values) & is.finite(expr_values)

    if (sum(valid) < min_markers) {
      return(NULL)
    }

    auc_score <- max(auc_values[valid])
    expr_score <- max(expr_values[valid])
    score <- (auc_weight * auc_score + expr_weight * expr_score) / (auc_weight + expr_weight)

    data.frame(
      cluster = cluster_name,
      class = cell_type,
      score = score,
      auc = auc_score,
      expr = expr_score,
      stringsAsFactors = FALSE
    )
  })

  candidates <- Filter(Negate(is.null), candidates)

  if (length(candidates) == 0) {
    return(data.frame(
      cluster = cluster_name,
      class = unassigned_label,
      score = NA_real_,
      auc = NA_real_,
      expr = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  scores <- do.call(rbind, candidates)
  scores[which.max(scores$score), , drop = FALSE]
}

snapseed_annotate <- function(
  auc_mat,
  expr_mat,
  markers,
  marker_summary = "max",
  auc_weight = 0.5,
  expr_weight = 0.5,
  min_markers = 1,
  unassigned_label = NA_character_
) {
  .validate_metric_matrix(auc_mat, "auc_mat")
  .validate_metric_matrix(expr_mat, "expr_mat")
  .validate_markers(markers)
  .validate_scalar_numeric(auc_weight, "auc_weight", lower_bound = 0)
  .validate_scalar_numeric(expr_weight, "expr_weight", lower_bound = 0)
  .validate_scalar_numeric(min_markers, "min_markers", lower_bound = 1, whole_number = TRUE)

  if (!identical(marker_summary, "max")) {
    stop("marker_summary must be 'max' in the first R version", call. = FALSE)
  }
  if ((auc_weight + expr_weight) <= 0) {
    stop("auc_weight + expr_weight must be positive", call. = FALSE)
  }

  aligned <- .align_inputs(auc_mat, expr_mat, markers)
  marker_groups <- split(aligned$markers$gene, aligned$markers$cell_type)

  out <- lapply(colnames(aligned$auc_mat), function(cluster_name) {
    .score_cluster(
      cluster_name = cluster_name,
      auc_mat = aligned$auc_mat,
      expr_mat = aligned$expr_mat,
      marker_groups = marker_groups,
      auc_weight = auc_weight,
      expr_weight = expr_weight,
      min_markers = min_markers,
      unassigned_label = unassigned_label
    )
  })

  rownames(out) <- NULL
  do.call(rbind, out)
}
