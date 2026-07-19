np_script_file <- function() {
  hit <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(hit)) {
    stop("Cannot determine the current script path.")
  }
  normalizePath(sub("^--file=", "", hit[[1]]), mustWork = TRUE)
}

np_project_dir <- function() {
  normalizePath(file.path(dirname(np_script_file()), "../.."), mustWork = TRUE)
}

np_arg_value <- function(flag, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  hit <- match(flag, args)
  if (!is.na(hit) && hit < length(args)) {
    return(args[[hit + 1]])
  }
  prefix <- paste0(flag, "=")
  inline <- grep(paste0("^", prefix), args, value = TRUE)
  if (length(inline)) {
    return(sub(paste0("^", prefix), "", inline[[1]]))
  }
  default
}

np_flag_present <- function(flag) {
  flag %in% commandArgs(trailingOnly = TRUE)
}

np_load_seurat <- function(path) {
  if (!file.exists(path)) {
    stop("Seurat object not found: ", path)
  }
  if (grepl("\\.qs$", path, ignore.case = TRUE)) {
    return(qs::qread(path))
  }
  readRDS(path)
}

np_get_counts <- function(object, assay = "RNA") {
  if (!assay %in% names(object@assays)) {
    stop("Assay not found: ", assay)
  }
  layers <- SeuratObject::Layers(object[[assay]])
  if (!"counts" %in% layers) {
    stop("Counts layer is missing from assay: ", assay)
  }
  SeuratObject::LayerData(object[[assay]], layer = "counts")
}

np_drop_dense_layers <- function(object, assay = "RNA") {
  if (!assay %in% names(object@assays)) {
    return(object)
  }
  layers <- SeuratObject::Layers(object[[assay]])
  if ("data" %in% layers) {
    object[[assay]]@layers[["data"]] <- NULL
  }
  if ("scale.data" %in% layers) {
    object[[assay]]@layers[["scale.data"]] <- NULL
  }
  object
}

np_write_tsv <- function(x, path, row.names = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = row.names,
    col.names = if (isTRUE(row.names)) NA else TRUE
  )
}

np_canonical_level1 <- function(x) {
  x <- as.character(x)
  x[x == "Fibroblast"] <- "Fibroblast_Stromal"
  x[x %in% c("B", "Plasma")] <- "B_Plasma"
  x[x %in% c("Cycling", "Cycling_Unresolved")] <- "Cycling_or_Proliferating"
  x[is.na(x) | !nzchar(x)] <- "Unknown"
  x
}

np_broad_level1 <- function(x) {
  x <- np_canonical_level1(x)
  out <- rep("Unknown", length(x))
  out[x == "Epithelial"] <- "Epithelial"
  out[x %in% c("T_NK", "B_Plasma", "Myeloid", "Mast")] <- "Immune"
  out[x == "Fibroblast_Stromal"] <- "Fibroblast_Stromal"
  out[x == "Endothelial"] <- "Endothelial"
  out[x == "Cycling_or_Proliferating"] <- "Cycling_or_Proliferating"
  out
}

np_epithelial_parent <- function(x) {
  x <- as.character(x)
  out <- rep("Unknown", length(x))
  out[x == "Basal"] <- "Basal"
  out[x %in% c("Suprabasal", "Squamous_metaplastic")] <- "Suprabasal"
  out[x %in% c("Secretory_Club", "Goblet")] <- "Secretory"
  out[x == "Glandular"] <- "Glandular"
  out[x == "Ciliated"] <- "Ciliated"
  out[x == "Ionocyte"] <- "Ionocyte"
  out[x == "Brush_Tuft"] <- "Tuft"
  out[x == "Cycling_Basal"] <- "Cycling_Basal"
  out[x == "Inflammatory_Epithelial"] <- "Basal"
  out[x == "Epithelial_unresolved"] <- "Epithelial_unresolved"
  out[x == "Exclude"] <- "Exclude"
  out
}

np_validate_cell_universe <- function(object, expected_samples, expected_cells = 82409L) {
  if (!"sample_id" %in% colnames(object@meta.data)) {
    stop("sample_id is missing from object metadata.")
  }
  if (anyDuplicated(colnames(object))) {
    stop("Cell names are not unique.")
  }
  observed_samples <- sort(unique(as.character(object$sample_id)))
  missing_samples <- setdiff(expected_samples, observed_samples)
  extra_samples <- setdiff(observed_samples, expected_samples)
  if (length(missing_samples) || length(extra_samples)) {
    stop(
      "Sample mismatch. Missing: ", paste(missing_samples, collapse = ","),
      "; extra: ", paste(extra_samples, collapse = ",")
    )
  }
  if (!is.na(expected_cells) && ncol(object) != expected_cells) {
    stop("Expected ", expected_cells, " cells but found ", ncol(object), ".")
  }
  invisible(TRUE)
}

np_cluster_majority <- function(cluster, label) {
  tab <- as.data.frame(table(
    cluster = as.character(cluster),
    label = as.character(label),
    useNA = "ifany"
  ), stringsAsFactors = FALSE)
  tab <- tab[tab$Freq > 0, , drop = FALSE]
  totals <- aggregate(Freq ~ cluster, data = tab, sum)
  names(totals)[2] <- "cluster_n"
  tab <- merge(tab, totals, by = "cluster", all.x = TRUE)
  tab$fraction <- tab$Freq / tab$cluster_n
  tab <- tab[order(tab$cluster, -tab$fraction, -tab$Freq), , drop = FALSE]
  top <- tab[!duplicated(tab$cluster), , drop = FALSE]
  names(top)[names(top) == "label"] <- "majority_label"
  list(distribution = tab, majority = top)
}
