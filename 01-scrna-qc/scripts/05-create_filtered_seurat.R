suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

arg_value <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (!is.na(hit) && hit < length(args)) {
    return(args[[hit + 1]])
  }
  prefix <- paste0(flag, "=")
  hit2 <- grep(paste0("^", prefix), args, value = TRUE)
  if (length(hit2) > 0) {
    return(sub(paste0("^", prefix), "", hit2[[1]]))
  }
  default
}

flag_present <- function(flag) flag %in% args

find_project_root <- function() {
  candidates <- unique(normalizePath(c(
    getwd(),
    file.path(getwd(), ".."),
    file.path(getwd(), "../..")
  ), mustWork = FALSE))
  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "metadata", "samples.tsv"))) {
      return(candidate)
    }
  }
  stop("Cannot find project root containing metadata/samples.tsv. Use --project-root.")
}

parse_number <- function(flag, default) {
  value <- arg_value(flag, default)
  if (identical(tolower(value), "inf")) return(Inf)
  as.numeric(value)
}

as_flag <- function(x) {
  if (is.logical(x)) return(ifelse(is.na(x), FALSE, x))
  tolower(as.character(x)) %in% c("true", "t", "1", "yes", "y")
}

is_gzip <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  magic <- readBin(con, what = "raw", n = 2)
  identical(magic, as.raw(c(0x1f, 0x8b)))
}

open_text <- function(path) {
  if (is_gzip(path)) gzfile(path, open = "rt") else file(path, open = "rt")
}

read_tsv_auto <- function(path, header = FALSE) {
  con <- open_text(path)
  on.exit(close(con), add = TRUE)
  read.delim(con, header = header, stringsAsFactors = FALSE, check.names = FALSE)
}

read_mtx_auto <- function(path) {
  if (is_gzip(path)) {
    con <- gzfile(path, open = "rt")
    on.exit(close(con), add = TRUE)
    mat <- Matrix::readMM(con)
  } else {
    mat <- Matrix::readMM(path)
  }
  as(mat, "CsparseMatrix")
}

find_existing <- function(dir, names) {
  hits <- file.path(dir, names)
  hits <- hits[file.exists(hits)]
  if (!length(hits)) {
    stop("Missing expected file in ", dir, ": ", paste(names, collapse = " or "))
  }
  hits[[1]]
}

project_root <- normalizePath(arg_value("--project-root", find_project_root()), mustWork = TRUE)
sample_sheet <- normalizePath(
  arg_value("--sample-sheet", file.path(project_root, "metadata", "samples.tsv")),
  mustWork = TRUE
)
qc_metadata_path <- normalizePath(
  arg_value("--qc-metadata", file.path(project_root, "results", "qc", "all_cell_qc_metadata.tsv.gz")),
  mustWork = TRUE
)
outdir <- normalizePath(
  arg_value("--outdir", file.path(project_root, "results", "qc", "filtered_seurat")),
  mustWork = FALSE
)
prefix <- arg_value("--prefix", "np_filtered_qc")
sample_arg <- arg_value("--sample", "")
sample_filter <- if (nzchar(sample_arg)) strsplit(sample_arg, ",", fixed = TRUE)[[1]] else character()
dry_run <- flag_present("--dry-run")
keep_non_hq <- flag_present("--keep-non-hq")
min_cells_per_gene <- as.integer(arg_value("--min-cells-per-gene", "3"))
max_mito <- parse_number("--max-mito", "0.25")
max_ambient <- parse_number("--max-ambient", "Inf")
max_doublet <- parse_number("--max-doublet", "Inf")
max_cells_per_sample <- as.integer(arg_value("--max-cells-per-sample", "0"))
nfeatures <- as.integer(arg_value("--nfeatures", "3000"))
npcs <- as.integer(arg_value("--npcs", "30"))
resolution <- as.numeric(arg_value("--resolution", "0.5"))
seed <- as.integer(arg_value("--seed", "1"))

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

samples <- read.delim(sample_sheet, stringsAsFactors = FALSE, check.names = FALSE)
required_sample_cols <- c("sample_id", "condition", "replicate", "matrix_dir")
missing_sample_cols <- setdiff(required_sample_cols, colnames(samples))
if (length(missing_sample_cols)) {
  stop("samples.tsv is missing columns: ", paste(missing_sample_cols, collapse = ", "))
}
if (length(sample_filter)) {
  samples <- samples[samples$sample_id %in% sample_filter, , drop = FALSE]
}
if (!nrow(samples)) stop("No samples selected.")

qc_meta <- read_tsv_auto(qc_metadata_path, header = TRUE)
required_qc_cols <- c(
  "cell_id", "sample_id", "condition", "replicate", "cell_barcode",
  "n_genes", "n_UMIs", "mito_frac", "is_HQ", "initial_qc_pass"
)
missing_qc_cols <- setdiff(required_qc_cols, colnames(qc_meta))
if (length(missing_qc_cols)) {
  stop("QC metadata is missing columns: ", paste(missing_qc_cols, collapse = ", "))
}
qc_meta <- qc_meta[qc_meta$sample_id %in% samples$sample_id, , drop = FALSE]

keep <- as_flag(qc_meta$initial_qc_pass)
if (!keep_non_hq) keep <- keep & as_flag(qc_meta$is_HQ)
if (is.finite(max_mito)) {
  keep <- keep & (is.na(qc_meta$mito_frac) | qc_meta$mito_frac <= max_mito)
}
if ("ambient_frac_decontx" %in% colnames(qc_meta) && is.finite(max_ambient)) {
  keep <- keep & (is.na(qc_meta$ambient_frac_decontx) | qc_meta$ambient_frac_decontx <= max_ambient)
}
if ("doublet_score" %in% colnames(qc_meta) && is.finite(max_doublet)) {
  keep <- keep & (is.na(qc_meta$doublet_score) | qc_meta$doublet_score <= max_doublet)
}
qc_meta$keep_filtered <- keep

filter_summary <- do.call(rbind, lapply(samples$sample_id, function(sample_id) {
  x <- qc_meta[qc_meta$sample_id == sample_id, , drop = FALSE]
  kept <- x[x$keep_filtered, , drop = FALSE]
  data.frame(
    sample_id = sample_id,
    condition = unique(x$condition)[1],
    input_cells = nrow(x),
    kept_cells = nrow(kept),
    kept_fraction = if (nrow(x)) nrow(kept) / nrow(x) else NA_real_,
    median_n_genes_kept = if (nrow(kept)) median(kept$n_genes, na.rm = TRUE) else NA_real_,
    median_n_UMIs_kept = if (nrow(kept)) median(kept$n_UMIs, na.rm = TRUE) else NA_real_,
    median_mito_frac_kept = if (nrow(kept)) median(kept$mito_frac, na.rm = TRUE) else NA_real_,
    stringsAsFactors = FALSE
  )
}))

summary_path <- file.path(outdir, paste0(prefix, "_filter_summary.tsv"))
write.table(filter_summary, summary_path, sep = "\t", quote = FALSE, row.names = FALSE)
print(filter_summary)

if (dry_run) {
  message("Dry run only. Filter summary written to: ", summary_path)
  quit(save = "no", status = 0)
}

set.seed(seed)
counts_list <- list()
meta_list <- list()

for (i in seq_len(nrow(samples))) {
  row <- samples[i, , drop = FALSE]
  sample_id <- row[["sample_id"]]
  message("Loading filtered matrix for ", sample_id)

  sample_meta <- qc_meta[qc_meta$sample_id == sample_id & qc_meta$keep_filtered, , drop = FALSE]
  if (!nrow(sample_meta)) {
    warning("No cells kept for sample ", sample_id)
    next
  }
  if (max_cells_per_sample > 0 && nrow(sample_meta) > max_cells_per_sample) {
    sample_meta <- sample_meta[sample(seq_len(nrow(sample_meta)), max_cells_per_sample), , drop = FALSE]
  }

  matrix_dir <- row[["matrix_dir"]]
  barcodes <- read_tsv_auto(find_existing(matrix_dir, c("barcodes.tsv.gz", "barcodes.tsv")))[[1]]
  features <- read_tsv_auto(find_existing(matrix_dir, c("features.tsv.gz", "features.tsv")))
  counts <- read_mtx_auto(find_existing(matrix_dir, c("matrix.mtx.gz", "matrix.mtx")))
  rownames(counts) <- make.unique(features[[2]])
  colnames(counts) <- barcodes

  selected_barcodes <- sample_meta$cell_barcode
  missing_barcodes <- setdiff(selected_barcodes, colnames(counts))
  if (length(missing_barcodes)) {
    stop("Filtered barcodes missing from matrix for ", sample_id, ": ", length(missing_barcodes))
  }

  sample_meta <- sample_meta[match(selected_barcodes, sample_meta$cell_barcode), , drop = FALSE]
  counts <- counts[, selected_barcodes, drop = FALSE]
  colnames(counts) <- sample_meta$cell_id
  rownames(sample_meta) <- sample_meta$cell_id

  counts_list[[sample_id]] <- counts
  meta_list[[sample_id]] <- sample_meta
}

if (!length(counts_list)) stop("No filtered matrices were loaded.")

message("Combining samples")
combined_counts <- do.call(cbind, counts_list)
combined_meta <- do.call(rbind, unname(meta_list))
rownames(combined_meta) <- combined_meta$cell_id
combined_meta <- combined_meta[colnames(combined_counts), , drop = FALSE]
if (anyNA(combined_meta$sample_id)) {
  stop("Metadata alignment failed after combining samples.")
}

gene_detected_cells <- Matrix::rowSums(combined_counts > 0)
keep_genes <- gene_detected_cells >= min_cells_per_gene
message("Keeping ", sum(keep_genes), " genes detected in at least ", min_cells_per_gene, " cells")
combined_counts <- combined_counts[keep_genes, , drop = FALSE]

message("Creating Seurat object")
seu <- CreateSeuratObject(
  counts = combined_counts,
  meta.data = combined_meta,
  project = "NP_fastq",
  min.cells = 0,
  min.features = 0
)

DefaultAssay(seu) <- "RNA"
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = nfeatures, verbose = FALSE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = npcs, verbose = FALSE)
seu <- FindNeighbors(seu, dims = seq_len(npcs), verbose = FALSE)
seu <- FindClusters(seu, resolution = resolution, verbose = FALSE)
seu <- RunUMAP(seu, dims = seq_len(npcs), verbose = FALSE)

rds_path <- file.path(outdir, paste0(prefix, "_seurat.rds"))
saveRDS(seu, rds_path)

filtered_meta_path <- file.path(outdir, paste0(prefix, "_cell_metadata.tsv.gz"))
con <- gzfile(filtered_meta_path, open = "wt")
write.table(seu@meta.data, con, sep = "\t", quote = FALSE, row.names = TRUE)
close(con)

object_summary <- data.frame(
  object = prefix,
  cells = ncol(seu),
  genes = nrow(seu),
  variable_features = length(VariableFeatures(seu)),
  pcs = npcs,
  resolution = resolution,
  min_cells_per_gene = min_cells_per_gene,
  rds_path = rds_path,
  metadata_path = filtered_meta_path,
  stringsAsFactors = FALSE
)
write.table(
  object_summary,
  file.path(outdir, paste0(prefix, "_object_summary.tsv")),
  sep = "\t", quote = FALSE, row.names = FALSE
)
print(object_summary)

plot_dim <- function(group_by, file_name, label = FALSE) {
  p <- DimPlot(seu, reduction = "umap", group.by = group_by, label = label, pt.size = 0.05) +
    theme_bw(base_size = 9) +
    theme(legend.position = "right")
  ggsave(file.path(outdir, file_name), p, width = 8, height = 6, dpi = 220)
}

plot_dim("sample_id", paste0(prefix, "_umap_by_sample.png"))
plot_dim("condition", paste0(prefix, "_umap_by_condition.png"))
plot_dim("seurat_clusters", paste0(prefix, "_umap_by_cluster.png"), label = TRUE)

qc_features <- intersect(
  c("n_genes", "n_UMIs", "mito_frac", "ambient_frac_decontx", "doublet_score", "nuclear_frac"),
  colnames(seu@meta.data)
)
if (length(qc_features)) {
  umap <- as.data.frame(Embeddings(seu, reduction = "umap"))
  colnames(umap) <- c("UMAP_1", "UMAP_2")
  plot_features <- qc_features[vapply(qc_features, function(feature) {
    values <- suppressWarnings(as.numeric(seu@meta.data[[feature]]))
    values <- values[!is.na(values)]
    length(values) > 0 && length(unique(values)) > 1
  }, logical(1))]
  if (length(plot_features)) {
    qc_long <- do.call(rbind, lapply(plot_features, function(feature) {
      data.frame(
        UMAP_1 = umap$UMAP_1,
        UMAP_2 = umap$UMAP_2,
        metric = feature,
        value = suppressWarnings(as.numeric(seu@meta.data[[feature]])),
        stringsAsFactors = FALSE
      )
    }))
    p_qc <- ggplot(qc_long, aes(x = UMAP_1, y = UMAP_2, color = value)) +
      geom_point(size = 0.05, alpha = 0.75) +
      scale_color_viridis_c(na.value = "grey85") +
      facet_wrap(~metric, scales = "free") +
      theme_bw(base_size = 9) +
      theme(legend.position = "right")
    ggsave(file.path(outdir, paste0(prefix, "_umap_qc_metrics.png")), p_qc, width = 12, height = 8, dpi = 220)
  }
}

p_elbow <- ElbowPlot(seu, ndims = npcs) + theme_bw(base_size = 9)
ggsave(file.path(outdir, paste0(prefix, "_pca_elbow.png")), p_elbow, width = 6, height = 4, dpi = 220)

session_path <- file.path(outdir, paste0(prefix, "_sessionInfo.txt"))
sink(session_path)
print(sessionInfo())
sink()

message("Done.")
message("Seurat object: ", rds_path)
message("Filtered metadata: ", filtered_meta_path)
