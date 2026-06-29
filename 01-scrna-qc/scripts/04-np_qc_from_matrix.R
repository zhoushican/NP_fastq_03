suppressPackageStartupMessages({
  library(Matrix)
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

project_root <- normalizePath(arg_value("--project-root", find_project_root()), mustWork = TRUE)
sample_sheet <- normalizePath(
  arg_value("--sample-sheet", file.path(project_root, "metadata", "samples.tsv")),
  mustWork = TRUE
)
outdir <- normalizePath(
  arg_value("--outdir", file.path(project_root, "results", "qc")),
  mustWork = FALSE
)
dry_run <- flag_present("--dry-run")
combine_only <- flag_present("--combine-only")
sample_arg <- arg_value("--sample", "")
sample_filter <- if (nzchar(sample_arg)) strsplit(sample_arg, ",", fixed = TRUE)[[1]] else character()
run_tag <- if (length(sample_filter)) {
  paste0("_", gsub("[^A-Za-z0-9_.-]+", "_", paste(sample_filter, collapse = "_")))
} else {
  ""
}
min_genes <- as.numeric(arg_value("--min-genes", "200"))
min_umis <- as.numeric(arg_value("--min-umis", "500"))
max_mito <- as.numeric(arg_value("--max-mito", "0.25"))
hq_min_genes <- as.numeric(arg_value("--hq-min-genes", "500"))
chrY_genes_path <- normalizePath(
  arg_value("--chrY-genes", file.path(project_root, "01-scrna-qc", "data", "chrY_genes.txt")),
  mustWork = FALSE
)
doublet_seed <- as.integer(arg_value("--doublet-seed", "1"))
skip_advanced_qc <- flag_present("--skip-advanced-qc")
skip_decontx <- skip_advanced_qc || flag_present("--skip-decontx")
skip_doublet <- skip_advanced_qc || flag_present("--skip-doublet")
skip_cell_cycle <- skip_advanced_qc || flag_present("--skip-cell-cycle")

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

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

count_lines_auto <- function(path) {
  con <- open_text(path)
  on.exit(close(con), add = TRUE)
  n <- 0L
  repeat {
    chunk <- readLines(con, n = 100000, warn = FALSE)
    if (!length(chunk)) break
    n <- n + length(chunk)
  }
  n
}

matrix_dims_auto <- function(path) {
  con <- open_text(path)
  on.exit(close(con), add = TRUE)
  repeat {
    line <- readLines(con, n = 1, warn = FALSE)
    if (!length(line)) stop("MatrixMarket header not found: ", path)
    if (!grepl("^%", line)) {
      vals <- as.integer(strsplit(line, "\\s+")[[1]])
      if (length(vals) < 3) stop("Invalid MatrixMarket dimension line: ", path)
      return(vals[1:3])
    }
  }
}

find_existing <- function(dir, names) {
  hits <- file.path(dir, names)
  hits <- hits[file.exists(hits)]
  if (!length(hits)) {
    stop("Missing expected file in ", dir, ": ", paste(names, collapse = " or "))
  }
  hits[[1]]
}

safe_fraction <- function(counts, genes) {
  genes <- intersect(genes, rownames(counts))
  if (!length(genes)) return(rep(NA_real_, ncol(counts)))
  denom <- Matrix::colSums(counts)
  frac <- rep(NA_real_, ncol(counts))
  keep <- denom > 0
  frac[keep] <- Matrix::colSums(counts[genes, keep, drop = FALSE]) / denom[keep]
  frac
}

median_na <- function(x) {
  if (all(is.na(x))) return(NA_real_)
  median(x, na.rm = TRUE)
}

require_namespaces <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing R packages required for advanced QC: ", paste(missing, collapse = ", "))
  }
}

load_chrY_genes <- function(path) {
  if (!file.exists(path)) {
    warning("chrY gene file not found: ", path, ". chrY_frac will be NA.")
    return(character())
  }
  unique(readLines(path, warn = FALSE))
}

add_advanced_qc <- function(counts, cell_qc, sample_id) {
  cell_qc$is_HQ <- cell_qc$n_genes >= hq_min_genes
  cell_qc$ambient_frac_decontx <- NA_real_
  cell_qc$doublet_score <- NA_real_
  cell_qc$phase <- NA_character_
  cell_qc$s_score <- NA_real_
  cell_qc$g2m_score <- NA_real_

  if (skip_decontx && skip_doublet && skip_cell_cycle) {
    return(cell_qc)
  }

  hq_cells <- cell_qc$cell_barcode[cell_qc$is_HQ]
  if (!length(hq_cells)) {
    warning("No HQ cells for advanced QC in sample ", sample_id)
    return(cell_qc)
  }

  if (!skip_decontx) {
    require_namespaces(c("celda", "SingleCellExperiment", "SummarizedExperiment"))
  }
  if (!skip_doublet || !skip_cell_cycle) {
    require_namespaces(c("Seurat"))
  }

  counts_hq <- counts[, hq_cells, drop = FALSE]
  hq_meta <- cell_qc[cell_qc$is_HQ, , drop = FALSE]
  rownames(hq_meta) <- hq_meta$cell_barcode

  if (!skip_decontx) {
    message("  decontX ambient RNA: ", sample_id)
    sce <- SingleCellExperiment::SingleCellExperiment(
      assays = list(counts = counts_hq),
      colData = hq_meta
    )
    sce <- celda::decontX(sce)
    sce_meta <- as.data.frame(SummarizedExperiment::colData(sce))
    idx <- match(rownames(sce_meta), cell_qc$cell_barcode)
    keep <- !is.na(idx)
    cell_qc$ambient_frac_decontx[idx[keep]] <- sce_meta$decontX_contamination[keep]
  }

  seu <- NULL
  if (!skip_doublet || !skip_cell_cycle) {
    seu <- Seurat::CreateSeuratObject(
      counts = counts_hq,
      meta.data = hq_meta
    )
  }

  if (!skip_doublet) {
    require_namespaces(c("RANN"))
    message("  doublet score: ", sample_id)
    seu <- Seurat::FindVariableFeatures(
      seu,
      selection.method = "vst",
      nfeatures = 2000,
      verbose = FALSE
    )
    source(file.path(project_root, "01-scrna-qc", "R", "doubletFinder.R"))
    set.seed(doublet_seed)
    df <- doubletFinder(
      data = counts_hq,
      select.genes = Seurat::VariableFeatures(seu)
    )
    doublet_score <- df[[1]]
    idx <- match(names(doublet_score), cell_qc$cell_barcode)
    keep <- !is.na(idx)
    cell_qc$doublet_score[idx[keep]] <- doublet_score[keep]
  }

  if (!skip_cell_cycle) {
    message("  cell cycle score: ", sample_id)
    seu <- Seurat::NormalizeData(seu, verbose = FALSE)
    s_genes <- intersect(Seurat::cc.genes.updated.2019$s.genes, rownames(counts_hq))
    g2m_genes <- intersect(Seurat::cc.genes.updated.2019$g2m.genes, rownames(counts_hq))
    if (length(s_genes) && length(g2m_genes)) {
      seu <- Seurat::CellCycleScoring(
        seu,
        s.features = s_genes,
        g2m.features = g2m_genes,
        set.ident = FALSE
      )
      cc_meta <- seu@meta.data
      idx <- match(rownames(cc_meta), cell_qc$cell_barcode)
      keep <- !is.na(idx)
      cell_qc$phase[idx[keep]] <- cc_meta$Phase[keep]
      cell_qc$s_score[idx[keep]] <- cc_meta$S.Score[keep]
      cell_qc$g2m_score[idx[keep]] <- cc_meta$G2M.Score[keep]
    } else {
      warning("Cell-cycle gene overlap is empty for sample ", sample_id)
    }
  }

  cell_qc
}

samples <- read.delim(sample_sheet, stringsAsFactors = FALSE, check.names = FALSE)
required_cols <- c("sample_id", "condition", "replicate", "matrix_dir", "velocity_sample_id", "velocity_dir")
missing_cols <- setdiff(required_cols, colnames(samples))
if (length(missing_cols)) {
  stop("samples.tsv is missing columns: ", paste(missing_cols, collapse = ", "))
}
if (length(sample_filter)) {
  samples <- samples[samples$sample_id %in% sample_filter, , drop = FALSE]
}
if (!nrow(samples)) stop("No samples selected.")

chrY_genes <- load_chrY_genes(chrY_genes_path)

validate_one <- function(row) {
  matrix_dir <- row[["matrix_dir"]]
  velocity_dir <- row[["velocity_dir"]]
  barcodes_path <- find_existing(matrix_dir, c("barcodes.tsv.gz", "barcodes.tsv"))
  features_path <- find_existing(matrix_dir, c("features.tsv.gz", "features.tsv"))
  matrix_path <- find_existing(matrix_dir, c("matrix.mtx.gz", "matrix.mtx"))
  v_barcodes_path <- find_existing(velocity_dir, c("barcodes.tsv.gz", "barcodes.tsv"))
  spliced_path <- find_existing(velocity_dir, c("spliced.mtx.gz", "spliced.mtx"))
  unspliced_path <- find_existing(velocity_dir, c("unspliced.mtx.gz", "unspliced.mtx"))

  matrix_dims <- matrix_dims_auto(matrix_path)
  spliced_dims <- matrix_dims_auto(spliced_path)
  unspliced_dims <- matrix_dims_auto(unspliced_path)
  data.frame(
    sample_id = row[["sample_id"]],
    condition = row[["condition"]],
    matrix_rows = matrix_dims[[1]],
    matrix_cols = matrix_dims[[2]],
    matrix_nnz = matrix_dims[[3]],
    barcode_lines = count_lines_auto(barcodes_path),
    feature_lines = count_lines_auto(features_path),
    velocity_sample_id = row[["velocity_sample_id"]],
    spliced_rows = spliced_dims[[1]],
    spliced_cols = spliced_dims[[2]],
    spliced_nnz = spliced_dims[[3]],
    unspliced_rows = unspliced_dims[[1]],
    unspliced_cols = unspliced_dims[[2]],
    unspliced_nnz = unspliced_dims[[3]],
    velocity_barcode_lines = count_lines_auto(v_barcodes_path),
    matrix_is_gzip = is_gzip(matrix_path),
    barcodes_is_gzip = is_gzip(barcodes_path),
    stringsAsFactors = FALSE
  )
}

validation <- do.call(rbind, lapply(seq_len(nrow(samples)), function(i) validate_one(samples[i, ])))
validation$matrix_barcode_match <- validation$matrix_cols == validation$barcode_lines
validation$matrix_feature_match <- validation$matrix_rows == validation$feature_lines
validation$velocity_barcode_match <- validation$spliced_cols == validation$velocity_barcode_lines
validation$matrix_velocity_cell_match <- validation$matrix_cols == validation$spliced_cols
write.table(
  validation,
  file.path(outdir, paste0("input_validation", run_tag, ".tsv")),
  sep = "\t", quote = FALSE, row.names = FALSE
)

if (dry_run) {
  print(validation)
  quit(save = "no", status = if (all(validation$matrix_barcode_match &
    validation$matrix_feature_match &
    validation$velocity_barcode_match &
    validation$matrix_velocity_cell_match)) 0 else 1)
}

process_one <- function(row) {
  sample_id <- row[["sample_id"]]
  message("Processing ", sample_id)
  matrix_dir <- row[["matrix_dir"]]
  velocity_dir <- row[["velocity_dir"]]

  barcodes <- read_tsv_auto(find_existing(matrix_dir, c("barcodes.tsv.gz", "barcodes.tsv")))[[1]]
  features <- read_tsv_auto(find_existing(matrix_dir, c("features.tsv.gz", "features.tsv")))
  counts <- read_mtx_auto(find_existing(matrix_dir, c("matrix.mtx.gz", "matrix.mtx")))
  rownames(counts) <- make.unique(features[[2]])
  colnames(counts) <- barcodes

  n_umis <- Matrix::colSums(counts)
  cell_qc <- data.frame(
    cell_id = paste(sample_id, barcodes, sep = "_"),
    sample_id = sample_id,
    condition = row[["condition"]],
    replicate = row[["replicate"]],
    cell_barcode = barcodes,
    n_genes = Matrix::colSums(counts > 0),
    n_UMIs = n_umis,
    mito_frac = safe_fraction(counts, grep("^MT-", rownames(counts), value = TRUE)),
    chrY_frac = safe_fraction(counts, chrY_genes),
    hbb_frac = safe_fraction(
      counts,
      c("HBA1", "HBA2", "HBB", "HBD", "HBE1", "HBG1", "HBG2", "HBM", "HBQ1", "HBZ")
    ),
    stringsAsFactors = FALSE
  )
  cell_qc$hbb_score <- cell_qc$hbb_frac
  cell_qc <- add_advanced_qc(counts, cell_qc, sample_id)

  v_barcodes <- read_tsv_auto(find_existing(velocity_dir, c("barcodes.tsv.gz", "barcodes.tsv")))[[1]]
  spliced <- read_mtx_auto(find_existing(velocity_dir, c("spliced.mtx.gz", "spliced.mtx")))
  unspliced <- read_mtx_auto(find_existing(velocity_dir, c("unspliced.mtx.gz", "unspliced.mtx")))
  velo_qc <- data.frame(
    cell_barcode = v_barcodes,
    spliced_UMIs = Matrix::colSums(spliced),
    unspliced_UMIs = Matrix::colSums(unspliced),
    stringsAsFactors = FALSE
  )
  denom <- velo_qc$spliced_UMIs + velo_qc$unspliced_UMIs
  velo_qc$nuclear_frac <- ifelse(denom > 0, velo_qc$unspliced_UMIs / denom, NA_real_)

  cell_qc <- merge(cell_qc, velo_qc, by = "cell_barcode", all.x = TRUE, sort = FALSE)
  cell_qc$initial_qc_pass <- with(
    cell_qc,
    n_genes >= min_genes & n_UMIs >= min_umis & (is.na(mito_frac) | mito_frac <= max_mito)
  )

  sample_out <- file.path(outdir, sample_id)
  dir.create(sample_out, showWarnings = FALSE, recursive = TRUE)
  con <- gzfile(file.path(sample_out, "cell_qc_metadata.tsv.gz"), open = "wt")
  write.table(cell_qc, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)

  data.frame(
    sample_id = sample_id,
    condition = row[["condition"]],
    cells = nrow(cell_qc),
    median_n_genes = median(cell_qc$n_genes),
    median_n_UMIs = median(cell_qc$n_UMIs),
    median_mito_frac = median_na(cell_qc$mito_frac),
    median_chrY_frac = median_na(cell_qc$chrY_frac),
    median_hbb_score = median_na(cell_qc$hbb_score),
    median_nuclear_frac = median_na(cell_qc$nuclear_frac),
    median_ambient_frac_decontx = median_na(cell_qc$ambient_frac_decontx),
    median_doublet_score = median_na(cell_qc$doublet_score),
    hq_metric_cells = sum(cell_qc$is_HQ),
    cell_cycle_scored_cells = sum(!is.na(cell_qc$phase)),
    initial_qc_pass_cells = sum(cell_qc$initial_qc_pass),
    velocity_overlap_cells = sum(!is.na(cell_qc$nuclear_frac)),
    stringsAsFactors = FALSE
  )
}

if (combine_only) {
  message("Combining existing per-sample QC outputs")
} else {
  summaries <- do.call(rbind, lapply(seq_len(nrow(samples)), function(i) process_one(samples[i, ])))
  write.table(
    summaries,
    file.path(outdir, paste0("sample_qc_summary", run_tag, ".tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}

all_meta <- do.call(rbind, lapply(samples$sample_id, function(sample_id) {
  read_tsv_auto(file.path(outdir, sample_id, "cell_qc_metadata.tsv.gz"), header = TRUE)
}))
con <- gzfile(file.path(outdir, paste0("all_cell_qc_metadata", run_tag, ".tsv.gz")), open = "wt")
write.table(all_meta, con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)

p1 <- ggplot(all_meta, aes(x = n_UMIs, y = n_genes, color = condition)) +
  geom_point(size = 0.15, alpha = 0.25) +
  scale_x_log10() +
  scale_y_log10() +
  facet_wrap(~sample_id, scales = "free") +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom")
ggsave(file.path(outdir, paste0("qc_nUMI_nGene_by_sample", run_tag, ".png")), p1, width = 10, height = 7, dpi = 220)

p2 <- ggplot(all_meta, aes(x = sample_id, y = mito_frac, fill = condition)) +
  geom_violin(scale = "width", linewidth = 0.2) +
  coord_cartesian(ylim = c(0, stats::quantile(all_meta$mito_frac, 0.99, na.rm = TRUE))) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
ggsave(file.path(outdir, paste0("qc_mito_by_sample", run_tag, ".png")), p2, width = 8, height = 5, dpi = 220)

if (exists("summaries")) {
  print(summaries)
}
