## Shared config for NP_fastq_03 Track B differential abundance / pseudobulk.

np_epi_da_config <- function() {
  list(
    input_qs = "../../results/epi_integration/NP_epithelial_integrated/harmony/seurat_object.qs",
    sample_map_file = "../../metadata/samples.tsv",
    out_root = "../../results/epithelial_da",
    celltype_col = "epithelial_subtype",
    sample_col = "sample_id",
    group_col = "np_endotype",
    group_levels = c("control", "nECRSwNP", "ECRSwNP"),
    reduc_use = "harmony",
    milo_k = 30L,
    milo_d = 30L,
    milo_prop = 0.1,
    fdr_cutoff = 0.1,
    logfc_cutoff = 0.5,
    augur_n_threads = 4L,
    augur_n_subsamples = 10L,
    augur_subsample_size = 20L,
    augur_folds = 2L,
    augur_max_cells_per_type = 400L,
    augur_rf_trees = 50L,
    pb_min_cells_per_sample = 30L,
    pb_min_samples_per_group = 2L,
    pb_min_cells_per_group_total = 50L,
    pb_min_total_cells = 300L,
    pb_fdr_cut = 0.05,
    pb_lfc_cut = 0.25
  )
}

load_np_epi_da_seurat <- function(cfg = np_epi_da_config()) {
  stopifnot(file.exists(cfg$input_qs))
  seu <- qs::qread(cfg$input_qs)

  if (!cfg$group_col %in% colnames(seu@meta.data)) {
    sample_map <- data.table::fread(cfg$sample_map_file)
    stopifnot(all(c(cfg$sample_col, cfg$group_col) %in% colnames(sample_map)))
    endotype_map <- setNames(as.character(sample_map[[cfg$group_col]]), sample_map[[cfg$sample_col]])
    group_vec <- factor(endotype_map[as.character(seu@meta.data[[cfg$sample_col]])], levels = cfg$group_levels)
    names(group_vec) <- rownames(seu@meta.data)
    seu <- Seurat::AddMetaData(seu, group_vec, col.name = cfg$group_col)
  }

  seu$group <- factor(as.character(seu@meta.data[[cfg$group_col]]), levels = cfg$group_levels)
  seu$celltype <- as.character(seu@meta.data[[cfg$celltype_col]])
  seu$sample <- as.character(seu@meta.data[[cfg$sample_col]])

  if (any(is.na(seu$group))) {
    bad <- unique(seu$sample[is.na(seu$group)])
    stop("Missing group for samples: ", paste(bad, collapse = ", "))
  }

  seu
}

pairwise_contrasts <- function(cfg = np_epi_da_config()) {
  list(
    ECRSwNP_vs_control = "groupECRSwNP - groupcontrol",
    nECRSwNP_vs_control = "groupnECRSwNP - groupcontrol",
    ECRSwNP_vs_nECRSwNP = "groupECRSwNP - groupnECRSwNP"
  )
}

pairwise_groups <- function(cfg = np_epi_da_config()) {
  list(
    ECRSwNP_vs_control = c("control", "ECRSwNP"),
    nECRSwNP_vs_control = c("control", "nECRSwNP"),
    ECRSwNP_vs_nECRSwNP = c("nECRSwNP", "ECRSwNP")
  )
}

prep_out_dir <- function(subdir, cfg = np_epi_da_config()) {
  out_dir <- file.path(cfg$out_root, subdir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_dir
}
