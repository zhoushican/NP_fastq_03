## Shared config for NP_fastq_03 Track B gene programs / pathway activity.

np_epi_program_config <- function() {
  list(
    input_qs = "../../results/epi_integration/NP_epithelial_integrated/harmony/seurat_object.qs",
    sample_map_file = "../../metadata/samples.tsv",
    out_root = "../../results/epithelial_program",
    celltype_col = "epithelial_subtype",
    sample_col = "sample_id",
    group_col = "np_endotype",
    group_levels = c("control", "nECRSwNP", "ECRSwNP"),
    reduc_use = "harmony",
    umap_key = "umap",
    progeny_rds = "../data/progeny_net.rds",
    metabolism_gmt = "../data/signatures/KEGG_metabolism_nc.gmt",
    hallmark_gmt = "../../04-grn/data/resource/h.all.v2022.1.Hs.symbols.gmt",
    cnmf_k = 16L,
    cnmf_components = c(8L, 10L, 12L, 14L, 16L, 18L, 20L),
    cnmf_n_iter = 20L,
    cnmf_workers = 8L,
    cnmf_highvar_genes = 2000L,
    cnmf_density_threshold = 0.02,
    focus_celltypes = c("Suprabasal", "Glandular", "Secretory_Club", "Goblet"),
    focus_pathways = c("TGFb", "TNFa", "Hypoxia", "PI3K", "MAPK", "NFkB", "Trail")
  )
}

load_np_epi_program_seurat <- function(cfg = np_epi_program_config()) {
  stopifnot(file.exists(cfg$input_qs))
  seu <- qs::qread(cfg$input_qs)

  if (!cfg$group_col %in% colnames(seu@meta.data)) {
    sample_map <- data.table::fread(cfg$sample_map_file)
    stopifnot(all(c(cfg$sample_col, cfg$group_col) %in% colnames(sample_map)))
    endotype_map <- setNames(
      as.character(sample_map[[cfg$group_col]]),
      sample_map[[cfg$sample_col]]
    )
    group_vec <- factor(
      endotype_map[as.character(seu@meta.data[[cfg$sample_col]])],
      levels = cfg$group_levels
    )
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

  if (!all(c("umap_1", "umap_2") %in% colnames(seu@meta.data))) {
    if (!cfg$umap_key %in% names(seu@reductions)) {
      stop("UMAP reduction missing in Seurat object.")
    }
    emb <- Seurat::Embeddings(seu, cfg$umap_key)
    umap_df <- data.frame(
      umap_1 = emb[, 1],
      umap_2 = emb[, 2],
      row.names = rownames(emb)
    )
    seu <- Seurat::AddMetaData(seu, umap_df)
  }

  seu
}

prep_program_out_dir <- function(subdir, cfg = np_epi_program_config()) {
  out_dir <- file.path(cfg$out_root, subdir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_dir
}
