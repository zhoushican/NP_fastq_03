## Shared config for NP_fastq_03 formal v3-main5 gene programs / pathway activity.
##
## Formal branch: seurat_object_clean_main5_v1.qs
## Do NOT mix with v3_ccreg / Track B / local divergent v3 naming.

np_epi_program_config <- function() {
  variant <- Sys.getenv("NP_EPI_PROGRAM_VARIANT", "v3_main5_v1")
  scope <- Sys.getenv("NP_EPI_PROGRAM_SCOPE", "global")
  ## scope: global | lineage_Basal | lineage_Suprabasal | lineage_Secretory | pathway_full

  out_root <- Sys.getenv("NP_EPI_PROGRAM_OUT", "")
  if (!nzchar(out_root)) {
    out_root <- file.path("../../results", paste0("epithelial_program_", variant), scope)
  }

  parents_env <- Sys.getenv("NP_EPI_PROGRAM_PARENTS", "")
  keep_parents <- if (nzchar(parents_env)) {
    trimws(strsplit(parents_env, ",", fixed = TRUE)[[1]])
  } else {
    c("Basal", "Suprabasal", "Secretory", "Ciliated", "Glandular")
  }

  list(
    input_qs = Sys.getenv(
      "NP_EPI_PROGRAM_INPUT",
      "../../results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_main5_v1.qs"
    ),
    sample_map_file = "../../metadata/samples.tsv",
    out_root = out_root,
    variant = variant,
    scope = scope,
    celltype_col = "epithelial_parent_final",
    subtype_col = "epithelial_subtype_final",
    sample_col = "sample_id",
    group_col = "np_endotype",
    group_levels = c("control", "nECRSwNP", "ECRSwNP"),
    keep_parents = keep_parents,
    balance_sample_parent = tolower(Sys.getenv("NP_CNMF_BALANCE", "true")) %in% c("1", "true", "yes"),
    max_cells_per_sample_parent = as.integer(Sys.getenv("NP_CNMF_MAX_PER_SAMPLE_PARENT", "400")),
    reduc_use = "harmony",
    umap_key = "umap",
    progeny_rds = "../data/progeny_net.rds",
    metabolism_gmt = "../data/signatures/KEGG_metabolism_nc.gmt",
    hallmark_gmt = "../../04-grn/data/resource/h.all.v2022.1.Hs.symbols.gmt",
    cnmf_k = as.integer(Sys.getenv("CNMF_K", "16")),
    cnmf_components = as.integer(strsplit(
      Sys.getenv("CNMF_COMPONENTS", "8,10,12,14,16,18,20"), ",", fixed = TRUE
    )[[1]]),
    cnmf_n_iter = as.integer(Sys.getenv("CNMF_N_ITER", "20")),
    cnmf_workers = as.integer(Sys.getenv("CNMF_WORKERS", "8")),
    cnmf_highvar_genes = as.integer(Sys.getenv("CNMF_HIGHVAR", "2000")),
    cnmf_density_threshold = as.numeric(Sys.getenv("CNMF_DENSITY", "0.02")),
    focus_celltypes = c("Basal", "Suprabasal", "Secretory"),
    focus_pathways = c("TGFb", "TNFa", "Hypoxia", "PI3K", "MAPK", "NFkB", "Trail")
  )
}

balance_sample_parent_cells <- function(seu, cfg) {
  meta <- seu@meta.data
  sample_id <- as.character(meta[[cfg$sample_col]])
  parent <- as.character(meta[[cfg$celltype_col]])
  cells <- colnames(seu)
  key <- paste(sample_id, parent, sep = "||")
  set.seed(20260719)
  keep <- unlist(lapply(split(cells, key), function(cc) {
    if (length(cc) <= cfg$max_cells_per_sample_parent) {
      return(cc)
    }
    sample(cc, cfg$max_cells_per_sample_parent)
  }), use.names = FALSE)
  message(
    "Balanced sample×parent: kept ", length(keep), "/", ncol(seu),
    " (max ", cfg$max_cells_per_sample_parent, " per stratum)"
  )
  ## write stratum table next to out_root if available later by caller
  seu[, keep]
}

load_np_epi_program_seurat <- function(cfg = np_epi_program_config(), balance = NULL) {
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

  if (length(cfg$keep_parents)) {
    keep <- seu$celltype %in% cfg$keep_parents
    if (!all(keep)) {
      message(
        "Filtering parents [", paste(cfg$keep_parents, collapse = ","), "]: ",
        sum(keep), "/", length(keep)
      )
      seu <- seu[, which(keep)]
    }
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

  do_bal <- if (is.null(balance)) cfg$balance_sample_parent else isTRUE(balance)
  if (do_bal) {
    seu <- balance_sample_parent_cells(seu, cfg)
  }

  seu
}

prep_program_out_dir <- function(subdir, cfg = np_epi_program_config()) {
  out_dir <- file.path(cfg$out_root, subdir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_dir
}
