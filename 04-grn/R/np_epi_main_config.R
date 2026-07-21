## Shared paths for NP_fastq_03 formal v3-main5 pySCENIC workflow.
##
## Input: course_consistent_82409_v3 → seurat_object_clean_main5_v1.qs
## Do NOT mix with v3_ccreg / Track B.

resolve_np_epi_variant <- function() {
  v <- Sys.getenv("NP_EPI_VARIANT", unset = NA)
  if (is.na(v) || v == "main5_v1") return("main5_v1")
  if (v == "main5_v1_local") return("main5_v1_local")
  if (identical(v, "")) return("")
  if (v %in% c("5ct", "main5")) return("main5_v1")
  v
}

np_epi_variant_tag <- function() {
  v <- resolve_np_epi_variant()
  if (nzchar(v)) paste0("_", v) else ""
}

np_epi_main_config <- function() {
  variant <- resolve_np_epi_variant()
  tag <- np_epi_variant_tag()
  clean_dir <- "../../results/epi_integration/course_consistent_82409_v3/harmony"
  input_qs <- if (variant %in% c("main5_v1", "main5_v1_local")) {
    file.path(clean_dir, paste0("seurat_object_clean_", variant, ".qs"))
  } else if (nzchar(variant)) {
    file.path(clean_dir, paste0("seurat_object_clean_", variant, ".qs"))
  } else {
    stop("NP_EPI_VARIANT must be main5_v1 for the formal v3-main5 line.")
  }
  list(
    input_qs = input_qs,
    pyscenic_dir = paste0("../../results/grn/np_epi_main_v3", tag, "_pyscenic"),
    after_pyscenic_dir = paste0("../../results/grn/np_epi_main_v3", tag, "_after_pyscenic"),
    cistarget_dir = "../data/cistarget",
    resource_dir = "../data/resource",
    celltype_col = "epithelial_parent_final",
    level3_col = "epithelial_subtype_final",
    group_col = "condition",
    sample_col = "sample_id",
    condition_case = "NP",
    condition_ctrl = "Control",
    focus_level2 = "Suprabasal",
    focal_pathway = NULL,
    secondary_pathway_fallback = "Epithelial_mesenchymal_transition",
    target_genes = c("SERPINB4", "KRT17", "IVL", "MUC5AC", "SCGB1A1"),
    metacell_resolution = 50,
    resolutions = c(10, 20, 30, 40, 50),
    min_cells_per_group = 5,
    ## build metacells inside each sample_id × parent (no cross-sample mixing)
    metacell_within_sample_parent = TRUE,
    min_cells_per_stratum = 15L,
    stratum_resolution = 0.4,
    hallmark_gmt = "../data/resource/h.all.v2022.1.Hs.symbols.gmt",
    gencode_gtf = "../data/resource/gencode.v38.annotation.gtf.gz",
    gencode_rds = "../data/resource/gencode.v38.annotation.gtf.rds",
    sample_map_file = "../../metadata/samples.tsv",
    analysis_mode = "binary"
  )
}

np_epi_config <- function(mode = c("binary", "ecrs", "ecrs_vs_necrs")) {
  cfg <- np_epi_main_config()
  mode <- match.arg(mode)
  cfg$analysis_mode <- mode
  if (mode == "binary") {
    return(cfg)
  }
  tag <- np_epi_variant_tag()
  cfg$group_col <- "np_endotype"
  cfg$condition_ctrl <- "control"
  cfg$condition_case <- "ECRSwNP"
  cfg$after_pyscenic_dir <- paste0("../../results/grn/np_epi_main_v3", tag, "_ecrs_after_pyscenic")
  if (mode == "ecrs_vs_necrs") {
    cfg$condition_ctrl <- "nECRSwNP"
    cfg$after_pyscenic_dir <- paste0(
      "../../results/grn/np_epi_main_v3", tag, "_ecrs_vs_necrs_after_pyscenic"
    )
  }
  cfg
}

get_np_epi_config <- function() {
  np_epi_config(Sys.getenv("NP_EPI_MODE", "binary"))
}

NP_EPI <- get_np_epi_config()

attach_umap_metadata <- function(seu) {
  if (!all(c("umap_1", "umap_2") %in% colnames(seu@meta.data))) {
    if (!"umap" %in% names(seu@reductions)) {
      stop("UMAP reduction missing in Seurat object.")
    }
    emb <- Seurat::Embeddings(seu, "umap")
    seu$umap_1 <- emb[, 1]
    seu$umap_2 <- emb[, 2]
  }
  seu
}

alias_celltype_group <- function(seu, cfg = NP_EPI) {
  seu$celltype <- as.character(seu@meta.data[[cfg$celltype_col]])
  seu$group <- as.character(seu@meta.data[[cfg$group_col]])
  seu
}

get_np_epi_seurat_file <- function(cfg = NP_EPI) {
  if (cfg$analysis_mode == "binary") {
    file.path(cfg$pyscenic_dir, "seurat_object.qs")
  } else {
    cfg$input_qs
  }
}

load_np_epi_seurat <- function(seurat_file = NULL, cfg = NP_EPI) {
  if (is.null(seurat_file)) {
    seurat_file <- get_np_epi_seurat_file(cfg)
  }
  stopifnot(file.exists(seurat_file))
  seu <- repair_epi_main_seurat(qs::qread(seurat_file))
  seu <- attach_umap_metadata(seu)
  alias_celltype_group(seu, cfg)
}

repair_epi_main_seurat <- function(seu) {
  cells_meta <- rownames(seu@meta.data)
  counts <- SeuratObject::LayerData(seu, layer = "counts")
  cells <- intersect(cells_meta, colnames(counts))
  if (length(cells) == 0L) {
    stop("No overlapping cells between metadata and counts layer.")
  }
  if (length(cells) < length(cells_meta)) {
    warning(
      "Dropping ", length(cells_meta) - length(cells),
      " cells absent from counts layer.",
      call. = FALSE
    )
    seu <- seu[, cells]
    cells_meta <- cells
  }
  counts <- counts[, cells_meta, drop = FALSE]
  if (ncol(counts) == ncol(seu[["RNA"]]) && length(SeuratObject::Layers(seu[["RNA"]])) == 1L) {
    return(seu)
  }
  meta <- seu@meta.data
  reduc_names <- names(seu@reductions)
  reducs <- lapply(reduc_names, function(red) {
    obj <- seu@reductions[[red]]
    emb <- obj@cell.embeddings
    if (!is.null(rownames(emb))) {
      emb <- emb[cells_meta, , drop = FALSE]
    }
    SeuratObject::CreateDimReducObject(
      embeddings = emb,
      key = obj@key,
      assay = obj@assay.used
    )
  })
  names(reducs) <- reduc_names
  out <- Seurat::CreateSeuratObject(counts = counts, meta.data = meta)
  for (red in reduc_names) {
    out[[red]] <- reducs[[red]]
  }
  out
}

prep_np_epi_dirs <- function(cfg = NP_EPI) {
  dir.create(cfg$pyscenic_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(cfg$after_pyscenic_dir, showWarnings = FALSE, recursive = TRUE)
}

ident_for_contrast <- function(celltype, cfg = NP_EPI) {
  c(
    case = paste0(celltype, "_", cfg$condition_case),
    ctrl = paste0(celltype, "_", cfg$condition_ctrl)
  )
}

select_focal_pathway <- function(gsea_res_df, cfg = NP_EPI) {
  if (!is.null(cfg$focal_pathway)) {
    return(cfg$focal_pathway)
  }
  up <- gsea_res_df %>%
    dplyr::filter(.data$NES > 0, !is.na(.data$p.adjust), .data$p.adjust <= 0.05) %>%
    dplyr::arrange(dplyr::desc(.data$NES)) %>%
    dplyr::slice(1) %>%
    dplyr::pull(.data$ID)
  if (length(up) == 1L && nzchar(up)) {
    message("Auto-selected upregulated focal pathway: ", up)
    return(up)
  }
  fb <- cfg$secondary_pathway_fallback
  if (!is.null(fb) && fb %in% gsea_res_df$ID) {
    message("No upregulated pathway; using fallback: ", fb)
    return(fb)
  }
  down <- gsea_res_df %>%
    dplyr::filter(.data$NES < 0, !is.na(.data$p.adjust), .data$p.adjust <= 0.05) %>%
    dplyr::arrange(.data$NES) %>%
    dplyr::slice(1) %>%
    dplyr::pull(.data$ID)
  if (length(down) == 1L && nzchar(down)) {
    message("Auto-selected downregulated focal pathway: ", down)
    return(down)
  }
  top <- gsea_res_df %>%
    dplyr::arrange(dplyr::desc(abs(.data$NES))) %>%
    dplyr::slice(1) %>%
    dplyr::pull(.data$ID)
  message("Auto-selected top |NES| pathway: ", top)
  top
}
