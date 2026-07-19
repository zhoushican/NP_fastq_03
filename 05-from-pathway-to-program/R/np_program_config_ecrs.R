# NP_fastq_01-compatible ECRS program config for NP_fastq_03.

get_module_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) {
    return(normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), "..")))
  }
  normalizePath(getwd())
}

MODULE_ROOT <- get_module_root()
REPO_ROOT <- normalizePath(file.path(MODULE_ROOT, ".."))

INPUT_SEURAT <- file.path(
  Sys.getenv(
    "NP_EPI_INT_ROOT",
    file.path(REPO_ROOT, "results", "epi_integration", "NP_epithelial_integrated")
  ),
  "ecrs_downstream", "seurat_ecrs.qs"
)

PROJECT_ID <- "NP_epithelial_ECRS"
DATA_DIR <- file.path(MODULE_ROOT, "data", PROJECT_ID)
CNMF_DIR <- file.path(MODULE_ROOT, "data", paste0(PROJECT_ID, "_cNMF"))
PATHWAY_DIR <- file.path(MODULE_ROOT, "data", paste0(PROJECT_ID, "_pathway_activity"))
METAB_DIR <- file.path(MODULE_ROOT, "data", paste0(PROJECT_ID, "_metabolism_activity"))
SIGNATURES_DIR <- file.path(MODULE_ROOT, "data", "signatures")

COUNTS_MTX <- file.path(DATA_DIR, "counts.mtx.gz")
GENES_TSV <- file.path(DATA_DIR, "genes.tsv.gz")
METADATA_TSV <- file.path(DATA_DIR, "metadata.tsv.gz")
H5AD <- file.path(DATA_DIR, "counts.h5ad")

CELLTYPE_COL <- "celltype"
GROUP_COL <- "group"
SAMPLE_COL <- "sample_id"

GROUP_LEVELS <- c("control", "nECRSwNP", "ECRSwNP")
GROUP_REF <- "control"
GROUP_MID <- "nECRSwNP"
GROUP_STIM <- "ECRSwNP"

CELLTYPES_USE <- c("Basal", "Suprabasal", "Secretory", "Glandular", "Ciliated")

KEGG_METAB_GMT <- file.path(SIGNATURES_DIR, "KEGG_metabolism_nc.gmt")
PROGENY_NET_RDS <- file.path(SIGNATURES_DIR, "progeny_net.rds")

load_np_seurat <- function() {
  if (!file.exists(INPUT_SEURAT)) {
    stop("Missing Seurat object: ", INPUT_SEURAT, " — run ecrs_downstream first.", call. = FALSE)
  }
  if (!requireNamespace("qs", quietly = TRUE)) {
    stop("Package 'qs' required", call. = FALSE)
  }
  seu <- qs::qread(INPUT_SEURAT)
  if (!GROUP_COL %in% colnames(seu@meta.data)) {
    stop("Missing group column in Seurat: ", GROUP_COL, call. = FALSE)
  }
  seu@meta.data[[GROUP_COL]] <- factor(as.character(seu@meta.data[[GROUP_COL]]), levels = GROUP_LEVELS)
  ct_col <- if ("celltype" %in% colnames(seu@meta.data)) {
    "celltype"
  } else if ("epithelial_subtype_0725" %in% colnames(seu@meta.data)) {
    "epithelial_subtype_0725"
  } else {
    CELLTYPE_COL
  }
  ct <- setNames(as.character(seu[[ct_col]][, 1]), colnames(seu))
  seu <- subset(seu, cells = names(ct)[ct %in% CELLTYPES_USE])
  seu@meta.data[[CELLTYPE_COL]] <- factor(ct[colnames(seu)], levels = CELLTYPES_USE)
  seu
}

get_counts_matrix <- function(seu, assay = "RNA") {
  x <- tryCatch(
    Seurat::GetAssayData(seu, assay = assay, layer = "counts"),
    error = function(e) NULL
  )
  if (!is.null(x)) {
    return(x)
  }
  Seurat::GetAssayData(seu, assay = assay, slot = "counts")
}

load_np_seurat_from_mtx <- function() {
  counts <- Matrix::readMM(COUNTS_MTX)
  feat <- readLines(gzfile(GENES_TSV))
  metadata <- read.table(gzfile(METADATA_TSV), header = TRUE, sep = "\t", check.names = FALSE)
  rownames(counts) <- feat
  colnames(counts) <- rownames(metadata)
  seu <- Seurat::CreateSeuratObject(counts, meta.data = metadata)
  seu[[GROUP_COL]] <- factor(as.character(seu@meta.data[[GROUP_COL]]), levels = GROUP_LEVELS)
  seu@meta.data[[CELLTYPE_COL]] <- factor(as.character(seu@meta.data[[CELLTYPE_COL]]), levels = CELLTYPES_USE)
  if (all(c("umap_1", "umap_2") %in% colnames(metadata))) {
    seu[["umap"]] <- Seurat::CreateDimReducObject(
      embeddings = as.matrix(metadata[, c("umap_1", "umap_2")]),
      key = "umap_",
      assay = "RNA"
    )
  }
  seu
}
