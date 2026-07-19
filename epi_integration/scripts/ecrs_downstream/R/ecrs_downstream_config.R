# ECRS downstream config — aligned with NP_fastq_01, paths for NP_fastq_03.

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  getwd()
}

if (!exists("ECRS_ROOT")) {
  sd <- if (exists("script_dir")) script_dir else get_script_dir()
  ECRS_ROOT <- normalizePath(file.path(sd, "..", ".."))
}

PROJECT_ROOT <- normalizePath(file.path(ECRS_ROOT, ".."))
INTEGRATION_DATA <- Sys.getenv(
  "NP_EPI_INT_ROOT",
  file.path(PROJECT_ROOT, "results", "epi_integration", "NP_epithelial_integrated")
)

INPUT_SEURAT_0725 <- file.path(
  INTEGRATION_DATA, "harmony", "marker_naming_0725", "seurat_object_0725_marker_named.qs"
)
INPUT_SEURAT_TRACKB <- file.path(INTEGRATION_DATA, "harmony", "seurat_object.qs")
INPUT_MODE <- Sys.getenv("ECRS_INPUT_MODE", if (file.exists(INPUT_SEURAT_0725)) "0725" else "trackb_main5")
INPUT_SEURAT <- switch(
  INPUT_MODE,
  "0725" = INPUT_SEURAT_0725,
  "trackb_main5" = INPUT_SEURAT_TRACKB,
  stop("Unknown ECRS_INPUT_MODE: ", INPUT_MODE)
)

OUT_BASE <- file.path(INTEGRATION_DATA, "ecrs_downstream")
OUT_SEURAT <- file.path(OUT_BASE, "seurat_ecrs.qs")

SAMPLE_COL <- "sample_id"
CELLTYPE_COL <- "epithelial_subtype_0725"
MAIN5_KEEP_COL <- "epithelial_keep_main5_0725"
GROUP_COL <- "group"
TRACKB_CELLTYPE_COL <- "epithelial_subtype"

GROUP_MAP <- c(
  Control1 = "control", Control2 = "control", Control3 = "control",
  NP3 = "nECRSwNP", NP5 = "nECRSwNP", NP6 = "nECRSwNP",
  NP1 = "ECRSwNP", NP2 = "ECRSwNP", NP4 = "ECRSwNP"
)
GROUP_LEVELS <- c("control", "nECRSwNP", "ECRSwNP")
GROUP_REF <- "control"
GROUP_MID <- "nECRSwNP"
GROUP_STIM <- "ECRSwNP"

MAIN5_LEVELS <- c("Basal", "Suprabasal", "Secretory", "Glandular", "Ciliated")
CELLTYPES_PROPORTION <- MAIN5_LEVELS
CELLTYPES_MILO <- MAIN5_LEVELS
LOW_POWER_SAMPLES <- "NP4"

collapse_to_main5 <- function(x) {
  y <- as.character(x)
  y[y %in% c("Secretory_Club", "Goblet")] <- "Secretory"
  y[y %in% c("Glandular_serous", "Glandular")] <- "Glandular"
  y[y %in% c("Squamous_metaplastic", "Suprabasal")] <- "Suprabasal"
  y[y %in% c("Cycling_epithelial", "Cycling_Basal")] <- "Basal"
  y[!y %in% MAIN5_LEVELS] <- "_exclude"
  y
}

MAP_TO_MAIN5 <- c(
  Basal = "Basal",
  Squamous_metaplastic = "Suprabasal",
  Suprabasal = "Suprabasal",
  Secretory_Club = "Secretory",
  Goblet = "Secretory",
  Glandular_serous = "Glandular",
  Glandular = "Glandular",
  Ciliated = "Ciliated"
)

assign_main5 <- function(ct) {
  out <- unname(MAP_TO_MAIN5[ct])
  out[is.na(out)] <- "_exclude"
  out
}

assign_ecrs_group <- function(seu, sample_col = SAMPLE_COL, group_col = GROUP_COL) {
  if (!sample_col %in% colnames(seu@meta.data)) {
    stop("Missing sample column: ", sample_col, call. = FALSE)
  }
  sid <- as.character(seu[[sample_col]][, 1])
  grp <- unname(GROUP_MAP[sid])
  if (any(is.na(grp))) {
    bad <- unique(sid[is.na(grp)])
    stop("Unmapped samples: ", paste(bad, collapse = ", "), call. = FALSE)
  }
  seu[[group_col]] <- factor(grp, levels = GROUP_LEVELS)
  seu
}

subset_celltypes <- function(seu, celltypes, celltype_col = CELLTYPE_COL) {
  ct <- as.character(seu[[celltype_col]][, 1])
  seu <- subset(seu, cells = colnames(seu)[ct %in% celltypes])
  seu[[celltype_col]] <- factor(seu[[celltype_col]][, 1], levels = celltypes)
  seu
}

get_counts_matrix <- function(obj, assay = "RNA") {
  x <- tryCatch(
    Seurat::GetAssayData(obj, assay = assay, layer = "counts"),
    error = function(e) NULL
  )
  if (!is.null(x)) {
    return(x)
  }
  Seurat::GetAssayData(obj, assay = assay, slot = "counts")
}

CRAN_MIRROR <- Sys.getenv("R_CRAN_MIRROR", "https://mirrors.westlake.edu.cn/CRAN/")

cran_repos <- function() {
  options(repos = c(CRAN = CRAN_MIRROR))
}

ensure_pkg <- function(pkg, bioc = FALSE, github = NULL) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cran_repos()
    if (!is.null(github)) {
      if (!requireNamespace("remotes", quietly = TRUE)) {
        utils::install.packages("remotes")
      }
      remotes::install_github(github, upgrade = "never", quiet = TRUE, dependencies = TRUE)
    } else if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        utils::install.packages("BiocManager")
      }
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      utils::install.packages(pkg)
    }
  }
  invisible(TRUE)
}
