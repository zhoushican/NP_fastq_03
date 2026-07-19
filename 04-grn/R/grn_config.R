# Shared GRN project config loader.
# Set GRN_CONFIG to a project-specific R file (e.g. R/np_project_config.R) before running scripts.
config_path <- Sys.getenv("GRN_CONFIG", "")
if (nzchar(config_path) && file.exists(config_path)) {
  source(config_path, local = FALSE)
}

if (!exists("IN_DIR")) IN_DIR <- "../data/ifnb_pbmc"
if (!exists("OUT_PYSCENIC")) OUT_PYSCENIC <- "../data/ifnb_pbmc_pyscenic"
if (!exists("OUT_AFTER")) OUT_AFTER <- "../data/ifnb_pbmc_after_pyscenic"
if (!exists("GROUP_COL")) GROUP_COL <- "group"
if (!exists("CELLTYPE_COL")) CELLTYPE_COL <- "celltype"
if (!exists("GROUP_REF")) GROUP_REF <- "CTRL"
if (!exists("GROUP_STIM")) GROUP_STIM <- "STIM"
if (!exists("GROUP_MID")) GROUP_MID <- NULL
if (!exists("GROUP_LEVELS")) {
  GROUP_LEVELS <- c(GROUP_REF, GROUP_STIM)
  if (!is.null(GROUP_MID) && nzchar(GROUP_MID)) {
    GROUP_LEVELS <- unique(c(GROUP_REF, GROUP_MID, GROUP_STIM))
  }
}
if (!exists("FOCUS_CELLTYPE")) FOCUS_CELLTYPE <- "CD14 Mono"
if (!exists("FOCUS_PATHWAY")) FOCUS_PATHWAY <- "Oxidative_phosphorylation"
if (!exists("DEMO_CELLTYPE")) DEMO_CELLTYPE <- "NK"
if (!exists("SECOND_FOCUS_PATHWAY")) SECOND_FOCUS_PATHWAY <- "Interferon_gamma_response"
if (!exists("TF_SHOW_PRIMARY")) TF_SHOW_PRIMARY <- NULL
if (!exists("TF_SHOW_SECONDARY")) TF_SHOW_SECONDARY <- NULL
if (!exists("TF_SHOW_IFNG_1")) TF_SHOW_IFNG_1 <- "IRF2"
if (!exists("TF_SHOW_IFNG_2")) TF_SHOW_IFNG_2 <- "IRF9"

celltypes_with_groups <- function(seu, celltype_col, group_col, groups) {
  ct <- as.character(seu[[celltype_col]][, 1])
  gr <- as.character(seu[[group_col]][, 1])
  unique_ct <- unique(ct)
  Filter(function(x) {
    all(vapply(groups, function(g) sum(ct == x & gr == g) > 0, logical(1)))
  }, unique_ct)
}

celltypes_with_both_groups <- function(seu, celltype_col, group_col, group_ref, group_stim) {
  celltypes_with_groups(seu, celltype_col, group_col, c(group_ref, group_stim))
}

#' ECRS 三分组：control / nECRSwNP (NP3,5,6) / ECRSwNP (NP1,2,4)
assign_ecrs_group <- function(seu, sample_col = "sample_id", group_col = "group") {
  if (!sample_col %in% colnames(seu@meta.data)) {
    stop("Column not found for ECRS grouping: ", sample_col, call. = FALSE)
  }
  sid <- as.character(seu[[sample_col]][, 1])
  grp <- ifelse(
    grepl("control", sid, ignore.case = TRUE),
    "control",
    ifelse(grepl("[356]", sid), "nECRSwNP", "ECRSwNP")
  )
  levels <- if (exists("GROUP_LEVELS")) GROUP_LEVELS else c("control", "nECRSwNP", "ECRSwNP")
  seu[[group_col]] <- factor(grp, levels = levels)
  seu
}

ensure_project_groups <- function(seu) {
  gr <- as.character(seu[[GROUP_COL]][, 1])
  if ("sample_id" %in% colnames(seu@meta.data) &&
      !all(GROUP_LEVELS %in% unique(gr))) {
    seu <- assign_ecrs_group(seu, sample_col = "sample_id", group_col = GROUP_COL)
  }
  seu[[GROUP_COL]] <- factor(seu[[GROUP_COL]][, 1], levels = GROUP_LEVELS)
  seu
}
