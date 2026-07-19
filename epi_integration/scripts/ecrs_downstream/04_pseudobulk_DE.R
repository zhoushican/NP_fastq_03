#!/usr/bin/env Rscript
# Pseudobulk edgeR: per cell type, three pairwise contrasts.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(Matrix)
  library(tibble)
  library(qs)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
source(file.path(script_dir, "R", "ecrs_downstream_config.R"))
ensure_pkg("edgeR", bioc = TRUE)

library(edgeR)

out_dir <- file.path(OUT_BASE, "pseudo_bulk_by_celltype")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

min_cells_per_sample <- 30
min_samples_per_group <- 2
min_cells_per_group_total <- 50
min_total_cells <- 300
fdr_cut <- 0.05
lfc_cut <- 0.25

seu <- qs::qread(OUT_SEURAT)
DefaultAssay(seu) <- "RNA"

meta0 <- seu@meta.data %>%
  transmute(
    cell = rownames(seu@meta.data),
    sample = as.character(.data[[SAMPLE_COL]]),
    group = as.character(.data[[GROUP_COL]]),
    celltype = as.character(.data[[CELLTYPE_COL]])
  )

ct_sample_counts <- meta0 %>%
  count(celltype, group, sample, name = "cells") %>%
  complete(celltype, group, sample, fill = list(cells = 0))

ct_keep_table <- ct_sample_counts %>%
  group_by(celltype, group) %>%
  summarise(
    group_total = sum(cells),
    n_samples_ge_min = sum(cells >= min_cells_per_sample),
    .groups = "drop"
  ) %>%
  group_by(celltype) %>%
  summarise(
    total_cells = sum(group_total),
    min_group_total = min(group_total),
    min_n_samples = min(n_samples_ge_min),
    .groups = "drop"
  ) %>%
  arrange(min_n_samples, min_group_total, total_cells)

print(ct_keep_table)

keep_ct <- ct_keep_table %>%
  filter(
    total_cells >= min_total_cells,
    min_group_total >= min_cells_per_group_total,
    min_n_samples >= min_samples_per_group
  ) %>%
  pull(celltype)

message("KEEP: ", paste(keep_ct, collapse = ", "))
message("DROP: ", paste(setdiff(unique(meta0$celltype), keep_ct), collapse = ", "))

seu_filt <- subset(seu, cells = colnames(seu)[meta0$celltype %in% keep_ct])
seu_filt[[CELLTYPE_COL]] <- factor(seu_filt[[CELLTYPE_COL]][, 1], levels = keep_ct)
qs::qsave(seu_filt, file.path(OUT_BASE, "seurat_ecrs_pseudobulk.qs"))

counts <- get_counts_matrix(seu_filt, "RNA")
meta <- seu_filt@meta.data %>%
  rownames_to_column("cell") %>%
  transmute(
    cell = cell,
    sample = as.character(.data[[SAMPLE_COL]]),
    group = factor(as.character(.data[[GROUP_COL]]), levels = GROUP_LEVELS),
    celltype = as.character(.data[[CELLTYPE_COL]])
  )

make_pseudobulk <- function(ct, counts, meta) {
  df <- meta %>% filter(celltype == ct)
  if (nrow(df) == 0) {
    return(NULL)
  }
  sample_cells <- split(df$cell, df$sample)
  pb <- do.call(cbind, lapply(sample_cells, function(cells) {
    Matrix::rowSums(counts[, cells, drop = FALSE])
  }))
  colnames(pb) <- names(sample_cells)
  sample_info <- df %>%
    distinct(sample, group) %>%
    arrange(sample) %>%
    left_join(df %>% count(sample, name = "n_cells"), by = "sample")
  pb <- pb[, sample_info$sample, drop = FALSE]
  list(pb = pb, sample_info = sample_info)
}

run_edger_pairwise <- function(pb, sample_info, g1, g2, out_csv) {
  keep <- sample_info %>%
    filter(group %in% c(g1, g2)) %>%
    mutate(group = droplevels(group)) %>%
    arrange(sample)
  tab <- table(keep$group)
  if (length(tab) < 2 || any(tab < 2)) {
    return(NULL)
  }
  y <- DGEList(counts = pb[, keep$sample, drop = FALSE], group = keep$group)
  keep_gene <- filterByExpr(y, group = keep$group)
  y <- y[keep_gene, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  design <- model.matrix(~ 0 + group, data = keep)
  colnames(design) <- gsub("^group", "", colnames(design))
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design, robust = TRUE)
  con <- makeContrasts(contrasts = paste0(g2, " - ", g1), levels = design)
  qlf <- glmQLFTest(fit, contrast = con)
  tt <- topTags(qlf, n = Inf)$table %>%
    rownames_to_column("gene") %>%
    mutate(group1 = as.character(g1), group2 = as.character(g2), FDR = p.adjust(PValue, method = "BH"))
  write.csv(tt, out_csv, row.names = FALSE)
  tt
}

pairs <- list(
  nECRSwNP_vs_control = c(GROUP_REF, GROUP_MID),
  ECRSwNP_vs_control = c(GROUP_REF, GROUP_STIM),
  ECRSwNP_vs_nECRSwNP = c(GROUP_MID, GROUP_STIM)
)

summary_list <- list()
for (ct in keep_ct) {
  message("==> ", ct)
  pb_obj <- make_pseudobulk(ct, counts, meta)
  if (is.null(pb_obj)) {
    next
  }
  ct_safe <- str_replace_all(ct, "[^A-Za-z0-9_\\-]+", "_")
  ct_dir <- file.path(out_dir, ct_safe)
  dir.create(ct_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(pb_obj$pb, file.path(ct_dir, "pseudobulk_counts.rds"))
  write.csv(pb_obj$sample_info, file.path(ct_dir, "pseudobulk_sample_info.csv"), row.names = FALSE)
  for (nm in names(pairs)) {
    g1 <- pairs[[nm]][1]
    g2 <- pairs[[nm]][2]
    out_csv <- file.path(ct_dir, paste0("edgeR_", nm, ".csv"))
    res <- run_edger_pairwise(pb_obj$pb, pb_obj$sample_info, g1, g2, out_csv)
    if (is.null(res)) {
      message("  skip ", nm)
      next
    }
    sig <- res %>% filter(FDR < fdr_cut, abs(logFC) >= lfc_cut)
    summary_list[[length(summary_list) + 1]] <- tibble(
      celltype = ct,
      contrast = nm,
      n_genes_tested = nrow(res),
      n_sig_FDR05_logFC025 = nrow(sig)
    )
  }
}

summary_df <- bind_rows(summary_list)
write.csv(summary_df, file.path(out_dir, "SUMMARY_sig_gene_counts.csv"), row.names = FALSE)

files <- list.files(out_dir, pattern = "^edgeR_.*\\.csv$", recursive = TRUE, full.names = TRUE)
if (length(files) > 0) {
  res_all <- purrr::map_dfr(files, function(f) {
    ct <- basename(dirname(f))
    con <- basename(f) %>% str_replace("^edgeR_", "") %>% str_replace("\\.csv$", "")
    suppressMessages(readr::read_csv(f, show_col_types = FALSE)) %>%
      mutate(celltype = ct, contrast = con)
  })
  write.csv(res_all, file.path(out_dir, "ALL_celltypes_edgeR_results.csv"), row.names = FALSE)
  sig_all <- res_all %>% filter(!is.na(FDR), FDR < fdr_cut, abs(logFC) >= lfc_cut)
  write.csv(sig_all, file.path(out_dir, "ALL_celltypes_edgeR_sig_FDR0.05_logFC0.25.csv"), row.names = FALSE)
  sig_summary <- res_all %>%
    filter(!is.na(FDR)) %>%
    group_by(celltype, contrast) %>%
    summarise(
      n_tested = n(),
      n_sig = sum(FDR < fdr_cut & abs(logFC) >= lfc_cut),
      n_up = sum(FDR < fdr_cut & logFC >= lfc_cut),
      n_down = sum(FDR < fdr_cut & logFC <= -lfc_cut),
      .groups = "drop"
    ) %>%
    arrange(desc(n_sig))
  write.csv(sig_summary, file.path(out_dir, "SUMMARY_sig_counts_by_celltype_contrast.csv"), row.names = FALSE)
  top_genes <- res_all %>%
    filter(!is.na(FDR)) %>%
    group_by(celltype, contrast) %>%
    arrange(FDR, desc(abs(logFC))) %>%
    slice_head(n = 20) %>%
    ungroup()
  write.csv(top_genes, file.path(out_dir, "TOP20_genes_by_celltype_contrast.csv"), row.names = FALSE)
}

message("Pseudobulk results: ", normalizePath(out_dir))
print(summary_df)
