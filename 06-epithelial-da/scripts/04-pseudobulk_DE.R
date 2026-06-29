#### ---- Pseudobulk edgeR DE per cell type (3-group pairwise) ---- ####
setwd("scripts")

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(Matrix)
  library(edgeR)
  library(tibble)
  library(readr)
  library(purrr)
})

source("../R/np_epi_da_config.R")

cfg <- np_epi_da_config()
out_dir <- prep_out_dir("pseudobulk", cfg)

get_counts <- function(obj, assay = "RNA") {
  x <- tryCatch(SeuratObject::LayerData(obj, assay = assay, layer = "counts"), error = function(e) NULL)
  if (!is.null(x)) {
    return(x)
  }
  Seurat::GetAssayData(obj, assay = assay, slot = "counts")
}

filter_celltypes_for_pseudobulk <- function(meta, cfg) {
  ct_sample_counts <- meta %>%
    count(celltype, group, sample, name = "cells") %>%
    complete(celltype, group, sample, fill = list(cells = 0))

  ct_group_summary <- ct_sample_counts %>%
    group_by(celltype, group) %>%
    summarise(
      group_total = sum(cells),
      n_samples_ge_min = sum(cells >= cfg$pb_min_cells_per_sample),
      .groups = "drop"
    )

  ct_keep_table <- ct_group_summary %>%
    group_by(celltype) %>%
    summarise(
      total_cells = sum(group_total),
      min_group_total = min(group_total),
      min_n_samples = min(n_samples_ge_min),
      .groups = "drop"
    ) %>%
    arrange(min_n_samples, min_group_total, total_cells)

  write.csv(ct_keep_table, file.path(out_dir, "celltype_filter_table.csv"), row.names = FALSE)

  keep_ct <- ct_keep_table %>%
    filter(
      total_cells >= cfg$pb_min_total_cells,
      min_group_total >= cfg$pb_min_cells_per_group_total,
      min_n_samples >= cfg$pb_min_samples_per_group
    ) %>%
    pull(celltype)

  message("Keeping cell types for pseudobulk: ", paste(keep_ct, collapse = ", "))
  keep_ct
}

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
    arrange(sample)
  n_cells <- df %>% count(sample, name = "n_cells")
  sample_info <- sample_info %>% left_join(n_cells, by = "sample")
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

seu <- load_np_epi_da_seurat(cfg)
DefaultAssay(seu) <- "RNA"
counts <- get_counts(seu, "RNA")

meta <- seu@meta.data %>%
  rownames_to_column("cell") %>%
  transmute(
    cell = cell,
    sample = as.character(sample),
    group = factor(as.character(group), levels = cfg$group_levels),
    celltype = as.character(celltype)
  )

keep_ct <- filter_celltypes_for_pseudobulk(meta, cfg)
meta <- meta %>% filter(celltype %in% keep_ct)
pairs <- pairwise_groups(cfg)
summary_list <- list()

for (ct in sort(unique(meta$celltype))) {
  message("==> Cell type: ", ct)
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
      message("    skip ", nm, " (not enough samples per group)")
      next
    }
    sig <- res %>% filter(FDR < cfg$pb_fdr_cut, abs(logFC) >= cfg$pb_lfc_cut)
    summary_list[[length(summary_list) + 1]] <- tibble(
      celltype = ct,
      contrast = nm,
      n_genes_tested = nrow(res),
      n_sig = nrow(sig)
    )
  }
}

summary_df <- bind_rows(summary_list)
write.csv(summary_df, file.path(out_dir, "SUMMARY_sig_gene_counts.csv"), row.names = FALSE)

files <- list.files(out_dir, pattern = "^edgeR_.*\\.csv$", recursive = TRUE, full.names = TRUE)
if (length(files) > 0) {
  res_all <- map_dfr(files, function(f) {
    ct <- basename(dirname(f))
    con <- basename(f) %>% str_replace("^edgeR_", "") %>% str_replace("\\.csv$", "")
    suppressMessages(read_csv(f, show_col_types = FALSE)) %>%
      mutate(celltype = ct, contrast = con)
  })
  write.csv(res_all, file.path(out_dir, "ALL_celltypes_edgeR_results.csv"), row.names = FALSE)
  saveRDS(res_all, file.path(out_dir, "ALL_celltypes_edgeR_results.rds"))

  sig_all <- res_all %>%
    filter(!is.na(FDR), FDR < cfg$pb_fdr_cut, abs(logFC) >= cfg$pb_lfc_cut)
  write.csv(sig_all, file.path(out_dir, "ALL_celltypes_edgeR_sig.csv"), row.names = FALSE)

  sig_summary <- res_all %>%
    filter(!is.na(FDR)) %>%
    group_by(celltype, contrast) %>%
    summarise(
      n_tested = n(),
      n_sig = sum(FDR < cfg$pb_fdr_cut & abs(logFC) >= cfg$pb_lfc_cut),
      n_up = sum(FDR < cfg$pb_fdr_cut & logFC >= cfg$pb_lfc_cut),
      n_down = sum(FDR < cfg$pb_fdr_cut & logFC <= -cfg$pb_lfc_cut),
      .groups = "drop"
    ) %>%
    arrange(desc(n_sig))
  write.csv(sig_summary, file.path(out_dir, "SUMMARY_sig_counts_by_celltype_contrast.csv"), row.names = FALSE)

  topN <- 20
  top_genes <- res_all %>%
    filter(!is.na(FDR)) %>%
    group_by(celltype, contrast) %>%
    arrange(FDR, desc(abs(logFC))) %>%
    slice_head(n = topN) %>%
    ungroup()
  write.csv(top_genes, file.path(out_dir, paste0("TOP", topN, "_genes_by_celltype_contrast.csv")), row.names = FALSE)
}

message("Done. Results in: ", normalizePath(out_dir))
