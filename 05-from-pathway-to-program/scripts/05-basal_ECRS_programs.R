#!/usr/bin/env Rscript
# Basal-specific cNMF programs across ECRS groups + PROGENy contrast.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(tibble)
})
source("R/np_program_config.R")

out_dir <- file.path(CNMF_DIR, "basal_ECRS_programs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

meta <- read.table(gzfile(METADATA_TSV), header = TRUE, sep = "\t", row.names = 1)
usage <- read.csv(file.path(CNMF_DIR, "usage.csv"), row.names = 1)
colnames(usage) <- paste0("cnmf_", seq_len(ncol(usage)))
top_genes <- read.csv(file.path(CNMF_DIR, "top_genes.csv"), row.names = 1)
colnames(top_genes) <- paste0("cnmf_", seq_len(ncol(top_genes)))

common <- intersect(rownames(usage), rownames(meta))
usage <- usage[common, , drop = FALSE]
meta <- meta[common, , drop = FALSE]

df <- bind_cols(meta[, c(GROUP_COL, CELLTYPE_COL)], as.data.frame(usage))
prog_cols <- colnames(usage)

basal_mean <- df %>%
  filter(.data[[CELLTYPE_COL]] == "Basal") %>%
  group_by(.data[[GROUP_COL]]) %>%
  summarise(across(all_of(prog_cols), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
write.csv(basal_mean, file.path(out_dir, "basal_program_mean_by_group.csv"), row.names = FALSE)

ctrl <- basal_mean %>% filter(.data[[GROUP_COL]] == GROUP_REF) %>% select(-all_of(GROUP_COL))
ecrs <- basal_mean %>% filter(.data[[GROUP_COL]] == GROUP_STIM) %>% select(-all_of(GROUP_COL))
necrs <- basal_mean %>% filter(.data[[GROUP_COL]] == GROUP_MID) %>% select(-all_of(GROUP_COL))

fc_df <- tibble(
  program = colnames(usage),
  log2FC_ECRSwNP_vs_control = log2((unlist(ecrs) + 1e-6) / (unlist(ctrl) + 1e-6)),
  log2FC_nECRSwNP_vs_control = log2((unlist(necrs) + 1e-6) / (unlist(ctrl) + 1e-6)),
  log2FC_ECRSwNP_vs_nECRSwNP = log2((unlist(ecrs) + 1e-6) / (unlist(necrs) + 1e-6))
) %>% arrange(desc(log2FC_ECRSwNP_vs_control))
write.csv(fc_df, file.path(out_dir, "basal_program_log2FC.csv"), row.names = FALSE)

other_mean <- df %>%
  filter(.data[[CELLTYPE_COL]] != "Basal") %>%
  group_by(.data[[GROUP_COL]]) %>%
  summarise(across(all_of(prog_cols), \(x) mean(x, na.rm = TRUE)), .groups = "drop")

basal_specific <- basal_mean %>%
  pivot_longer(all_of(prog_cols), names_to = "program", values_to = "basal_mean") %>%
  left_join(
    other_mean %>% pivot_longer(all_of(prog_cols), names_to = "program", values_to = "other_mean"),
    by = c(GROUP_COL, "program")
  ) %>%
  mutate(basal_enrichment = basal_mean - other_mean)
write.csv(basal_specific, file.path(out_dir, "basal_program_enrichment_vs_other.csv"), row.names = FALSE)

ecrs_basal_spec <- basal_specific %>%
  filter(.data[[GROUP_COL]] == GROUP_STIM) %>%
  select(program, basal_enrichment_ECRSwNP = basal_enrichment) %>%
  left_join(fc_df, by = "program") %>%
  mutate(ECRS_basal_score = scale(log2FC_ECRSwNP_vs_control)[, 1] + scale(basal_enrichment_ECRSwNP)[, 1]) %>%
  arrange(desc(ECRS_basal_score))
write.csv(ecrs_basal_spec, file.path(out_dir, "basal_ECRS_candidate_programs.csv"), row.names = FALSE)

top_prog <- head(ecrs_basal_spec$program, 6)

hm_df <- df %>%
  group_by(.data[[GROUP_COL]], .data[[CELLTYPE_COL]]) %>%
  summarise(across(all_of(prog_cols), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
write.csv(hm_df, file.path(out_dir, "all_celltypes_program_mean.csv"), row.names = FALSE)

hm_long <- hm_df %>%
  pivot_longer(all_of(prog_cols), names_to = "program", values_to = "usage") %>%
  mutate(
    group = factor(.data[[GROUP_COL]], levels = GROUP_LEVELS),
    celltype = factor(.data[[CELLTYPE_COL]], levels = CELLTYPES_USE)
  )

p <- ggplot(hm_long %>% filter(program %in% top_prog), aes(x = group, y = program, fill = usage)) +
  geom_tile(color = "white") +
  facet_wrap(~celltype, nrow = 1) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = median(hm_long$usage)) +
  labs(title = "Top Basal-ECRS candidate cNMF programs", x = "", y = "") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text = element_text(size = 7))
ggsave(file.path(out_dir, "basal_ECRS_top_programs_heatmap.png"), p, width = 12, height = 4, dpi = 300)

prog_idx <- sub("^cnmf_", "", top_prog)
gene_tbl <- lapply(prog_idx, function(j) {
  col <- as.character(j)
  if (!col %in% colnames(top_genes)) return(NULL)
  genes <- na.omit(as.character(top_genes[[col]]))
  tibble(program = paste0("cnmf_", j), gene = genes, rank = seq_along(genes))
}) %>% bind_rows()
write.csv(gene_tbl, file.path(out_dir, "basal_ECRS_top_program_genes.csv"), row.names = FALSE)

path_file <- file.path(PATHWAY_DIR, "pathway_activity_long.csv")
if (file.exists(path_file)) {
  acts <- read.csv(path_file)
  basal_pw <- acts %>%
    filter(condition %in% common) %>%
    mutate(
      group = meta[condition, GROUP_COL],
      celltype = meta[condition, CELLTYPE_COL]
    ) %>%
    filter(celltype == "Basal") %>%
    group_by(group, source) %>%
    summarise(score = mean(score, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = group, values_from = score)
  write.csv(basal_pw, file.path(out_dir, "basal_PROGENy_by_group.csv"), row.names = FALSE)

  pw_fc <- basal_pw %>%
    mutate(
      log2FC_ECRSwNP_vs_control = log2((.data[[GROUP_STIM]] + 1e-6) / (.data[[GROUP_REF]] + 1e-6)),
      log2FC_nECRSwNP_vs_control = log2((.data[[GROUP_MID]] + 1e-6) / (.data[[GROUP_REF]] + 1e-6))
    ) %>%
    arrange(desc(log2FC_ECRSwNP_vs_control))
  write.csv(pw_fc, file.path(out_dir, "basal_PROGENy_log2FC.csv"), row.names = FALSE)

  pw_top <- head(pw_fc$source, 10)
  p2 <- ggplot(
    pw_fc %>% filter(source %in% pw_top),
    aes(x = reorder(source, log2FC_ECRSwNP_vs_control), y = log2FC_ECRSwNP_vs_control)
  ) +
    geom_col(fill = "#E41A1C", width = 0.7) +
    coord_flip() +
    labs(title = "PROGENy in Basal: ECRSwNP vs control", x = NULL, y = "log2 FC (activity score)") +
    theme_bw()
  ggsave(file.path(out_dir, "basal_PROGENy_ECRSwNP_vs_control.png"), p2, width = 6, height = 4, dpi = 300)
}

message("Basal ECRS program analysis: ", normalizePath(out_dir))
print(head(ecrs_basal_spec %>% select(program, log2FC_ECRSwNP_vs_control, basal_enrichment_ECRSwNP, ECRS_basal_score), 8))
