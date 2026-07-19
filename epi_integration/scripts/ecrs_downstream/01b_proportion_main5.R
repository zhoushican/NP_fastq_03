#!/usr/bin/env Rscript
# main5 proportions (NP_fastq_02-aligned) + NP4 exclusion sensitivity.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(qs)
})
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
source(file.path(script_dir, "R", "ecrs_downstream_config.R"))

out_dir <- file.path(OUT_BASE, "proportion_main5")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

seu <- qs::qread(OUT_SEURAT)
meta <- seu@meta.data
meta$main5 <- assign_main5(as.character(meta[[CELLTYPE_COL]]))
meta <- meta[meta$main5 != "_exclude", , drop = FALSE]

prop_table <- function(df, label) {
  df %>%
    count(.data[[GROUP_COL]], main5, name = "n") %>%
    group_by(.data[[GROUP_COL]]) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup() %>%
    mutate(dataset = label)
}

all_prop <- prop_table(meta, "all_samples")
no_np4 <- meta %>% filter(.data[[SAMPLE_COL]] != LOW_POWER_SAMPLES)
sens_prop <- prop_table(no_np4, paste0("exclude_", LOW_POWER_SAMPLES))

write.csv(bind_rows(all_prop, sens_prop), file.path(out_dir, "main5_counts_props.csv"), row.names = FALSE)

eps <- 1e-6
fc <- all_prop %>%
  select(group = !!GROUP_COL, main5, prop) %>%
  pivot_wider(names_from = group, values_from = prop, values_fill = 0) %>%
  mutate(
    log2FC_ECRSwNP_vs_control = log2((.data[[GROUP_STIM]] + eps) / (.data[[GROUP_REF]] + eps)),
    log2FC_nECRSwNP_vs_control = log2((.data[[GROUP_MID]] + eps) / (.data[[GROUP_REF]] + eps)),
    log2FC_ECRSwNP_vs_nECRSwNP = log2((.data[[GROUP_STIM]] + eps) / (.data[[GROUP_MID]] + eps))
  )
write.csv(fc, file.path(out_dir, "main5_log2FC_all_samples.csv"), row.names = FALSE)

fc_np4 <- sens_prop %>%
  select(group = !!GROUP_COL, main5, prop) %>%
  pivot_wider(names_from = group, values_from = prop, values_fill = 0) %>%
  mutate(
    log2FC_ECRSwNP_vs_control = log2((.data[[GROUP_STIM]] + eps) / (.data[[GROUP_REF]] + eps)),
    dataset = paste0("exclude_", LOW_POWER_SAMPLES)
  ) %>%
  select(main5, log2FC_ECRSwNP_vs_control, dataset)
write.csv(fc_np4, file.path(out_dir, "main5_log2FC_sensitivity.csv"), row.names = FALSE)

p <- ggplot(all_prop, aes(x = .data[[GROUP_COL]], y = prop, fill = main5)) +
  geom_col(position = "fill") +
  labs(title = "main5 composition (NP_fastq_02-aligned)", y = "proportion", x = "") +
  theme_bw()
ggsave(file.path(out_dir, "main5_stackedbar.png"), p, width = 7, height = 4, dpi = 300)

message("main5 proportion done: ", normalizePath(out_dir))
print(fc %>% select(main5, log2FC_ECRSwNP_vs_control) %>% arrange(desc(log2FC_ECRSwNP_vs_control)))
