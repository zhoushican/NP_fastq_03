#### ---- Cell type proportion (sample-level, 3-group) ---- ####
## Primary unit = sample_id proportion within main5, NOT pooled cells as replicates.
setwd("scripts")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Seurat)
  library(qs)
})

source("../R/np_epi_da_config.R")

cfg <- np_epi_da_config()
out_dir <- prep_out_dir("proportion", cfg)

seu <- load_np_epi_da_seurat(cfg)
meta <- seu@meta.data %>%
  transmute(
    sample = as.character(sample),
    group = group,
    celltype = as.character(.data[[cfg$celltype_col]]),
    subtype = if (cfg$subtype_col %in% colnames(seu@meta.data)) {
      as.character(.data[[cfg$subtype_col]])
    } else {
      NA_character_
    }
  ) %>%
  filter(!is.na(celltype), !is.na(group), !is.na(sample))

## --- sample × parent counts and within-sample proportions ---
sample_counts <- meta %>%
  count(sample, group, celltype, name = "n") %>%
  group_by(sample, group) %>%
  mutate(
    N_sample = sum(n),
    prop = n / N_sample
  ) %>%
  ungroup()

write.csv(sample_counts, file.path(out_dir, "sample_x_celltype_counts_props.csv"), row.names = FALSE)

## wide sample×celltype matrix (prop)
prop_wide <- sample_counts %>%
  select(sample, group, celltype, prop) %>%
  pivot_wider(names_from = celltype, values_from = prop, values_fill = 0)
write.csv(prop_wide, file.path(out_dir, "sample_x_celltype_prop_wide.csv"), row.names = FALSE)

## group-mean of sample proportions (descriptive; not the test unit for pooling cells)
group_mean <- sample_counts %>%
  group_by(group, celltype) %>%
  summarise(
    n_samples = n(),
    mean_prop = mean(prop),
    sd_prop = sd(prop),
    median_prop = median(prop),
    total_cells = sum(n),
    .groups = "drop"
  )
write.csv(group_mean, file.path(out_dir, "group_mean_sample_props.csv"), row.names = FALSE)

## pairwise log2FC on group-mean sample proportions
eps <- 1e-6
gm_wide <- group_mean %>%
  select(group, celltype, mean_prop) %>%
  pivot_wider(names_from = group, values_from = mean_prop, values_fill = 0)
gm_wide <- gm_wide %>%
  mutate(
    log2FC_ECR_vs_ctl = log2((ECRSwNP + eps) / (control + eps)),
    log2FC_nECR_vs_ctl = log2((nECRSwNP + eps) / (control + eps)),
    log2FC_ECR_vs_nECR = log2((ECRSwNP + eps) / (nECRSwNP + eps))
  )

## Wilcoxon rank-sum on sample proportions (unit = sample)
wilcox_one <- function(df, g1, g2) {
  a <- df$prop[df$group == g1]
  b <- df$prop[df$group == g2]
  if (length(a) < 2L || length(b) < 2L) {
    return(data.frame(p_value = NA_real_, method = "wilcox_skipped", stringsAsFactors = FALSE))
  }
  wt <- tryCatch(
    wilcox.test(a, b, exact = FALSE),
    error = function(e) NULL
  )
  if (is.null(wt)) {
    return(data.frame(p_value = NA_real_, method = "wilcox_failed", stringsAsFactors = FALSE))
  }
  data.frame(p_value = wt$p.value, method = "wilcox_sample_prop", stringsAsFactors = FALSE)
}

celltypes <- sort(unique(sample_counts$celltype))
tests <- lapply(celltypes, function(ct) {
  df <- sample_counts %>% filter(celltype == ct)
  bind_rows(
    wilcox_one(df, "ECRSwNP", "control") %>% mutate(contrast = "ECRSwNP_vs_control"),
    wilcox_one(df, "nECRSwNP", "control") %>% mutate(contrast = "nECRSwNP_vs_control"),
    wilcox_one(df, "ECRSwNP", "nECRSwNP") %>% mutate(contrast = "ECRSwNP_vs_nECRSwNP")
  ) %>%
    mutate(celltype = ct, .before = 1)
}) %>%
  bind_rows() %>%
  group_by(contrast) %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH")) %>%
  ungroup()

write.csv(tests, file.path(out_dir, "sample_prop_wilcox_pairwise.csv"), row.names = FALSE)

## summary table for ECR vs control (primary)
ecr <- gm_wide %>%
  left_join(
    tests %>% filter(contrast == "ECRSwNP_vs_control") %>% select(celltype, p_value, p_adj_BH, method),
    by = "celltype"
  ) %>%
  arrange(p_adj_BH, desc(abs(log2FC_ECR_vs_ctl)))
write.csv(ecr, file.path(out_dir, "celltype_composition_change_stats.csv"), row.names = FALSE)

## plots: per-sample points + group mean
p_sample <- sample_counts %>%
  ggplot(aes(x = group, y = prop, color = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3, width = 0.55) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.85) +
  facet_wrap(~celltype, scales = "free_y", nrow = 2) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(
    y = "Within-sample main5 proportion",
    x = NULL,
    title = "v3_main5_v1 composition (sample-level)"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "sample_prop_by_group_facet.png"), p_sample, width = 11, height = 6, dpi = 300)

p_stack_sample <- sample_counts %>%
  mutate(sample = factor(sample, levels = c(
    "Control1", "Control2", "Control3",
    "NP1", "NP2", "NP4", "NP3", "NP5", "NP6"
  ))) %>%
  ggplot(aes(x = sample, y = prop, fill = celltype)) +
  geom_col(width = 0.85, color = "white", linewidth = 0.2) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  labs(y = "Within-sample proportion", x = NULL, fill = "Parent") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_dir, "sample_composition_stackedbar.png"), p_stack_sample, width = 10, height = 5, dpi = 300)

p_fc <- ecr %>%
  mutate(celltype = reorder(celltype, log2FC_ECR_vs_ctl)) %>%
  ggplot(aes(x = log2FC_ECR_vs_ctl, y = celltype)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0, linetype = 2) +
  xlab("log2FC (mean sample prop: ECRSwNP vs control)") +
  ylab(NULL) +
  theme_bw()
ggsave(file.path(out_dir, "celltype_log2FC_ECR_vs_control.png"), p_fc, width = 8, height = 5, dpi = 300)

## Level3 subtype composition (descriptive, sample-level) if available
if (!all(is.na(meta$subtype))) {
  sub_counts <- meta %>%
    count(sample, group, celltype, subtype, name = "n") %>%
    group_by(sample, group) %>%
    mutate(N_sample = sum(n), prop = n / N_sample) %>%
    ungroup()
  write.csv(sub_counts, file.path(out_dir, "sample_x_subtype_counts_props.csv"), row.names = FALSE)
}

## provenance
writeLines(
  c(
    paste0("input_qs: ", normalizePath(cfg$input_qs, mustWork = FALSE)),
    paste0("n_cells: ", nrow(meta)),
    paste0("n_samples: ", n_distinct(meta$sample)),
    paste0("celltype_col: ", cfg$celltype_col),
    "unit: sample-level within-main5 proportion",
    "test: Wilcoxon rank-sum on sample proportions (pairwise groups)"
  ),
  file.path(out_dir, "RUN_INFO.txt")
)

message("Done. Results in: ", normalizePath(out_dir))
