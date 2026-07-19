#!/usr/bin/env Rscript
# Cell-type composition: counts, log2FC, chi-square/Fisher tests, plots.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Seurat)
  library(qs)
  library(scales)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  getwd()
}
source(file.path(script_dir, "R", "ecrs_downstream_config.R"))

out_dir <- file.path(OUT_BASE, "proportion")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

seu <- qs::qread(OUT_SEURAT)
seu <- subset_celltypes(seu, CELLTYPES_PROPORTION)
qs::qsave(seu, file.path(OUT_BASE, "seurat_ecrs_proportion.qs"))

meta <- seu@meta.data %>%
  select(all_of(c(CELLTYPE_COL, GROUP_COL))) %>%
  filter(!is.na(.data[[CELLTYPE_COL]]), !is.na(.data[[GROUP_COL]]))
meta[[GROUP_COL]] <- factor(meta[[GROUP_COL]], levels = GROUP_LEVELS)

counts <- meta %>%
  count(.data[[GROUP_COL]], .data[[CELLTYPE_COL]], name = "n") %>%
  rename(group = !!GROUP_COL, celltype = !!CELLTYPE_COL) %>%
  complete(group, celltype, fill = list(n = 0))

group_totals <- meta %>% count(.data[[GROUP_COL]], name = "N_group") %>%
  rename(group = !!GROUP_COL)

counts <- counts %>%
  left_join(group_totals, by = "group") %>%
  mutate(prop_in_group = n / N_group)

write.csv(counts, file.path(out_dir, "celltype_counts_props_long.csv"), row.names = FALSE)

wide <- counts %>%
  select(group, celltype, n, prop_in_group) %>%
  pivot_wider(names_from = group, values_from = c(n, prop_in_group), values_fill = 0)

eps <- 1e-6
wide <- wide %>%
  mutate(
    log2FC_ECR_vs_ctl = log2((prop_in_group_ECRSwNP + eps) / (prop_in_group_control + eps)),
    log2FC_nECR_vs_ctl = log2((prop_in_group_nECRSwNP + eps) / (prop_in_group_control + eps)),
    log2FC_ECR_vs_nECR = log2((prop_in_group_ECRSwNP + eps) / (prop_in_group_nECRSwNP + eps))
  )

celltypes <- sort(unique(meta[[CELLTYPE_COL]]))
test_res <- lapply(celltypes, function(ct) {
  tab <- table(meta[[GROUP_COL]], meta[[CELLTYPE_COL]] == ct)
  chi_ok <- TRUE
  chi <- tryCatch(
    chisq.test(tab, correct = FALSE),
    error = function(e) {
      chi_ok <<- FALSE
      NULL
    }
  )
  use_fisher <- (!chi_ok) || any(chi$expected < 5)
  if (use_fisher) {
    ft <- fisher.test(tab, simulate.p.value = TRUE, B = 10000)
    pval <- ft$p.value
    chisq_stat <- NA_real_
    cramerV <- NA_real_
    method <- "fisher_sim"
  } else {
    pval <- chi$p.value
    chisq_stat <- as.numeric(chi$statistic)
    n <- sum(tab)
    cramerV <- sqrt(chisq_stat / (n * (min(dim(tab)) - 1)))
    method <- "chisq"
  }
  data.frame(celltype = ct, p_value = pval, method = method, chisq = chisq_stat, cramerV = cramerV)
}) %>% bind_rows() %>% mutate(p_adj_BH = p.adjust(p_value, method = "BH"))

res <- wide %>%
  left_join(test_res, by = "celltype") %>%
  arrange(p_adj_BH)

write.csv(res, file.path(out_dir, "celltype_composition_change_stats.csv"), row.names = FALSE)

my_colors <- c(
  "#DC143C", "#4169E1", "#228B22", "#9932CC",
  "#FF8C00", "#FFD700", "#8B4513", "#FF69B4"
)

p_stack <- counts %>%
  ggplot(aes(x = group, y = prop_in_group, fill = celltype)) +
  geom_col(position = "fill", width = 0.75, color = "white", linewidth = 0.4) +
  scale_fill_manual(values = my_colors) +
  scale_y_continuous(labels = percent_format(), expand = c(0, 0)) +
  labs(y = "Cell type proportion", x = NULL, fill = "Cell type") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.major.x = element_blank(), legend.text = element_text(size = 9))

ggsave(file.path(out_dir, "celltype_composition_stackedbar.pdf"), p_stack, width = 9, height = 5)
ggsave(file.path(out_dir, "celltype_composition_stackedbar.png"), p_stack, width = 9, height = 5, dpi = 300)

p_fc <- res %>%
  mutate(celltype = reorder(celltype, log2FC_ECR_vs_ctl)) %>%
  ggplot(aes(x = log2FC_ECR_vs_ctl, y = celltype)) +
  geom_point() +
  geom_vline(xintercept = 0, linetype = 2) +
  xlab("log2FC (ECRSwNP vs control, within-group proportion)") +
  ylab(NULL) +
  theme_bw()

ggsave(file.path(out_dir, "celltype_log2FC_ECR_vs_control.pdf"), p_fc, width = 8, height = 6)
ggsave(file.path(out_dir, "celltype_log2FC_ECR_vs_control.png"), p_fc, width = 8, height = 6, dpi = 300)

message("Proportion results: ", normalizePath(out_dir))
print(head(res %>% select(celltype, p_adj_BH, log2FC_ECR_vs_ctl, log2FC_nECR_vs_ctl), 8))
