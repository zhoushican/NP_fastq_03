## 筛选逻辑
# 1.  感兴趣的靶基因的有变化趋势（例如CXCL10在处理组上调）
# 2.  首先找到靶基因的TSS，定义一个范围（例如TSS上游500 bp，下游200 bp）
# 3.  然后从[JASPR](https://jaspar.elixir.no/)数据库中拉取这个区间内所有可能的转录因子结合位点（TFBS）
# 4.  找到变化一致的regulon集合（例如在处理组上调），和step3得到的转录因子(TFs)取交集
# 1-3步是通用的技能，4引入了context specific information

#### ---- Setup ---- ####
setwd("scripts")
library(Seurat)
library(readr)
library(dplyr)
library(magrittr)
library(stringr)
library(tidyr)
library(glue)
library(ggplot2)
source("../R/themes.R")

out_dir <- "../data/ifnb_pbmc_after_pyscenic/6-screen_TFs_for_given_target"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#### ---- 准备工作（run once） ---- ####
# 1. 从[GENCODE](https://www.gencodegenes.org/human/release_38.html)下载GTF文件(GRCh38/hg38)
# wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz

## 整理GTF文件
gtf_file <- "../data/resource/gencode.v38.annotation.gtf.gz"
gtf_df <- read_tsv(gtf_file, comment = "#", col_names = FALSE)
colnames(gtf_df) <- c(
  "chrom",
  "source",
  "feature",
  "start",
  "end",
  "score",
  "strand",
  "frame",
  "attribute"
)
gtf_df <- gtf_df %>% filter(feature == "transcript")
head(gtf_df)

extract_attr <- function(attr_vec, key) {
  # 兼容：key 可能带/不带引号，取到分号或引号结束；缺失返回 NA
  # e.g. gene_name "DDX11L1";  transcript_support_level "1";
  pat <- paste0("(?:^|;\\s*)", key, "\\s+\"?([^\";]+)\"?")
  out <- str_match(attr_vec, pat)[, 2]
  # 去掉可能的首尾空格
  out <- ifelse(is.na(out), NA_character_, str_trim(out))
  return(out)
}

extract_attr(gtf_df$attribute[1], key = "gene_name")

keys <- c("gene_name", "gene_type", "transcript_name", "transcript_support_level")

gtf_df <- gtf_df %>%
  mutate(
    gene_name = extract_attr(attribute, key = "gene_name"),
    gene_type = extract_attr(attribute, key = "gene_type"),
    transcript_name = extract_attr(attribute, key = "transcript_name"),
    transcript_support_level = extract_attr(attribute, key = "transcript_support_level"),
    transcript_support_level = as.numeric(transcript_support_level),
    .before = attribute
  )
head(gtf_df)
# transcript_support_level（TSL） 是给转录本“证据可靠度”的标记，依据 mRNA/EST的比对是否完整、是否可疑来分级，数值越小支持越好（1 最佳，5 最差，NA 未评估）
# 做严格分析时，常用 TSL1–2 的转录本；探索性分析可放宽到 TSL3，但应谨慎对待 TSL4–5/NA。
gtf_df <- gtf_df %>%
  mutate(transcript_support_level = replace_na(transcript_support_level, 10)) %>%
  filter(transcript_support_level <= 2)
head(gtf_df)

gtf_df <- gtf_df %>%
  mutate(tss = ifelse(strand == "+", start, end), .before = attribute)
head(as.data.frame(gtf_df))

saveRDS(gtf_df, "../data/resource/gencode.v38.annotation.gtf.rds")

#### ---- 筛选 ---- ####
#### ---- 1. 找到靶基因的TSS ---- ####
gtf_df <- readRDS("../data/resource/gencode.v38.annotation.gtf.rds")
target_gene <- "CXCL10"
upstream <- 500 # bp
downstream <- 200 # bp

## 如果有多个tss位点，选择最左边的
data_tmp <- gtf_df %>% filter(gene_name == target_gene)
head(data_tmp)
tss <- data_tmp %>%
  pull(tss) %>%
  min()
chrom <- data_tmp %>%
  pull(chrom) %>%
  unique()
strand <- data_tmp %>%
  pull(strand) %>%
  unique()
start <- ifelse(strand == "+", tss - upstream, tss - downstream)
end <- ifelse(strand == "+", tss + downstream, tss + upstream)

region <- glue("{chrom}:{start}-{end}")
region

fn <- file.path(out_dir, "tss.bed")
write_tsv(data.frame(chrom, start, end), fn, col_names = FALSE)

#### ---- 2. 拉取给定区间内的TFBSs ---- ####
fn <- file.path(out_dir, "jaspar.bed")
jaspar_db <- "https://expdata.cmmt.ubc.ca/JASPAR/downloads/UCSC_tracks/2022/JASPAR2022_hg38.bb"
cmd <- glue("../bin/bigBedToBed -chrom={chrom} -start={start} -end={end} {jaspar_db} {fn}")
cmd
system(cmd)

#### ---- 3. 找到变化一致的regulon集合 ---- ####
seu <- qs::qread("../data/ifnb_pbmc_pyscenic/seurat_object.qs")
ras_mat <- qs::qread("../data/ifnb_pbmc_pyscenic/regulon_activity_score.qs")
dim(ras_mat)

seu[["Regulon"]] <- CreateAssayObject(data = t(ras_mat))
seu
DefaultAssay(seu) <- "Regulon"

source("../R/de_regulon.R")
seu$group <- factor(seu$group, levels = c("CTRL", "STIM"))
de_list <- DERegulon(seu, celltype = "celltype", group = "group", test.use = "wilcox")
head(de_list$`CD14 Mono`)

View(de_list[[1]])
summary(de_list[[1]]$avg_diff)

ggplot(de_list[[1]], aes(diff_rate, -log10(p_val_adj))) +
  geom_point() +
  labs(
    x = "Diff rate (%)",
    y = "-log10(adjusted p)"
  ) +
  theme_general(base_size = 50)

de_regulons <- format_change(mylist = de_list, celltype.levels = unique(seu$celltype))
View(de_regulons)
fn <- file.path(out_dir, "de_regulons.tsv")
write_tsv(de_regulons, fn)

de_regulons_long <- de_regulons %>%
  pivot_longer(cols = 2:ncol(.), values_to = "change", names_to = "celltype")

de_regulons_stat <- de_regulons_long %>%
  group_by(gene, change) %>%
  reframe(`# of celltypes` = n()) %>%
  arrange(gene, desc(`# of celltypes`)) %>%
  filter(grepl(pattern = "\\+", x = change))
View(de_regulons_stat)

up_regulons <- de_regulons_stat %>%
  pull(gene) %>%
  unique()
length(up_regulons)
up_TFs <- sub("(+)", "", up_regulons, fixed = TRUE)

#### ---- 4. 找到变化一致的regulon集合 ---- ####
header <- c("chrom", "start", "end", "motif", "score", "strand", "TF")
fn <- file.path(out_dir, "jaspar.bed")
jaspar_tfs <- read.table(fn, sep = "\t", header = FALSE, col.names = header)
length(unique(jaspar_tfs$TF))

View(jaspar_tfs)

jaspar_tfs <- jaspar_tfs %>%
  group_by(TF) %>%
  summarise(nTFs = n()) %>%
  arrange(desc(nTFs)) %>%
  mutate(keep = nTFs > 5) ## 至少有6个TFBS

jaspar_tfs <- toupper(subset(jaspar_tfs, keep)$TF)
length(jaspar_tfs)

## 处理异源二聚体特例
jaspar_tfs <- lapply(jaspar_tfs, function(xx) {
  unlist(strsplit(xx, split = "::"))
}) %>%
  do.call(c, .) %>%
  unique()
length(jaspar_tfs)

## SCENIC + Jaspar取交集
scenic_tfs <- up_TFs
length(scenic_tfs)

candidate_tfs <- intersect(scenic_tfs, jaspar_tfs)
length(candidate_tfs)

candidate_regulons <- paste0(candidate_tfs, "(+)")

View(de_regulons %>% filter(gene %in% candidate_regulons))


## 保存结果
header <- c("chrom", "start", "end", "motif", "score", "strand", "TF")
fn <- file.path(out_dir, "jaspar.bed")
input_bed <- read.table(fn, sep = "\t", header = FALSE, col.names = header)

filter_terms <- c(candidate_tfs, tolower(candidate_tfs) %>% Hmisc::capitalize())
filter_terms

is.in <- function(x, filter.terms) {
  if (grepl(":", x, fixed = TRUE)) {
    z <- strsplit(x, split = ":") %>% unlist()
    sapply(z, function(z0) {
      z0 %in% filter.terms
    }) %>% any()
  } else {
    x %in% filter.terms
  }
}

output_bed <- subset(input_bed, sapply(TF, function(x) is.in(x, filter_terms)))
output_bed <- output_bed %>%
  mutate(motif = TF)
fn <- file.path(out_dir, "jaspar_filtered.bed")
write_tsv(output_bed, fn, col_names = FALSE)
