#!/usr/bin/env Rscript
# Track B 细亚型 (epithelial_subtype) × 0725 main5 (epithelial_subtype_0725) 逐 cluster 映射
# 内存安全：0725 侧用已导出的 TSV（不加载对象）；Track B 侧只加载一次、取 meta 后立即释放。
# 运行：cd epi_integration && pixi run Rscript scripts/map_trackb_vs_0725.R
suppressPackageStartupMessages({library(data.table)})

REPO <- "/home/zsc/projects/NP_fastq_03"
tb_qs   <- file.path(REPO, "results/epi_integration/NP_epithelial_integrated/harmony/seurat_object.qs")
r0_meta <- file.path(REPO, "results/repro_np_fastq_01/epi_integration/NP_epithelial_integrated/harmony/marker_naming_0725/cell_metadata_0725_marker_named.tsv.gz")
out     <- file.path(REPO, "results/repro_np_fastq_01/mapping_trackB_vs_0725.tsv")

# --- 0725 侧（轻量 TSV）---
m0 <- fread(r0_meta)
bc0 <- if ("barcode" %in% names(m0)) m0$barcode else m0[[1]]
sub0 <- m0[["epithelial_subtype_0725"]]
cl0  <- if ("epithelial_harmony_clusters" %in% names(m0)) m0[["epithelial_harmony_clusters"]] else NA
d0 <- data.table(barcode = bc0, subtype_0725 = sub0, cluster_0725 = cl0)

# --- Track B 侧（只加载一次）---
library(qs)
tb <- qs::qread(tb_qs)
mt <- tb@meta.data
dtb <- data.table(barcode = rownames(mt), subtype_trackB = as.character(mt[["epithelial_subtype"]]))
rm(tb, mt); gc()

# --- 交集 + 交叉表 ---
mg <- merge(d0, dtb, by = "barcode")
cat("Overlap cells:", nrow(mg), "\n\n")

ct <- dcast(mg, subtype_trackB ~ subtype_0725, fun.aggregate = length, value.var = "barcode")
fwrite(ct, out, sep = "\t")
cat("Wrote:", out, "\n\n")
print(ct)

# 每个 Track B 亚型的主映射（占比最高的 0725 标签）
cat("\n=== Track B -> 0725 主映射 ===\n")
mm <- mg[, .N, by = .(subtype_trackB, subtype_0725)][order(subtype_trackB, -N)]
mm[, frac := round(N / sum(N), 3), by = subtype_trackB]
print(mm[mm[, .I[which.max(N)], by = subtype_trackB]$V1])
