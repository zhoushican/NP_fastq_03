suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
})

## ponytail: minimal probe — does the whole-cell Harmony clustering reproduce
## itself run-to-run under identical env + seed? Mirrors script 14 core only.
project_dir <- "/home/zsc/projects/NP_fastq_03"
input_file <- file.path(
  project_dir,
  "results/integration/course_consistent_level1_82409_v3/no_correction/seurat_object.qs"
)
stored_meta <- file.path(
  project_dir,
  "results/integration/course_consistent_level1_82409_v3/harmony/metadata.tsv"
)

cat("OMP_NUM_THREADS=", Sys.getenv("OMP_NUM_THREADS", "<unset>"),
    " OPENBLAS/MKL threads env as-is\n", sep = "")

seu0 <- qs::qread(input_file)
seu0 <- JoinLayers(seu0)

run_once <- function(seu) {
  set.seed(20260718)
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu <- ScaleData(seu, verbose = FALSE)
  seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
  seu <- RunHarmony(
    object = seu, group.by.vars = "sample_id",
    reduction.use = "pca", dims.use = 1:30, theta = 2, verbose = FALSE
  )
  seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:30, verbose = FALSE)
  seu <- FindClusters(seu, resolution = 0.4, random.seed = 20260718, verbose = FALSE)
  list(
    harmony = Embeddings(seu, "harmony"),
    clusters = as.character(seu$RNA_snn_res.0.4),
    cells = colnames(seu)
  )
}

ari <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  sum_comb <- function(x) sum(choose(x, 2))
  ai <- rowSums(tab); bj <- colSums(tab)
  idx <- sum_comb(as.vector(tab))
  ea <- sum_comb(ai); eb <- sum_comb(bj)
  expected <- ea * eb / choose(n, 2)
  maxi <- (ea + eb) / 2
  (idx - expected) / (maxi - expected)
}

cat("\n=== RUN 1 ===\n"); r1 <- run_once(seu0)
cat("=== RUN 2 ===\n");   r2 <- run_once(seu0)

stopifnot(identical(r1$cells, r2$cells))

## 1) numeric divergence of harmony embedding between two identical runs
d <- abs(r1$harmony - r2$harmony)
cat("\n--- Harmony embedding run1 vs run2 ---\n")
cat("max abs diff   :", format(max(d), digits = 6), "\n")
cat("mean abs diff  :", format(mean(d), digits = 6), "\n")
cat("identical?     :", identical(r1$harmony, r2$harmony), "\n")

## 2) clustering partition agreement (label-permutation invariant)
cat("\n--- Clustering run1 vs run2 (res=0.4) ---\n")
cat("n clusters run1:", length(unique(r1$clusters)), "\n")
cat("n clusters run2:", length(unique(r2$clusters)), "\n")
cat("ARI run1~run2  :", format(ari(r1$clusters, r2$clusters), digits = 6), "\n")

## 3) compare run1 to STORED harmony clusters (the archived NP_fastq_03 result)
md <- read.delim(stored_meta, stringsAsFactors = FALSE, check.names = FALSE)
rn <- md[[1]]
cl_col <- grep("^RNA_snn_res\\.0\\.4$|harmony_clusters", colnames(md), value = TRUE)[1]
stored <- setNames(as.character(md[[cl_col]]), rn)
common <- intersect(r1$cells, names(stored))
cat("\n--- Run1 vs STORED (", cl_col, ") on ", length(common), " common cells ---\n", sep = "")
cat("ARI run1~stored:", format(ari(r1$clusters[match(common, r1$cells)], stored[common]), digits = 6), "\n")

cat("\nDONE\n")
