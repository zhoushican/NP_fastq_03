#!/usr/bin/env Rscript
## ponytail: barcode/count compare NP_fastq_03 vs NP_fastq (TSV only)
suppressPackageStartupMessages(library(data.table))

a03 <- "/home/zsc/projects/NP_fastq_03"
a01 <- "/home/zsc/projects/NP_fastq"
out <- file.path(a03, "results/course_consistent_82409_v3_ccreg_vs_NP_fastq")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

## metadata.tsv from np_write_tsv(..., row.names=TRUE): first col = barcode (often unnamed)
load_meta <- function(path) {
  if (!file.exists(path)) return(NULL)
  dt <- fread(path)
  if ("cell_barcode" %in% names(dt)) {
    dt[, barcode := as.character(cell_barcode)]
  } else if ("barcode" %in% names(dt)) {
    dt[, barcode := as.character(barcode)]
  } else {
    dt[, barcode := as.character(dt[[1]])]
  }
  dt
}

summary_rows <- list()
add <- function(item, detail) {
  summary_rows[[length(summary_rows) + 1]] <<- data.table(item = item, detail = as.character(detail))
}

cand03 <- load_meta(file.path(a03, "results/annotation/course_consistent_level1_82409_v3/epithelial_candidates/metadata.tsv"))
cand01 <- load_meta(file.path(a01, "results/annotation/course_consistent_level1_82409_v3/epithelial_candidates/metadata.tsv"))
harm03 <- load_meta(file.path(a03, "results/epi_integration/course_consistent_82409_v3_ccreg/harmony/metadata.tsv"))
harm01 <- load_meta(file.path(a01, "results/epi_integration/course_consistent_82409_v3_ccreg/harmony/metadata.tsv"))
cts03 <- if (file.exists(file.path(a03, "results/epi_integration/course_consistent_82409_v3_ccreg/harmony/epithelial_subtype_final_counts.tsv")))
  fread(file.path(a03, "results/epi_integration/course_consistent_82409_v3_ccreg/harmony/epithelial_subtype_final_counts.tsv")) else NULL
cts01 <- if (file.exists(file.path(a01, "results/epi_integration/course_consistent_82409_v3_ccreg/harmony/epithelial_subtype_final_counts.tsv")))
  fread(file.path(a01, "results/epi_integration/course_consistent_82409_v3_ccreg/harmony/epithelial_subtype_final_counts.tsv")) else NULL
aud03 <- if (file.exists(file.path(a03, "results/course_consistent_82409_v3_ccreg_audit/invariant_checks.tsv")))
  fread(file.path(a03, "results/course_consistent_82409_v3_ccreg_audit/invariant_checks.tsv")) else NULL
aud01 <- if (file.exists(file.path(a01, "results/course_consistent_82409_v3_ccreg_audit/invariant_checks.tsv")))
  fread(file.path(a01, "results/course_consistent_82409_v3_ccreg_audit/invariant_checks.tsv")) else NULL

if (!is.null(cand03) && !is.null(cand01)) {
  b3 <- unique(cand03$barcode); b1 <- unique(cand01$barcode)
  add("candidate_n_03", length(b3))
  add("candidate_n_NP_fastq", length(b1))
  add("candidate_intersection", length(intersect(b3, b1)))
  add("candidate_only_03", length(setdiff(b3, b1)))
  add("candidate_only_NP_fastq", length(setdiff(b1, b3)))
  add("candidate_identical_set", identical(sort(b3), sort(b1)))
} else {
  add("candidate_compare", paste("missing", if (is.null(cand03)) "03" else "", if (is.null(cand01)) "NP_fastq" else ""))
}

if (!is.null(harm03) && !is.null(harm01)) {
  b3 <- unique(harm03$barcode); b1 <- unique(harm01$barcode)
  add("harmony_n_03", length(b3))
  add("harmony_n_NP_fastq", length(b1))
  add("harmony_intersection", length(intersect(b3, b1)))
  add("harmony_identical_set", identical(sort(b3), sort(b1)))
  if ("epithelial_subtype_final" %in% names(harm03) && "epithelial_subtype_final" %in% names(harm01)) {
    c3 <- harm03[epithelial_subtype_final != "Exclude"]
    c1 <- harm01[epithelial_subtype_final != "Exclude"]
    add("clean_n_03", nrow(c3))
    add("clean_n_NP_fastq", nrow(c1))
    add("clean_intersection", length(intersect(c3$barcode, c1$barcode)))
    add("clean_identical_set", identical(sort(c3$barcode), sort(c1$barcode)))
    common <- intersect(b3, b1)
    s3 <- setNames(as.character(harm03$epithelial_subtype_final), harm03$barcode)
    s1 <- setNames(as.character(harm01$epithelial_subtype_final), harm01$barcode)
    add("subtype_label_agreement_on_common_barcodes", round(mean(s3[common] == s1[common], na.rm = TRUE), 4))
  }
} else {
  add("harmony_compare", paste("missing", if (is.null(harm03)) "03" else "", if (is.null(harm01)) "NP_fastq" else ""))
}

if (!is.null(cts03) && !is.null(cts01)) {
  if ("Freq" %in% names(cts03)) setnames(cts03, "Freq", "N", skip_absent = TRUE)
  if ("Freq" %in% names(cts01)) setnames(cts01, "Freq", "N", skip_absent = TRUE)
  if (!"N" %in% names(cts03)) names(cts03)[1:2] <- c("epithelial_subtype_final", "N")
  if (!"N" %in% names(cts01)) names(cts01)[1:2] <- c("epithelial_subtype_final", "N")
  mg <- merge(
    cts01[, .(epithelial_subtype_final, N_NP_fastq = N)],
    cts03[, .(epithelial_subtype_final, N_03 = N)],
    by = "epithelial_subtype_final", all = TRUE
  )
  mg[is.na(N_NP_fastq), N_NP_fastq := 0L]
  mg[is.na(N_03), N_03 := 0L]
  mg[, match := N_NP_fastq == N_03]
  fwrite(mg, file.path(out, "subtype_counts_compare.tsv"), sep = "\t")
  add("subtype_counts_all_match", all(mg$match))
  print(mg)
}

if (!is.null(aud03)) add("audit_03_pass", paste0(sum(aud03$pass), "/", nrow(aud03)))
if (!is.null(aud01)) add("audit_NP_fastq_pass", paste0(sum(aud01$pass), "/", nrow(aud01)))

sum_dt <- rbindlist(summary_rows)
fwrite(sum_dt, file.path(out, "summary.tsv"), sep = "\t")
print(sum_dt)
message("Wrote: ", out)
