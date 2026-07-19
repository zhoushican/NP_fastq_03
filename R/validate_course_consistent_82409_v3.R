suppressPackageStartupMessages({
  library(Seurat)
})

## ponytail: resolve project from this file (works for NP_fastq / NP_fastq_03)
script_file <- sub(
  "^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]]
)
project_dir <- normalizePath(file.path(dirname(script_file), ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
arg_val <- function(flag, default) {
  i <- match(flag, args)
  if (!is.na(i) && i < length(args)) args[[i + 1]] else default
}
# ponytail: only the epithelial-integration branch differs across variants;
# candidate/level1/per-sample/v2 are shared inputs.
epi_variant <- arg_val("--epi-variant", "course_consistent_82409_v3")
audit_name <- if (epi_variant == "course_consistent_82409_v3") {
  "course_consistent_82409_v3_audit"
} else {
  paste0(epi_variant, "_audit")
}
output_dir <- file.path(project_dir, "results", audit_name)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(x, path, row.names = FALSE) {
  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = row.names,
    col.names = TRUE,
    na = "NA"
  )
}

checks <- data.frame(
  check = character(),
  pass = logical(),
  detail = character(),
  stringsAsFactors = FALSE
)
add_check <- function(name, pass, detail) {
  checks <<- rbind(
    checks,
    data.frame(
      check = name,
      pass = isTRUE(pass),
      detail = as.character(detail),
      stringsAsFactors = FALSE
    )
  )
}

paths <- list(
  qc = file.path(project_dir, "results/qc/filtered_seurat/np_filtered_qc_seurat.rds"),
  level1 = file.path(
    project_dir,
    "results/annotation/course_consistent_level1_82409_v3/integrated_review/seurat_object_level1.qs"
  ),
  candidate = file.path(
    project_dir,
    "results/annotation/course_consistent_level1_82409_v3/epithelial_candidates/seurat_object_counts.qs"
  ),
  per_sample = file.path(
    project_dir,
    "results/epi_annotation/course_consistent_82409_v3/per_sample"
  ),
  no_correction = file.path(
    project_dir, "results/epi_integration", epi_variant,
    "no_correction/seurat_object.qs"
  ),
  harmony = file.path(
    project_dir, "results/epi_integration", epi_variant,
    "harmony/seurat_object.qs"
  ),
  clean = file.path(
    project_dir, "results/epi_integration", epi_variant,
    "harmony/seurat_object_clean.qs"
  ),
  annotation = file.path(
    project_dir, "results/epi_integration", epi_variant,
    "harmony/annotation_integrated_epithelial.tsv"
  ),
  v2_candidate = file.path(
    project_dir,
    "results/annotation/course_consistent_level1_82409_v2/epithelial_candidates/seurat_object_counts.qs"
  ),
  v2_harmony = file.path(
    project_dir,
    "results/epi_integration/course_consistent_82409_v2/harmony/seurat_object.qs"
  ),
  v2_clean = file.path(
    project_dir,
    "results/epi_integration/course_consistent_82409_v2/harmony/seurat_object_clean.qs"
  )
)

## ponytail: v2 crosswalk is optional (NP_fastq_03 may not ship v2)
v2_keys <- c("v2_candidate", "v2_harmony", "v2_clean")
required_keys <- setdiff(names(paths), v2_keys)
missing_required <- required_keys[!vapply(paths[required_keys], file.exists, logical(1))]
missing_v2 <- v2_keys[!vapply(paths[v2_keys], file.exists, logical(1))]
add_check(
  "all_required_files_exist",
  !length(missing_required),
  if (length(missing_required)) paste(missing_required, collapse = ",") else "all present"
)
if (length(missing_required)) {
  write_tsv(checks, file.path(output_dir, "invariant_checks.tsv"))
  stop("Missing required audit files: ", paste(missing_required, collapse = ", "))
}
have_v2 <- !length(missing_v2)

object_counts <- data.frame(
  object = character(),
  n_cells = integer(),
  stringsAsFactors = FALSE
)
record_count <- function(name, cells) {
  object_counts <<- rbind(
    object_counts,
    data.frame(object = name, n_cells = length(cells), stringsAsFactors = FALSE)
  )
}

qc <- readRDS(paths$qc)
qc_cells <- colnames(qc)
record_count("qc_filtered", qc_cells)
rm(qc)
gc()

level1 <- qs::qread(paths$level1)
level1_cells <- colnames(level1)
record_count("level1_v3", level1_cells)
add_check("qc_count_is_82409", length(qc_cells) == 82409, length(qc_cells))
add_check(
  "level1_exactly_matches_qc",
  !anyDuplicated(level1_cells) && setequal(level1_cells, qc_cells),
  paste("qc", length(qc_cells), "level1", length(level1_cells))
)
rm(level1)
gc()

candidate <- qs::qread(paths$candidate)
candidate_cells <- colnames(candidate)
candidate_meta <- candidate@meta.data
record_count("epithelial_candidates_v3", candidate_cells)
add_check(
  "candidate_is_unique_qc_subset",
  !anyDuplicated(candidate_cells) && !length(setdiff(candidate_cells, qc_cells)),
  paste("candidate", length(candidate_cells))
)
add_check(
  "all_candidates_are_level1_epithelial",
  all(as.character(candidate_meta$level1_annotation) == "Epithelial"),
  paste(table(candidate_meta$level1_annotation), collapse = ";")
)
add_check(
  "all_candidates_have_v3_version",
  all(as.character(candidate_meta$epithelial_candidate_version) ==
    "course_consistent_82409_v3"),
  paste(unique(candidate_meta$epithelial_candidate_version), collapse = ",")
)

sample_sheet <- read.delim(
  file.path(project_dir, "metadata/samples.tsv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
sample_ids <- sample_sheet$sample_id
per_sample_rows <- list()
sample_cells <- character()
for (sample_id in sample_ids) {
  sample_file <- file.path(paths$per_sample, sample_id, "seurat_object.qs")
  sample_object <- qs::qread(sample_file)
  cells <- colnames(sample_object)
  sample_cells <- c(sample_cells, cells)
  subtype <- as.character(sample_object$epithelial_subtype_course)
  per_sample_rows[[sample_id]] <- data.frame(
    sample_id = sample_id,
    n_cells = length(cells),
    n_unknown = sum(subtype == "Unknown"),
    n_unresolved = sum(subtype == "Epithelial_unresolved"),
    n_exclude = sum(subtype == "Exclude"),
    candidate_version = paste(
      unique(as.character(sample_object$epithelial_candidate_version)),
      collapse = ","
    ),
    level1_labels = paste(
      unique(as.character(sample_object$level1_annotation)),
      collapse = ","
    ),
    stringsAsFactors = FALSE
  )
  rm(sample_object)
  gc()
}
per_sample_summary <- do.call(rbind, per_sample_rows)
write_tsv(per_sample_summary, file.path(output_dir, "per_sample_reconciled.tsv"))
record_count("per_sample_union_v3", sample_cells)
add_check(
  "nine_per_sample_objects_present",
  nrow(per_sample_summary) == 9 && setequal(per_sample_summary$sample_id, sample_ids),
  paste(per_sample_summary$sample_id, collapse = ",")
)
add_check(
  "per_sample_union_exactly_matches_candidate",
  !anyDuplicated(sample_cells) && setequal(sample_cells, candidate_cells),
  paste("per_sample", length(sample_cells), "candidate", length(candidate_cells))
)
add_check(
  "per_sample_level1_metadata_is_v3_epithelial",
  all(per_sample_summary$candidate_version == "course_consistent_82409_v3") &&
    all(per_sample_summary$level1_labels == "Epithelial"),
  "all nine samples"
)

no_correction <- qs::qread(paths$no_correction)
no_correction_cells <- colnames(no_correction)
record_count("no_correction_v3", no_correction_cells)
add_check(
  "no_correction_exactly_matches_candidate",
  !anyDuplicated(no_correction_cells) && setequal(no_correction_cells, candidate_cells),
  length(no_correction_cells)
)
add_check(
  "no_correction_metadata_is_v3_epithelial",
  all(as.character(no_correction$epithelial_candidate_version) ==
    "course_consistent_82409_v3") &&
    all(as.character(no_correction$level1_annotation) == "Epithelial"),
  "authoritative Level1 metadata retained"
)
rm(no_correction)
gc()

harmony <- qs::qread(paths$harmony)
harmony_cells <- colnames(harmony)
harmony_meta <- harmony@meta.data
record_count("harmony_full_v3", harmony_cells)
required_columns <- c(
  "sample_id", "level1_annotation", "epithelial_candidate_version",
  "epithelial_harmony_clusters", "epithelial_subtype_final",
  "epithelial_parent_final", "is_epithelial_clean"
)
add_check(
  "harmony_exactly_matches_candidate",
  !anyDuplicated(harmony_cells) && setequal(harmony_cells, candidate_cells),
  length(harmony_cells)
)
add_check(
  "harmony_required_metadata_present",
  all(required_columns %in% colnames(harmony_meta)),
  paste(setdiff(required_columns, colnames(harmony_meta)), collapse = ",")
)
add_check(
  "harmony_metadata_is_v3_epithelial",
  all(as.character(harmony_meta$epithelial_candidate_version) ==
    "course_consistent_82409_v3") &&
    all(as.character(harmony_meta$level1_annotation) == "Epithelial"),
  "authoritative Level1 metadata retained"
)
add_check(
  "harmony_has_no_unknown_or_unresolved_final_labels",
  !any(as.character(harmony_meta$epithelial_subtype_final) %in%
    c("Unknown", "Epithelial_unresolved")),
  paste(table(harmony_meta$epithelial_subtype_final), collapse = ";")
)

annotation <- read.delim(paths$annotation, stringsAsFactors = FALSE, check.names = FALSE)
harmony_clusters <- sort(unique(as.character(harmony_meta$epithelial_harmony_clusters)))
add_check(
  "integrated_annotation_exactly_covers_clusters",
  !anyDuplicated(annotation$cluster) &&
    setequal(as.character(annotation$cluster), harmony_clusters),
  paste("clusters", length(harmony_clusters), "rows", nrow(annotation))
)
add_check(
  "integrated_annotation_is_manually_reviewed",
  all(startsWith(as.character(annotation$review_status),
    "manual_marker_and_cross_version_review_v3")),
  paste(unique(annotation$review_status), collapse = ",")
)

clean <- qs::qread(paths$clean)
clean_cells <- colnames(clean)
clean_meta <- clean@meta.data
record_count("harmony_clean_v3", clean_cells)
expected_clean_cells <- harmony_cells[as.logical(harmony_meta$is_epithelial_clean)]
add_check(
  "clean_is_exact_expected_subset",
  !anyDuplicated(clean_cells) && setequal(clean_cells, expected_clean_cells),
  paste("clean", length(clean_cells), "expected", length(expected_clean_cells))
)
add_check(
  "clean_contains_no_excluded_labels",
  !any(as.character(clean_meta$epithelial_parent_final) %in%
    c("Exclude", "Epithelial_unresolved", "Unknown")),
  paste(unique(clean_meta$epithelial_parent_final), collapse = ",")
)

if (have_v2) {
  v2_candidate <- qs::qread(paths$v2_candidate)
  v2_candidate_cells <- colnames(v2_candidate)
  rm(v2_candidate)
  gc()
  v2_harmony <- qs::qread(paths$v2_harmony)
  v2_harmony_meta <- v2_harmony@meta.data
  v2_harmony_cells <- colnames(v2_harmony)
  v2_clean <- qs::qread(paths$v2_clean)
  v2_clean_cells <- colnames(v2_clean)
  record_count("epithelial_candidates_v2", v2_candidate_cells)
  record_count("harmony_full_v2", v2_harmony_cells)
  record_count("harmony_clean_v2", v2_clean_cells)

  cell_set_comparison <- data.frame(
    comparison = c("candidate_v2_vs_v3", "clean_v2_vs_v3"),
    old_n = c(length(v2_candidate_cells), length(v2_clean_cells)),
    new_n = c(length(candidate_cells), length(clean_cells)),
    intersection = c(
      length(intersect(v2_candidate_cells, candidate_cells)),
      length(intersect(v2_clean_cells, clean_cells))
    ),
    old_only = c(
      length(setdiff(v2_candidate_cells, candidate_cells)),
      length(setdiff(v2_clean_cells, clean_cells))
    ),
    new_only = c(
      length(setdiff(candidate_cells, v2_candidate_cells)),
      length(setdiff(clean_cells, v2_clean_cells))
    ),
    stringsAsFactors = FALSE
  )
  write_tsv(cell_set_comparison, file.path(output_dir, "v2_v3_cell_set_comparison.tsv"))

  v2_counts <- as.data.frame(table(
    epithelial_subtype_final = as.character(v2_harmony_meta$epithelial_subtype_final)
  ))
  v3_counts <- as.data.frame(table(
    epithelial_subtype_final = as.character(harmony_meta$epithelial_subtype_final)
  ))
  names(v2_counts)[2] <- "v2_n"
  names(v3_counts)[2] <- "v3_n"
  subtype_comparison <- merge(v2_counts, v3_counts, by = "epithelial_subtype_final", all = TRUE)
  subtype_comparison$v2_n[is.na(subtype_comparison$v2_n)] <- 0
  subtype_comparison$v3_n[is.na(subtype_comparison$v3_n)] <- 0
  subtype_comparison$delta_v3_minus_v2 <- subtype_comparison$v3_n - subtype_comparison$v2_n
  write_tsv(subtype_comparison, file.path(output_dir, "v2_v3_subtype_comparison.tsv"))

  common_cells <- intersect(v2_harmony_cells, harmony_cells)
  label_crosswalk <- as.data.frame(table(
    v2_label = as.character(v2_harmony_meta[common_cells, "epithelial_subtype_final"]),
    v3_label = as.character(harmony_meta[common_cells, "epithelial_subtype_final"])
  ))
  label_crosswalk <- label_crosswalk[label_crosswalk$Freq > 0, , drop = FALSE]
  write_tsv(label_crosswalk, file.path(output_dir, "v2_v3_label_crosswalk.tsv"))
} else {
  message("v2 objects missing; skipping v2↔v3 crosswalk tables: ",
    paste(missing_v2, collapse = ","))
}

candidate_source <- as.data.frame(table(
  sample_id = as.character(candidate_meta$sample_id),
  epithelial_candidate_source = as.character(candidate_meta$epithelial_candidate_source)
))
candidate_source <- candidate_source[candidate_source$Freq > 0, , drop = FALSE]
write_tsv(candidate_source, file.path(output_dir, "candidate_source_by_sample.tsv"))
write_tsv(object_counts, file.path(output_dir, "object_cell_counts.tsv"))
write_tsv(checks, file.path(output_dir, "invariant_checks.tsv"))

v2_delta_line <- if (have_v2) {
  paste0("- v2 to v3 clean-cell delta: ", length(clean_cells) - length(v2_clean_cells))
} else {
  "- v2 to v3 clean-cell delta: NA (v2 objects not present)"
}
summary_lines <- c(
  paste0("# ", epi_variant, " audit"),
  "",
  paste0("- QC cells: ", length(qc_cells)),
  paste0("- Level1 cells: ", length(level1_cells)),
  paste0("- Epithelial candidates: ", length(candidate_cells)),
  paste0("- Clean epithelial cells: ", length(clean_cells)),
  paste0("- Excluded after integrated review: ", length(harmony_cells) - length(clean_cells)),
  v2_delta_line,
  paste0("- Checks passed: ", sum(checks$pass), "/", nrow(checks)),
  "",
  "The v3 branch restores cycling cells only when epithelial lineage evidence is strong.",
  "Final labels were reviewed using integrated markers and v2-v3 cell-level concordance."
)
writeLines(summary_lines, file.path(output_dir, "AUDIT_SUMMARY.md"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

rm(candidate, harmony, clean, candidate_meta, harmony_meta, clean_meta)
if (have_v2) rm(v2_harmony, v2_clean, v2_harmony_meta)
gc()

failed <- checks$check[!checks$pass]
if (length(failed)) {
  stop(epi_variant, " audit failed: ", paste(failed, collapse = ", "))
}
message(epi_variant, " audit passed: ", output_dir)
