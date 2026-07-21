## Build v3-main5 snapshot for 04/05/06 (+ trajectory).
##
## NP_MAIN5_SOURCE:
##   local     — NP_fastq_03 epi_integration clean (default for reproducible local line)
##   np_fastq  — NP_fastq audited clean (35,340; publication-aligned snapshot)
##
## Keep parents: Basal, Suprabasal, Secretory, Ciliated, Glandular
## Drop: Cycling_Basal, Ionocyte, Tuft/Brush_Tuft (and any other non-main5)
## Preserve Level3 subtype columns (epithelial_subtype_final).
##
## Rebuilds from counts + metadata + reductions so Cells()/ncol()/reductions agree.
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

script_file <- sub(
  "^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]]
)
project_dir <- normalizePath(file.path(dirname(script_file), "../.."), mustWork = TRUE)
harmony_dir <- file.path(
  project_dir,
  "results/epi_integration/course_consistent_82409_v3/harmony"
)

main5_source <- tolower(Sys.getenv("NP_MAIN5_SOURCE", "local"))
snapshot_id <- Sys.getenv("NP_MAIN5_SNAPSHOT_ID", unset = NA)
if (is.na(snapshot_id) || !nzchar(snapshot_id)) {
  snapshot_id <- if (main5_source == "np_fastq") "main5_v1" else "main5_v1_local"
}

default_input <- if (main5_source == "np_fastq") {
  "/home/zsc/projects/NP_fastq/results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean.qs"
} else {
  file.path(harmony_dir, "seurat_object_clean.qs")
}
input_file <- Sys.getenv("NP_MAIN5_INPUT", default_input)
out_dir <- harmony_dir
out_file <- file.path(out_dir, paste0("seurat_object_clean_", snapshot_id, ".qs"))
manifest_dir <- file.path(
  project_dir,
  "results/epi_integration/course_consistent_82409_v3",
  snapshot_id
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(manifest_dir, recursive = TRUE, showWarnings = FALSE)

keep_parents <- c("Basal", "Suprabasal", "Secretory", "Ciliated", "Glandular")
expected_n_env <- Sys.getenv("NP_MAIN5_EXPECTED_N", unset = NA)
expected_n <- if (is.na(expected_n_env) || !nzchar(expected_n_env)) {
  NA_integer_
} else {
  as.integer(expected_n_env)
}
if (main5_source == "np_fastq" && is.na(expected_n)) {
  expected_n <- 32997L
}

stopifnot(file.exists(input_file))
seu <- qs::qread(input_file)
message("Loaded: ", input_file)
message("  ncol=", ncol(seu))

req <- c("epithelial_parent_final", "epithelial_subtype_final", "is_epithelial_clean", "sample_id")
miss <- setdiff(req, colnames(seu@meta.data))
if (length(miss)) {
  stop("Missing required metadata columns: ", paste(miss, collapse = ", "))
}

## clean object should already be clean; still enforce the flag when present
clean_ok <- as.logical(seu$is_epithelial_clean)
if (any(is.na(clean_ok)) || !all(clean_ok)) {
  message("Filtering to is_epithelial_clean == TRUE (", sum(clean_ok, na.rm = TRUE), "/", ncol(seu), ")")
  seu <- seu[, which(clean_ok)]
}

keep <- as.character(seu$epithelial_parent_final) %in% keep_parents
cells <- colnames(seu)[keep]
message(
  "Keeping ", length(cells), "/", ncol(seu),
  " cells across parents: ", paste(keep_parents, collapse = ", ")
)
if (!is.na(expected_n) && length(cells) != expected_n) {
  warning(
    "main5 n=", length(cells), " differs from expected ", expected_n,
    ". Proceeding, but audit carefully."
  )
}

counts <- SeuratObject::LayerData(seu, layer = "counts")[, cells, drop = FALSE]
meta <- seu@meta.data[cells, , drop = FALSE]
stopifnot(identical(colnames(counts), rownames(meta)))

out <- CreateSeuratObject(counts = counts, meta.data = meta)
for (red in Reductions(seu)) {
  obj <- seu@reductions[[red]]
  emb <- obj@cell.embeddings[cells, , drop = FALSE]
  load_emb <- tryCatch(
    obj@feature.loadings,
    error = function(e) matrix(nrow = 0, ncol = 0)
  )
  out[[red]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb,
    loadings = if (nrow(load_emb) > 0) load_emb else new(Class = "matrix"),
    key = obj@key,
    assay = "RNA"
  )
}

## attach endotype from sample sheet
sample_map <- read.delim(file.path(project_dir, "metadata/samples.tsv"), stringsAsFactors = FALSE)
endotype_map <- setNames(as.character(sample_map$np_endotype), sample_map$sample_id)
out$np_endotype <- unname(endotype_map[as.character(out$sample_id)])
if (any(is.na(out$np_endotype))) {
  stop("Missing np_endotype for samples: ", paste(unique(out$sample_id[is.na(out$np_endotype)]), collapse = ", "))
}

stopifnot(length(Cells(out)) == ncol(out))
parent_tab <- sort(table(as.character(out$epithelial_parent_final)), decreasing = TRUE)
parent_tab <- parent_tab[parent_tab > 0]
subtype_tab <- as.data.frame(table(
  epithelial_parent_final = out$epithelial_parent_final,
  epithelial_subtype_final = out$epithelial_subtype_final
), stringsAsFactors = FALSE)
subtype_tab <- subtype_tab[subtype_tab$Freq > 0, , drop = FALSE]
subtype_tab <- subtype_tab[order(-subtype_tab$Freq), , drop = FALSE]

sample_parent <- as.data.frame(table(
  sample_id = out$sample_id,
  epithelial_parent_final = out$epithelial_parent_final
), stringsAsFactors = FALSE)
sample_parent <- sample_parent[sample_parent$Freq > 0, , drop = FALSE]

sample_subtype <- as.data.frame(table(
  sample_id = out$sample_id,
  epithelial_parent_final = out$epithelial_parent_final,
  epithelial_subtype_final = out$epithelial_subtype_final
), stringsAsFactors = FALSE)
sample_subtype <- sample_subtype[sample_subtype$Freq > 0, , drop = FALSE]

## write tables
write_tsv <- function(df, path) {
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

parent_counts <- data.frame(
  epithelial_parent_final = names(parent_tab),
  N = as.integer(parent_tab),
  stringsAsFactors = FALSE
)
write_tsv(parent_counts, file.path(manifest_dir, "main5_parent_counts.tsv"))
write_tsv(subtype_tab, file.path(manifest_dir, "main5_subtype_counts.tsv"))
write_tsv(sample_parent, file.path(manifest_dir, "main5_sample_x_parent_counts.tsv"))
write_tsv(sample_subtype, file.path(manifest_dir, "main5_sample_x_subtype_counts.tsv"))

## input / provenance manifest
git_hash <- tryCatch(
  system("git -C /home/zsc/projects/NP_fastq rev-parse --short HEAD 2>/dev/null", intern = TRUE)[1],
  error = function(e) NA_character_
)
manifest <- data.frame(
  key = c(
    "snapshot_id", "main5_source", "source_project", "source_object", "source_n_clean",
    "filter_rule", "keep_parents", "n_main5", "expected_n_main5",
    "output_object", "manifest_dir", "np_fastq_git_short", "created_at"
  ),
  value = c(
    snapshot_id,
    main5_source,
    if (main5_source == "np_fastq") "/home/zsc/projects/NP_fastq" else project_dir,
    input_file,
    as.character(ncol(seu)),
    "is_epithelial_clean==TRUE & epithelial_parent_final %in% main5",
    paste(keep_parents, collapse = ","),
    as.character(ncol(out)),
    if (is.na(expected_n)) "NA" else as.character(expected_n),
    out_file,
    manifest_dir,
    ifelse(is.na(git_hash), "NA", git_hash),
    format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  ),
  stringsAsFactors = FALSE
)
write_tsv(manifest, file.path(manifest_dir, "INPUT_MANIFEST.tsv"))

audit_lines <- c(
  paste0("# ", snapshot_id, " audit"),
  "",
  paste0("- main5_source: ", main5_source),
  paste0("- Source: `", input_file, "`"),
  paste0("- Source clean n: ", ncol(seu)),
  paste0(
    "- main5 n: ", ncol(out),
    if (is.na(expected_n)) "" else paste0(" (expected ", expected_n, ")")
  ),
  paste0(
    "- pass_expected_n: ",
    if (is.na(expected_n)) "NA (no expected n)" else ncol(out) == expected_n
  ),
  paste0("- parents present: ", paste(names(parent_tab), collapse = ", ")),
  paste0("- parent set exact: ", setequal(names(parent_tab), keep_parents)),
  paste0("- Level3 subtypes kept: ", paste(unique(out$epithelial_subtype_final), collapse = ", ")),
  paste0("- samples: ", paste(sort(unique(out$sample_id)), collapse = ", ")),
  paste0("- reductions: ", paste(Reductions(out), collapse = ", ")),
  "",
  "## Parent counts",
  paste0("- ", names(parent_tab), ": ", as.integer(parent_tab))
)
writeLines(audit_lines, file.path(manifest_dir, "AUDIT_SUMMARY.md"))
writeLines(capture.output(sessionInfo()), file.path(manifest_dir, "sessionInfo.txt"))

qs::qsave(out, out_file)
## also copy count tables next to the qs for convenience
file.copy(
  file.path(manifest_dir, "main5_parent_counts.tsv"),
  file.path(out_dir, paste0(snapshot_id, "_parent_counts.tsv")),
  overwrite = TRUE
)

message("Saved main5 snapshot -> ", out_file)
message("Manifest/audit -> ", manifest_dir)
print(parent_tab)
