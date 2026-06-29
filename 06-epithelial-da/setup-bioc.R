pkgs <- c("miloR", "edgeR")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) == 0L) {
  message("Bioc packages already installed: ", paste(pkgs, collapse = ", "))
  quit(save = "no", status = 0)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org", quiet = TRUE)
}

message("Installing via BiocManager: ", paste(missing, collapse = ", "))
BiocManager::install(missing, update = FALSE, ask = FALSE)
message("Done.")
