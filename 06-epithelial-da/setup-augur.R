if (requireNamespace("Augur", quietly = TRUE)) {
  message("Augur already installed: ", packageVersion("Augur"))
  quit(save = "no", status = 0)
}

if (!requireNamespace("remotes", quietly = TRUE)) {
  stop("Package 'remotes' is required to install Augur.")
}

install_gh <- function(repo, pkg = sub("^[^/]+/", "", repo)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    remotes::install_github(repo, upgrade = "never", quiet = TRUE)
  }
}

message("Installing Augur dependencies from GitHub ...")
install_gh("Bioconductor/MatrixGenerics")
install_gh("const-ae/sparseMatrixStats", "sparseMatrixStats")
remotes::install_github("neurorestore/Augur", upgrade = "never", quiet = TRUE)
message("Augur installed: ", packageVersion("Augur"))
