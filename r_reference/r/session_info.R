#!/usr/bin/env Rscript
# Report the R reference environment for the SCTransform v2 port.
#
# Read-only: prints to standard output, installs nothing and writes no file.
# Home-directory paths are shown as "~" so the output can be committed.
#
# Usage:
#   Rscript r_reference/r/session_info.R          # metadata only, loads no package
#   Rscript r_reference/r/session_info.R --load   # also loads Seurat + sctransform
#                                               # so sessionInfo() lists their imports
#
# To keep a copy, redirect to a new, versioned file; do not overwrite an
# existing reference record.

options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
load_packages <- "--load" %in% args

packages <- c(
  # reference implementation
  "Seurat", "SeuratObject", "sctransform", "glmGamPoi",
  # numerical dependencies used on the v2 path
  "Matrix", "MASS", "matrixStats", "Rcpp", "RcppArmadillo", "RcppEigen",
  "RcppThread", "future", "future.apply", "parallelly",
  # Bioconductor dependencies of glmGamPoi
  "BiocGenerics", "MatrixGenerics", "S4Arrays", "SparseArray", "DelayedArray",
  "DelayedMatrixStats", "SummarizedExperiment", "SingleCellExperiment",
  "HDF5Array", "beachmat", "assorthead"
)

redact_home <- function(x) {
  home <- c(path.expand("~"), normalizePath("~", mustWork = FALSE))
  for (h in unique(home[nzchar(home)])) x <- gsub(h, "~", x, fixed = TRUE)
  x
}

first_field <- function(desc, fields) {
  for (f in fields) {
    value <- desc[[f]]
    if (!is.null(value) && !is.na(value)) return(as.character(value))
  }
  NA_character_
}

describe <- function(pkg) {
  path <- system.file(package = pkg)
  if (!nzchar(path)) {
    return(data.frame(package = pkg, version = "NOT INSTALLED", source = NA,
                      commit = NA, packaged_or_published = NA, built = NA))
  }
  desc <- unclass(packageDescription(pkg, lib.loc = dirname(path)))
  data.frame(
    package = pkg,
    version = desc$Version,
    source = first_field(desc, c("Repository", "git_url", "RemoteUrl", "biocViews", "Priority")),
    commit = first_field(desc, c("RemoteSha", "git_last_commit")),
    packaged_or_published = first_field(desc, c("Date/Publication", "Packaged")),
    built = desc$Built
  )
}

section <- function(title) cat("\n## ", title, "\n", sep = "")

section("R")
cat(R.version.string, "\n")
cat("platform:", R.version$platform, "\n")
cat("RNGkind:", paste(RNGkind(), collapse = " / "), "\n")
cat("BLAS:", redact_home(extSoftVersion()[["BLAS"]]), "\n")
cat("LAPACK:", redact_home(La_library()), "(", La_version(), ")\n")
cat("library paths:", paste(redact_home(.libPaths()), collapse = ", "), "\n")

section("Packages")
info <- do.call(rbind, lapply(packages, describe))
info$source <- substr(info$source, 1, 48)
info$built <- sub(";.*$", "", info$built)
print(info, row.names = FALSE, right = FALSE)

section("Estimator that vst.flavor = 'v2' would select")
# Mirrors the check in sctransform::vst(), which calls requireNamespace().
# "Installed" is tested here without loading, so a broken install is not caught.
if (nzchar(system.file(package = "glmGamPoi"))) {
  cat("glmGamPoi is installed -> method = 'glmGamPoi_offset'\n")
} else {
  cat("glmGamPoi is NOT installed -> method falls back to 'nb_offset' (MASS::glm.nb)\n")
}

if (load_packages) {
  for (pkg in c("Seurat", "sctransform")) {
    ok <- suppressPackageStartupMessages(requireNamespace(pkg, quietly = TRUE))
    if (!ok) cat("could not load", pkg, "\n")
  }
}

section("sessionInfo()")
cat(redact_home(capture.output(print(sessionInfo()))), sep = "\n")
