# ===========================================================================
# dependencies.R - the packages the pipeline needs, and how to install them
#
#   Rscript dependencies.R            install whatever is missing
#   Rscript dependencies.R --check    only report what is installed
#
# Versions are pinned by renv: the first run of run_all.R snapshots the working
# library into renv.lock, and every later run restores from it (config.R,
# USE_RENV). Nothing here hard-codes a version number, because the versions
# that matter are the ones that actually ran the analysis.
# ===========================================================================

CRAN_PACKAGES <- c(
  "dplyr", "tidyr", "tibble", "data.table", "matrixStats", "jsonlite",
  "survival", "timeROC", "pheatmap", "ggplot2"
)

BIOC_PACKAGES <- c(
  "MOFA2", "SummarizedExperiment", "edgeR", "limma", "clusterProfiler",
  "msigdbr", "GEOquery", "Biobase", "oncoPredict", "minfi", "TCGAbiolinks",
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"
)

ALL_PACKAGES <- c(CRAN_PACKAGES, BIOC_PACKAGES)

package_status <- function(pkgs = ALL_PACKAGES) {
  data.frame(
    package = pkgs,
    installed = vapply(pkgs, requireNamespace, logical(1), quietly = TRUE),
    version = vapply(pkgs, function(p)
      tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_),
      character(1)),
    row.names = NULL
  )
}

install_missing <- function(pkgs = ALL_PACKAGES) {
  status <- package_status(pkgs)
  missing <- status$package[!status$installed]
  if (!length(missing)) {
    message("All packages are installed.")
    return(invisible(TRUE))
  }
  message("Installing ", length(missing), " package(s): ", paste(missing, collapse = ", "))
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing, ask = FALSE, update = FALSE)
  invisible(TRUE)
}

is_run_as_script <- function(expected = "dependencies.R") {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
  length(file_arg) == 1 && basename(file_arg) == expected
}

if (is_run_as_script()) {
  args <- commandArgs(trailingOnly = TRUE)
  status <- package_status()
  print(status, row.names = FALSE)
  if (!"--check" %in% args && any(!status$installed)) install_missing()
}
