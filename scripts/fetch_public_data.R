# #############################################################################
# scripts/fetch_public_data.R
#
# Downloads the two public datasets the analysis reads from disk:
#
#   gdsc/GDSC2_Expr*.rds, gdsc/GDSC2_Res*.rds   oncoPredict training data, OSF
#   brca_metabric/data_mrna_illumina_microarray.txt,
#   brca_metabric/data_clinical_patient.txt     METABRIC, cBioPortal data hub
#
# GSE25055 is not here: GEOquery fetches it at run time inside the analysis.
# METABRIC is optional. Without it the analysis skips the external breast
# validation and prints a message, so DOWNLOAD_METABRIC = FALSE is a valid run.
# #############################################################################

if (!exists("cs6_log", mode = "function")) {
  if (!file.exists("R/utils.R")) stop("Run from the repository root, or use run_all.R.")
  source("R/utils.R"); source("config.R"); setwd(cs6_root())
}

p <- cs6_paths()
cs6_log("STEP", "public data: GDSC2 and METABRIC")

# --- GDSC2 (oncoPredict training data) --------------------------------------
# The OSF project lists its files through an API, so the script asks for the
# file names instead of hard-coding links that change when the project is
# reorganised.
gdsc_done <- function(dir) {
  files <- list.files(dir, pattern = "GDSC2_(Expr|Res).*\\.rds$", recursive = TRUE, full.names = TRUE)
  any(grepl("GDSC2_Expr", files)) && any(grepl("GDSC2_Res", files))
}

fetch_gdsc <- function() {
  dir.create(p$gdsc, showWarnings = FALSE, recursive = TRUE)
  if (gdsc_done(p$gdsc) && !FORCE_DOWNLOAD) {
    cs6_log("INFO", "  GDSC2: already present in ", DIR_GDSC)
    return(invisible(TRUE))
  }
  cs6_require("jsonlite", "GDSC2 download")
  listing <- tryCatch({
    url <- "https://api.osf.io/v2/nodes/c6tfx/files/osfstorage/?page[size]=100"
    out <- list()
    while (!is.null(url)) {
      js <- jsonlite::fromJSON(url, simplifyVector = FALSE)
      for (it in js$data) out[[length(out) + 1]] <- list(name = it$attributes$name,
                                                         url = it$links$download)
      url <- js$links$next
    }
    out
  }, error = function(e) e)
  if (inherits(listing, "error")) {
    cs6_log("WARN", "  GDSC2: could not list the OSF project (", conditionMessage(listing), ")")
    cs6_log("WARN", "  download GDSC2_Expr*.rds and GDSC2_Res*.rds by hand from https://osf.io/c6tfx/ into ", DIR_GDSC)
    return(invisible(FALSE))
  }
  wanted <- Filter(function(x) grepl("^GDSC2_(Expr|Res).*\\.rds$", x$name), listing)
  if (!length(wanted)) {
    cs6_log("WARN", "  GDSC2: no GDSC2_Expr/GDSC2_Res files listed at https://osf.io/c6tfx/")
    return(invisible(FALSE))
  }
  for (f in wanted) {
    dest <- file.path(p$gdsc, f$name)
    if (file.exists(dest) && !FORCE_DOWNLOAD) next
    utils::download.file(f$url, dest, mode = "wb", quiet = TRUE)
    cs6_log("DONE", "  GDSC2: ", f$name)
  }
  invisible(TRUE)
}

# --- METABRIC ---------------------------------------------------------------
fetch_metabric <- function() {
  dir.create(p$metabric, showWarnings = FALSE, recursive = TRUE)
  need <- c("data_mrna_illumina_microarray.txt", "data_clinical_patient.txt")
  if (all(file.exists(file.path(p$metabric, need))) && !FORCE_DOWNLOAD) {
    cs6_log("INFO", "  METABRIC: already present in ", DIR_METABRIC)
    return(invisible(TRUE))
  }
  tar_url <- "https://cbioportal-datahub.s3.amazonaws.com/brca_metabric.tar.gz"
  tmp_tar <- tempfile(fileext = ".tar.gz")
  ok <- tryCatch({
    utils::download.file(tar_url, tmp_tar, mode = "wb", quiet = TRUE)
    TRUE
  }, error = function(e) {
    cs6_log("WARN", "  METABRIC: download failed (", conditionMessage(e), ")")
    FALSE
  })
  if (!ok) return(invisible(FALSE))
  members <- utils::untar(tmp_tar, list = TRUE)
  for (f in need) {
    hit <- members[basename(members) == f]
    if (!length(hit)) {
      cs6_log("WARN", "  METABRIC: ", f, " is not in the archive")
      next
    }
    exdir <- tempfile()
    dir.create(exdir)
    utils::untar(tmp_tar, files = hit[1], exdir = exdir)
    file.copy(file.path(exdir, hit[1]), file.path(p$metabric, f), overwrite = TRUE)
    unlink(exdir, recursive = TRUE)
    cs6_log("DONE", "  METABRIC: ", f)
  }
  unlink(tmp_tar)
  invisible(TRUE)
}

if (isTRUE(DOWNLOAD_GDSC)) {
  fetch_gdsc()
} else {
  cs6_log("INFO", "  GDSC2 download switched off in config.R")
}
if (isTRUE(DOWNLOAD_METABRIC)) {
  fetch_metabric()
} else {
  cs6_log("INFO", "  METABRIC download switched off in config.R")
}
