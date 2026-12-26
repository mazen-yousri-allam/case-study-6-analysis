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
# The OSF project publishes one archive rather than the individual files, so the
# script asks the OSF API what is there. Individual rds files are downloaded
# directly when the project ever publishes them; an archive is opened and only
# the two GDSC2 files oncoPredict trains on are kept.
gdsc_done <- function(dir) {
  files <- list.files(dir, pattern = "GDSC2_(Expr|Res).*\\.rds$", recursive = TRUE, full.names = TRUE)
  any(grepl("GDSC2_Expr", files)) && any(grepl("GDSC2_Res", files))
}

osf_files <- function(node = "c6tfx") {
  url <- sprintf("https://api.osf.io/v2/nodes/%s/files/osfstorage/?page[size]=100", node)
  out <- list()
  while (!is.null(url)) {
    js <- jsonlite::fromJSON(url, simplifyVector = FALSE)
    for (it in js$data) out[[length(out) + 1]] <- list(name = it$attributes$name,
                                                       url = it$links$download)
    url <- js$links$next
  }
  out
}

fetch_gdsc <- function() {
  dir.create(p$gdsc, showWarnings = FALSE, recursive = TRUE)
  if (gdsc_done(p$gdsc) && !FORCE_DOWNLOAD) {
    cs6_log("INFO", "  GDSC2: already present in ", DIR_GDSC)
    return(invisible(TRUE))
  }
  cs6_require("jsonlite", "GDSC2 download")
  listing <- tryCatch(osf_files(), error = function(e) e)
  if (inherits(listing, "error")) {
    cs6_log("WARN", "  GDSC2: could not read the OSF project (", conditionMessage(listing), ")")
    cs6_log("WARN", "  fetch GDSC2 by hand from https://osf.io/c6tfx/ into ", DIR_GDSC)
    return(invisible(FALSE))
  }

  wanted <- Filter(function(x) grepl("^GDSC2_(Expr|Res).*\\.rds$", x$name), listing)
  if (length(wanted)) {
    for (f in wanted) {
      dest <- file.path(p$gdsc, f$name)
      if (file.exists(dest) && !FORCE_DOWNLOAD) next
      utils::download.file(f$url, dest, mode = "wb", quiet = TRUE)
      cs6_log("DONE", "  GDSC2: ", f$name)
    }
    return(invisible(TRUE))
  }

  archive <- Filter(function(x) grepl("\\.zip$", x$name, ignore.case = TRUE), listing)
  if (!length(archive)) {
    cs6_log("WARN", "  GDSC2: the OSF project lists no rds files and no archive")
    return(invisible(FALSE))
  }
  tmp <- tempfile(fileext = ".zip")
  cs6_log("INFO", "  GDSC2: downloading ", archive[[1]]$name, ", then extracting the two training files")
  utils::download.file(archive[[1]]$url, tmp, mode = "wb", quiet = TRUE)
  members <- utils::unzip(tmp, list = TRUE)$Name
  keep <- grep("GDSC2_(Expr|Res).*\\.rds$", members, value = TRUE)
  if (!length(keep)) {
    cs6_log("WARN", "  GDSC2: ", archive[[1]]$name, " holds no GDSC2 rds files")
    unlink(tmp)
    return(invisible(FALSE))
  }
  utils::unzip(tmp, files = keep, exdir = p$gdsc, junkpaths = TRUE)
  unlink(tmp)
  for (k in keep) cs6_log("DONE", "  GDSC2: ", basename(k))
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
