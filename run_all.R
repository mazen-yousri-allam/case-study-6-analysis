#!/usr/bin/env Rscript
# ===========================================================================
# run_all.R - the one entry point
#
#   Rscript run_all.R                 everything, from raw download to results
#   Rscript run_all.R --from 03       start at step 03
#   Rscript run_all.R --only 05       run one step
#   Rscript run_all.R --no-analysis   preprocessing and the model only
#   Rscript run_all.R --refit         refit MOFA even if the model exists
#
# Steps
#   01  download raw TCGA from the GDC             preprocessing/01_download_tcga.R
#   02  match patients across layers               preprocessing/02_match_patients.R
#   03  build the MOFA input matrices              preprocessing/03_preprocess_multiomics.R
#   04  fit MOFA, screen factors against survival  preprocessing/04_fit_mofa.R
#   05  the analysis itself                        analysis/signature_scoring_and_drug_response.R
#
# The GDSC2 and METABRIC downloads the analysis needs are fetched by
# scripts/fetch_public_data.R, which step 01 calls.
#
# Everything runs inside main(), so the analysis script's clean_session(),
# which empties the global environment, cannot delete the pipeline's own
# settings halfway through.
# ===========================================================================

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  arg_value <- function(name) {
    i <- match(name, args)
    if (is.na(i) || i == length(args)) return(NULL)
    args[i + 1]
  }
  has_flag <- function(name) name %in% args

  if (!file.exists("R/utils.R") || !file.exists("config.R"))
    stop("Run run_all.R from the repository root, or use Rscript path/to/run_all.R.", call. = FALSE)

  source("R/utils.R", local = TRUE)
  source("config.R", local = TRUE)

  root <- cs6_root()
  setwd(root)
  paths <- cs6_paths(root)

  stamp <- format(Sys.time(), "%Y%m%d-%H%M%S")
  cs6_log_open(file.path(paths$logs, paste0("run_", stamp, ".log")))
  cs6_log("STEP", "case study 6 pipeline, root ", root)
  cs6_log("INFO", "R ", getRversion(), " on ", R.version$platform, ", seed ", SEED)

  steps <- list(
    "01" = "preprocessing/01_download_tcga.R",
    "02" = "preprocessing/02_match_patients.R",
    "03" = "preprocessing/03_preprocess_multiomics.R",
    "04" = "preprocessing/04_fit_mofa.R",
    "05" = "analysis/signature_scoring_and_drug_response.R"
  )

  run <- names(steps)
  only <- arg_value("--only")
  from <- arg_value("--from")
  if (!is.null(only)) {
    if (!only %in% run) stop("--only takes one of: ", paste(run, collapse = ", "), call. = FALSE)
    run <- only
  } else if (!is.null(from)) {
    if (!from %in% run) stop("--from takes one of: ", paste(run, collapse = ", "), call. = FALSE)
    run <- run[match(from, run):length(run)]
  }
  if (has_flag("--no-analysis") || !isTRUE(RUN_ANALYSIS)) {
    run <- setdiff(run, "05")
    if (!has_flag("--no-analysis"))
      cs6_log("INFO", "step 05 switched off by RUN_ANALYSIS in config.R")
  }
  if (has_flag("--refit")) REFIT_MOFA <- TRUE

  source("dependencies.R", local = TRUE)
  status <- package_status()
  if (any(!status$installed)) {
    if (isTRUE(AUTO_INSTALL_PACKAGES)) {
      install_missing(status$package[!status$installed])
    } else {
      stop("Missing packages: ", paste(status$package[!status$installed], collapse = ", "),
           "\nInstall them once with:  Rscript dependencies.R", call. = FALSE)
    }
  }
  cs6_log("DONE", "all required packages present")

  cs6_renv_restore(USE_RENV)
  cs6_write_session_info()

  failed <- character(0)
  for (s in run) {
    cs6_log("STEP", sprintf("step %s  %s", s, steps[[s]]))
    started <- Sys.time()
    ok <- tryCatch({
      source(steps[[s]], local = new.env(parent = environment()))
      TRUE
    }, error = function(e) {
      cs6_log("ERROR", sprintf("step %s failed: %s", s, conditionMessage(e)))
      FALSE
    })
    if (!ok) { failed <- c(failed, s); break }
    cs6_log("DONE", sprintf("step %s finished in %.1f min", s,
                            as.numeric(difftime(Sys.time(), started, units = "mins"))))
  }

  cs6_write_session_info()
  cs6_renv_snapshot(USE_RENV)
  cs6_log("STEP", "finished in ", cs6_elapsed(),
          if (length(failed)) paste0(" with failures: ", paste(failed, collapse = ", ")) else "")

  if (length(failed))
    stop("Steps failed: ", paste(failed, collapse = ", "),
         "\nThe log is ", .cs6$log_file, call. = FALSE)
  invisible(TRUE)
}

main()
