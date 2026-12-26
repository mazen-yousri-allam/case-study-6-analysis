# ===========================================================================
# R/utils.R - helpers shared by run_all.R and the step scripts
#
# Nothing here reads data. The functions cover the four things every step
# needs: find the repository root, log to console and file, create folders,
# and fail with a message that says what to do instead of what broke.
# ===========================================================================

.cs6 <- new.env(parent = emptyenv())
.cs6$log_file <- NULL
.cs6$started  <- NULL

# --- project root ----------------------------------------------------------
# The folder that holds config.R and run_all.R. CS6_ROOT wins when it is set;
# otherwise walk up from `start` until both files are found.
cs6_root <- function(start = getwd()) {
  fixed <- get0("CS6_ROOT", envir = parent.frame(), inherits = TRUE, ifnotfound = NULL)
  if (!is.null(fixed) && nzchar(fixed)) return(normalizePath(fixed, mustWork = TRUE))
  d <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(d, "config.R")) && file.exists(file.path(d, "run_all.R"))) return(d)
    parent <- dirname(d)
    if (identical(parent, d))
      stop("Could not find the repository root above ", start,
           ". Run from inside the repository, or set CS6_ROOT.", call. = FALSE)
    d <- parent
  }
}

# --- logging ---------------------------------------------------------------
cs6_log_open <- function(file) {
  .cs6$log_file <- file
  .cs6$started  <- Sys.time()
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  cat("", file = file)   # start clean
  invisible(file)
}

cs6_log <- function(level = c("INFO", "STEP", "DONE", "WARN", "ERROR"), ...) {
  level <- match.arg(level)
  msg <- paste0(..., collapse = "")
  line <- sprintf("%s  %-5s  %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), level, msg)
  cat(line, "\n", sep = "")
  if (!is.null(.cs6$log_file)) cat(line, "\n", sep = "", file = .cs6$log_file, append = TRUE)
  invisible(msg)
}

cs6_elapsed <- function() {
  if (is.null(.cs6$started)) return("")
  sprintf("%.1f min", as.numeric(difftime(Sys.time(), .cs6$started, units = "mins")))
}

# --- folders ---------------------------------------------------------------
cs6_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path, mustWork = TRUE)
}

cs6_paths <- function(root = cs6_root()) {
  list(
    root         = root,
    raw          = cs6_dir(file.path(root, get("DIR_RAW", ifnotfound = "raw"))),
    gdc          = file.path(root, get("DIR_GDC", ifnotfound = "raw/GDCdata")),
    processed    = cs6_dir(file.path(root, get("DIR_PROCESSED", ifnotfound = "processed"))),
    preprocessed = cs6_dir(file.path(root, get("DIR_PREPROCESSED", ifnotfound = "preprocessed"))),
    results      = cs6_dir(file.path(root, get("DIR_RESULTS", ifnotfound = "results"))),
    gdsc         = file.path(root, get("DIR_GDSC", ifnotfound = "gdsc")),
    metabric     = file.path(root, get("DIR_METABRIC", ifnotfound = "brca_metabric")),
    logs         = cs6_dir(file.path(root, get("DIR_LOGS", ifnotfound = "logs")))
  )
}

# --- guards ----------------------------------------------------------------
cs6_require <- function(pkgs, step = NULL) {
  ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
  if (all(ok)) return(invisible(TRUE))
  missing <- pkgs[!ok]
  stop(sprintf(paste0("%s missing R package(s): %s\n",
                      "Install them once with:  Rscript dependencies.R"),
               if (is.null(step)) "" else paste0(step, ":"),
               paste(missing, collapse = ", ")), call. = FALSE)
}

cs6_need_file <- function(path, hint = NULL) {
  if (file.exists(path)) return(invisible(path))
  stop(sprintf("%s is missing.%s", path, if (is.null(hint)) "" else paste0("\n", hint)),
       call. = FALSE)
}

# --- clinical column names -------------------------------------------------
# GDC clinical tables have changed column names between releases. Take the
# first name that exists instead of assuming one.
cs6_pick <- function(df, candidates, default = NA) {
  hit <- candidates[candidates %in% names(df)][1]
  if (is.na(hit)) return(rep(default, nrow(df)))
  df[[hit]]
}

# --- versions --------------------------------------------------------------
cs6_write_session_info <- function(file = file.path(cs6_root(), "sessionInfo.txt")) {
  lines <- c(
    paste("Written by run_all.R on", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Repository:", cs6_root()),
    "",
    capture.output(sessionInfo())
  )
  writeLines(lines, file)
  cs6_log("DONE", "session info written to ", basename(file))
  invisible(file)
}

cs6_renv_restore <- function(enabled = TRUE) {
  if (!isTRUE(enabled) || !requireNamespace("renv", quietly = TRUE)) return(invisible(FALSE))
  lock <- file.path(cs6_root(), "renv.lock")
  if (!file.exists(lock)) {
    cs6_log("INFO", "no renv.lock yet: this run will snapshot the library into one")
    return(invisible(FALSE))
  }
  cs6_log("STEP", "restoring the package library from renv.lock")
  tryCatch(renv::restore(project = cs6_root(), prompt = FALSE),
           error = function(e) cs6_log("WARN", "renv restore failed: ", conditionMessage(e)))
  invisible(TRUE)
}

cs6_renv_snapshot <- function(enabled = TRUE) {
  if (!isTRUE(enabled) || !requireNamespace("renv", quietly = TRUE)) return(invisible(FALSE))
  if (file.exists(file.path(cs6_root(), "renv.lock"))) return(invisible(TRUE))
  cs6_log("STEP", "pinning package versions into renv.lock")
  tryCatch(renv::snapshot(project = cs6_root(), prompt = FALSE),
           error = function(e) {
             cs6_log("WARN", "renv snapshot failed: ", conditionMessage(e))
             cs6_log("WARN", "run renv::init() once in the repository, then run again to pin the versions")
           })
  invisible(TRUE)
}
