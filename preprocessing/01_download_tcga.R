# #############################################################################
# 01_download_tcga.R
#
# Downloads the raw TCGA data for every cohort in COHORTS and caches it under
# raw/. A file that already exists is kept, so a second run costs nothing.
#
# Writes, per cohort T in BRCA, LUAD, COAD:
#   raw/TCGA-T_rna.rds    SummarizedExperiment, STAR - Counts
#   raw/TCGA-T_meth.rds   SummarizedExperiment, Illumina 450K beta values
#   raw/TCGA-T_cnv.rds    gene-level copy number (SummarizedExperiment or table)
#   raw/TCGA-T_mut.rds    masked somatic mutations, MAF table
#   raw/TCGA-T_clin.rds   clinical table from the GDC API
#
# Then hands over to scripts/fetch_public_data.R for GDSC2 and METABRIC.
# #############################################################################

if (!exists("cs6_log", mode = "function")) {
  if (!file.exists("R/utils.R")) stop("Run from the repository root, or use run_all.R.")
  source("R/utils.R"); source("config.R"); setwd(cs6_root())
}

cs6_require(c("TCGAbiolinks", "SummarizedExperiment"), "step 01")
p <- cs6_paths()
dir.create(p$gdc, showWarnings = FALSE, recursive = TRUE)
cs6_log("STEP", "01  TCGA download: ", paste(COHORTS, collapse = ", "))

# GDCquery rejects combinations of arguments it does not recognise, and the
# accepted combinations differ between TCGAbiolinks releases. Each layer
# therefore lists the variants to try, in order, and the first one the API
# accepts is used. A variant that fails is logged, not fatal: the step reports
# at the end which layers are still missing.
gdc_fetch <- function(project, variants, label) {
  out <- file.path(p$raw, sprintf("%s_%s.rds", project, label))
  if (file.exists(out) && !FORCE_DOWNLOAD) {
    cs6_log("INFO", sprintf("  %s %s: cached", project, label))
    return(invisible(out))
  }
  for (i in seq_along(variants)) {
    q <- tryCatch(
      do.call(TCGAbiolinks::GDCquery, c(list(project = project), variants[[i]])),
      error = function(e) e)
    if (inherits(q, "error")) {
      cs6_log("WARN", sprintf("  %s %s: query variant %d rejected (%s)",
                              project, label, i, conditionMessage(q)))
      next
    }
    done <- tryCatch({
      TCGAbiolinks::GDCdownload(q, directory = p$gdc)
      obj <- TCGAbiolinks::GDCprepare(q, directory = p$gdc)
      saveRDS(obj, out)
      TRUE
    }, error = function(e) {
      cs6_log("WARN", sprintf("  %s %s: download or prepare failed (%s)",
                              project, label, conditionMessage(e)))
      FALSE
    })
    if (done) {
      cs6_log("DONE", sprintf("  %s %s -> %s", project, label, basename(out)))
      return(invisible(out))
    }
  }
  cs6_log("WARN", sprintf("  %s %s: no variant worked, file stays missing", project, label))
  invisible(NULL)
}

gdc_clinical <- function(project) {
  out <- file.path(p$raw, sprintf("%s_clin.rds", project))
  if (file.exists(out) && !FORCE_DOWNLOAD) {
    cs6_log("INFO", sprintf("  %s clinical: cached", project))
    return(invisible(out))
  }
  clin <- tryCatch(TCGAbiolinks::GDCquery_clinic(project = project, type = "clinical"),
                   error = function(e) e)
  if (inherits(clin, "error")) {
    cs6_log("WARN", sprintf("  %s clinical: %s", project, conditionMessage(clin)))
    return(invisible(NULL))
  }
  saveRDS(clin, out)
  cs6_log("DONE", sprintf("  %s clinical -> %s", project, basename(out)))
  invisible(out)
}

for (cohort in COHORTS) {
  project <- paste0("TCGA-", cohort)
  cs6_log("INFO", project)

  gdc_fetch(project, list(
    list(data.category = "Transcriptome Profiling",
         data.type      = "Gene Expression Quantification",
         workflow.type  = "STAR - Counts")), "rna")

  gdc_fetch(project, list(
    list(data.category = "DNA Methylation",
         data.type      = "Methylation Beta Value",
         platform       = "Illumina Human Methylation 450")), "meth")

  gdc_fetch(project, list(
    list(data.category = "Copy Number Variation",
         data.type      = "Gene Level Copy Number",
         workflow.type  = GDC_CNV_WORKFLOW),
    list(data.category = "Copy Number Variation",
         data.type      = "Gene Level Copy Number"),
    list(data.category = "Copy Number Variation",
         data.type      = "Masked Copy Number Segment")), "cnv")

  gdc_fetch(project, list(
    list(data.category = "Simple Nucleotide Variation",
         data.type      = "Masked Somatic Mutation",
         workflow.type  = GDC_MUTATION_WORKFLOW)), "mut")

  gdc_clinical(project)
}

# --- public data the analysis downloads itself ------------------------------
source(file.path("scripts", "fetch_public_data.R"), local = TRUE)

# --- what is still missing --------------------------------------------------
expected <- unlist(lapply(COHORTS, function(t) {
  project <- paste0("TCGA-", t)
  file.path(p$raw, sprintf("%s_%s.rds", project, c("rna", "meth", "cnv", "mut", "clin")))
}))
missing <- expected[!file.exists(expected)]
if (length(missing)) {
  cs6_log("WARN", "still missing: ", paste(basename(missing), collapse = ", "))
  cs6_log("WARN", "step 02 uses whatever layers exist, and will say which cohort it had to skip")
} else {
  cs6_log("DONE", "every raw file is in place")
}
