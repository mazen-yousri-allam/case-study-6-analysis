# #############################################################################
# 02_match_patients.R
#
# Takes the raw objects from step 01, keeps primary tumour samples, matches
# patients across the four molecular layers, and writes one table per layer
# that the rest of the pipeline reads.
#
# Writes, per cohort T:
#   processed/TCGA-T_rna_matched.rds    SummarizedExperiment, assay "unstranded"
#   processed/TCGA-T_meth_matched.rds   SummarizedExperiment, assay "Beta"
#   processed/TCGA-T_cnv_matched.rds    SummarizedExperiment, assay "copy_number"
#   processed/TCGA-T_mut_matched.rds    MAF table, matched patients only
#   processed/TCGA-T_clinical.rds       submitter_id, age_at_diagnosis, stage, vital status
# and once:
#   processed/matched_patient_ids.rds   named list, one character vector per cohort
#   preprocessed/meta.rds               patient, tumor, os_time, os_event, ...
#
# Every object is keyed by the 12-character patient barcode, so any two of them
# can be joined on the columns without further work.
# #############################################################################

if (!exists("cs6_log", mode = "function")) {
  if (!file.exists("R/utils.R")) stop("Run from the repository root, or use run_all.R.")
  source("R/utils.R"); source("config.R"); setwd(cs6_root())
}

cs6_require(c("SummarizedExperiment", "S4Vectors"), "step 02")
p <- cs6_paths()
cs6_log("STEP", "02  matching patients across layers")

PRIMARY_SAMPLE_TYPES <- c("01", "03", "06")   # solid tumour, blood cancer, metastatic

# One sample per patient: the first primary-tumour aliquot, in barcode order.
pick_primary <- function(barcodes) {
  st <- substr(barcodes, 14, 15)
  keep <- st %in% PRIMARY_SAMPLE_TYPES
  if (!any(keep)) keep <- rep(TRUE, length(barcodes))   # unexpected barcodes: keep all
  d <- data.frame(barcode = barcodes[keep], patient = substr(barcodes[keep], 1, 12),
                  type = st[keep], stringsAsFactors = FALSE)
  d <- d[order(d$patient, d$type, d$barcode), ]
  d[!duplicated(d$patient), ]
}

cnv_matrix <- function(obj) {
  if (methods::is(obj, "SummarizedExperiment")) {
    nms <- SummarizedExperiment::assayNames(obj)
    a <- if ("copy_number" %in% nms) "copy_number" else nms[1]
    return(SummarizedExperiment::assay(obj, a))
  }
  m <- as.matrix(obj)
  storage.mode(m) <- "numeric"
  m
}

cnv_gene_names <- function(obj) {
  if (methods::is(obj, "SummarizedExperiment")) {
    rd <- as.data.frame(SummarizedExperiment::rowData(obj))
    if ("gene_name" %in% names(rd)) return(as.character(rd$gene_name))
    if ("gene_id" %in% names(rd)) return(as.character(rd$gene_id))
    return(rownames(obj))
  }
  if (!is.null(obj$gene_name)) as.character(obj$gene_name) else rownames(as.matrix(obj))
}

# --- clinical ---------------------------------------------------------------
build_clinical <- function(clin, patients) {
  clin <- as.data.frame(clin)
  id <- as.character(cs6_pick(clin, c("submitter_id", "bcr_patient_barcode", "case_id")))
  age_days <- suppressWarnings(as.numeric(cs6_pick(clin, c("age_at_diagnosis", "days_to_birth"))))
  age_days <- ifelse(is.na(age_days), NA_real_, abs(age_days))
  age_years <- suppressWarnings(as.numeric(cs6_pick(clin, c("age_at_index"))))
  age_days <- ifelse(is.na(age_days), age_years * 365.25, age_days)
  out <- data.frame(
    submitter_id         = id,
    age_at_diagnosis     = age_days,
    ajcc_pathologic_stage = as.character(cs6_pick(clin, c("ajcc_pathologic_stage",
                                                          "ajcc_pathologic_tumor_stage",
                                                          "tumor_stage"))),
    vital_status         = as.character(cs6_pick(clin, c("vital_status"))),
    days_to_death        = suppressWarnings(as.numeric(cs6_pick(clin, c("days_to_death")))),
    days_to_last_follow_up = suppressWarnings(as.numeric(cs6_pick(clin, c("days_to_last_follow_up",
                                                                          "days_to_last_followup")))),
    gender               = as.character(cs6_pick(clin, c("gender"))),
    stringsAsFactors = FALSE
  )
  out <- out[!duplicated(out$submitter_id), ]
  out[match(patients, out$submitter_id), ]
}

# --- one cohort -------------------------------------------------------------
matched_ids <- list()
meta_parts  <- list()

for (cohort in COHORTS) {
  project <- paste0("TCGA-", cohort)
  cs6_log("INFO", project)
  raw <- function(layer) file.path(p$raw, sprintf("%s_%s.rds", project, layer))

  layers <- c("rna", "meth", "cnv", "mut")
  have <- layers[file.exists(vapply(layers, raw, character(1)))]
  if (length(have) < length(layers)) {
    cs6_log("WARN", "  missing layer(s): ", paste(setdiff(layers, have), collapse = ", "))
    if (!all(c("rna", "meth", "cnv", "mut") %in% have)) {
      cs6_log("WARN", "  skipping ", project, ": the four-view model needs all four layers")
      next
    }
  }

  # RNA
  rna <- readRDS(raw("rna"))
  pick <- pick_primary(colnames(rna))
  rna <- rna[, pick$barcode]
  colnames(rna) <- pick$patient

  # methylation
  meth <- readRDS(raw("meth"))
  pm <- pick_primary(colnames(meth))
  meth <- meth[, pm$barcode]
  colnames(meth) <- pm$patient

  # copy number
  cnv_raw <- readRDS(raw("cnv"))
  cnv_all <- cnv_matrix(cnv_raw)
  cnv_genes <- cnv_gene_names(cnv_raw)
  pc <- pick_primary(colnames(cnv_all))
  cnv_m <- cnv_all[, pc$barcode, drop = FALSE]
  colnames(cnv_m) <- pc$patient
  cnv <- SummarizedExperiment::SummarizedExperiment(
    assays  = list(copy_number = cnv_m),
    rowData = S4Vectors::DataFrame(gene_id = rownames(cnv_m), gene_name = cnv_genes))

  # mutations
  maf <- as.data.frame(readRDS(raw("mut")))
  maf$Tumor_Sample_Barcode <- as.character(maf$Tumor_Sample_Barcode)
  maf$patient <- substr(maf$Tumor_Sample_Barcode, 1, 12)
  maf <- maf[substr(maf$Tumor_Sample_Barcode, 14, 15) %in% PRIMARY_SAMPLE_TYPES, , drop = FALSE]

  # matched patients across the four layers
  ids <- Reduce(intersect, list(colnames(rna), colnames(meth), colnames(cnv_m), unique(maf$patient)))
  ids <- sort(ids)
  if (!length(ids)) {
    cs6_log("WARN", "  skipping ", project, ": the four layers share no patients")
    next
  }
  cs6_log("INFO", sprintf("  %s: %d patients (%d RNA, %d methylation, %d CNV, %d mutation)",
                          project, length(ids), ncol(rna), ncol(meth), ncol(cnv_m),
                          length(unique(maf$patient))))

  rna  <- rna[, ids]; meth <- meth[, ids]; cnv <- cnv[, ids]
  maf  <- maf[maf$patient %in% ids, , drop = FALSE]

  saveRDS(rna,  file.path(p$processed, sprintf("%s_rna_matched.rds", project)))
  saveRDS(meth, file.path(p$processed, sprintf("%s_meth_matched.rds", project)))
  saveRDS(cnv,  file.path(p$processed, sprintf("%s_cnv_matched.rds", project)))
  saveRDS(maf,  file.path(p$processed, sprintf("%s_mut_matched.rds", project)))

  # clinical, cut to the matched patients and to the columns the analysis reads
  clin_file <- raw("clin")
  if (file.exists(clin_file)) {
    clin <- build_clinical(readRDS(clin_file), ids)
  } else {
    cs6_log("WARN", "  ", project, ": no clinical file, survival will be missing")
    clin <- data.frame(submitter_id = ids, age_at_diagnosis = NA_real_,
                       ajcc_pathologic_stage = NA_character_, vital_status = NA_character_,
                       days_to_death = NA_real_, days_to_last_follow_up = NA_real_,
                       gender = NA_character_, stringsAsFactors = FALSE)
  }
  saveRDS(clin, file.path(p$processed, sprintf("%s_clinical.rds", project)))

  os_time  <- ifelse(clin$vital_status == "Dead", clin$days_to_death, clin$days_to_last_follow_up)
  os_event <- as.integer(clin$vital_status == "Dead")
  meta_parts[[cohort]] <- data.frame(
    patient = ids, tumor = cohort,
    os_time = as.numeric(os_time), os_event = as.integer(os_event),
    age_at_index = round(clin$age_at_diagnosis / 365.25, 2),
    gender = clin$gender, stage = clin$ajcc_pathologic_stage,
    stringsAsFactors = FALSE)
  matched_ids[[project]] <- ids
}

if (!length(matched_ids)) stop("No cohort had all four layers matched. See the warnings above.", call. = FALSE)

meta <- do.call(rbind, meta_parts)
rownames(meta) <- NULL
saveRDS(matched_ids, file.path(p$processed, "matched_patient_ids.rds"))
saveRDS(meta, file.path(p$preprocessed, "meta.rds"))

cs6_log("DONE", sprintf("  %d patients across %d cohort(s); meta.rds and matched_patient_ids.rds written",
                        nrow(meta), length(matched_ids)))
print(table(meta$tumor))
print(table(meta$tumor, meta$os_event, useNA = "ifany"))
