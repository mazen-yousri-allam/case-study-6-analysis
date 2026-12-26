# #############################################################################
# 03_preprocess_multiomics.R
#
# Turns the matched tables from step 02 into the four matrices MOFA fits, and
# writes them in the shape the analysis expects: one element per view, one
# matrix per tumour type inside it, features in rows and patients in columns.
#
#   rna   log2 CPM after TMM, protein-coding, filterByExpr, most variable genes
#   meth  M-values, sex chromosomes dropped, most variable CpGs
#   cnv   gene-level copy number
#   mut   binary gene-by-patient mutation matrix
#
# Every layer is centred inside each tumour type, which removes the
# tumour-of-origin signal before the factors are fitted.
#
# Writes:
#   preprocessed/mofa_input.rds   list(view = list(tumour = matrix))
#   results/preprocessing_qc.csv  samples and features per view and tumour
# #############################################################################

if (!exists("cs6_log", mode = "function")) {
  if (!file.exists("R/utils.R")) stop("Run from the repository root, or use run_all.R.")
  source("R/utils.R"); source("config.R"); setwd(cs6_root())
}

cs6_require(c("SummarizedExperiment", "edgeR", "matrixStats"), "step 03")
p <- cs6_paths()
ids <- readRDS(cs6_need_file(file.path(p$processed, "matched_patient_ids.rds"),
                             "Run step 02 first."))
cs6_log("STEP", "03  building the MOFA input matrices")

# --- helpers ----------------------------------------------------------------
dedupe_rows <- function(m, names) {
  ok <- !is.na(names) & nzchar(names)
  m <- m[ok, , drop = FALSE]; names <- names[ok]
  m <- m[!duplicated(names), , drop = FALSE]
  rownames(m) <- names[!duplicated(names)]
  m
}

top_variable <- function(m, n) {
  v <- matrixStats::rowVars(m)
  keep <- !is.na(v) & v > 0
  m <- m[keep, , drop = FALSE]
  if (nrow(m) > n) m <- m[order(matrixStats::rowVars(m), decreasing = TRUE)[seq_len(n)], , drop = FALSE]
  m
}

centre_rows <- function(m) {
  if (!isTRUE(CENTRE_PER_TUMOUR)) return(m)
  sweep(m, 1, matrixStats::rowMeans2(m), "-")
}

# --- RNA --------------------------------------------------------------------
prep_rna <- function(cohort) {
  x <- readRDS(file.path(p$processed, sprintf("TCGA-%s_rna_matched.rds", cohort)))
  rd <- as.data.frame(SummarizedExperiment::rowData(x))
  if (isTRUE(RNA_CODING_ONLY) && "gene_type" %in% names(rd)) {
    x <- x[rd$gene_type == "protein_coding", ]
    rd <- as.data.frame(SummarizedExperiment::rowData(x))
  }
  counts <- SummarizedExperiment::assay(x, "unstranded")
  keep <- edgeR::filterByExpr(counts, min.count = RNA_MIN_COUNT,
                              min.total.count = RNA_MIN_TOTAL_COUNT)
  dge <- edgeR::calcNormFactors(edgeR::DGEList(counts[keep, , drop = FALSE]))
  m <- edgeR::cpm(dge, log = TRUE, prior.count = 1)
  genes <- if ("gene_name" %in% names(rd)) as.character(rd$gene_name) else rownames(m)
  m <- dedupe_rows(m, genes[keep])
  centre_rows(top_variable(m, RNA_TOP_GENES))
}

# --- methylation ------------------------------------------------------------
# Sex chromosomes are dropped when the 450K annotation is installed. Without
# it the step still runs and says so, rather than failing on a missing package.
sex_chromosome_probes <- function(cpgs) {
  if (!isTRUE(METH_DROP_SEX_CHROMOSOMES)) return(character(0))
  ok <- requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly = TRUE) &&
        requireNamespace("minfi", quietly = TRUE)
  if (!ok) {
    cs6_log("WARN", "  450K annotation not installed: sex chromosomes are not dropped")
    return(character(0))
  }
  anno <- tryCatch({
    suppressPackageStartupMessages(library(IlluminaHumanMethylation450kanno.ilmn12.hg19))
    minfi::getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  }, error = function(e) NULL)
  if (is.null(anno)) return(character(0))
  cpgs[as.character(anno$chr[match(cpgs, rownames(anno))]) %in% c("chrX", "chrY")]
}

prep_meth <- function(cohort) {
  x <- readRDS(file.path(p$processed, sprintf("TCGA-%s_meth_matched.rds", cohort)))
  beta <- SummarizedExperiment::assay(x, "Beta")
  beta <- pmin(pmax(beta, 1e-6), 1 - 1e-6)
  m <- log2(beta / (1 - beta))              # M-values
  drop <- sex_chromosome_probes(rownames(m))
  if (length(drop)) m <- m[!rownames(m) %in% drop, , drop = FALSE]
  m <- m[stats::complete.cases(m), , drop = FALSE]
  centre_rows(top_variable(m, METH_TOP_CPGS))
}

# --- copy number ------------------------------------------------------------
prep_cnv <- function(cohort) {
  x <- readRDS(file.path(p$processed, sprintf("TCGA-%s_cnv_matched.rds", cohort)))
  m <- SummarizedExperiment::assay(x, "copy_number")
  genes <- as.character(SummarizedExperiment::rowData(x)$gene_name)
  m <- dedupe_rows(m, genes)
  n_ok <- rowSums(!is.na(m))
  m <- m[n_ok >= CNV_MIN_PATIENTS, , drop = FALSE]
  centre_rows(m)
}

# --- mutations --------------------------------------------------------------
prep_mut <- function(cohort) {
  maf <- readRDS(file.path(p$processed, sprintf("TCGA-%s_mut_matched.rds", cohort)))
  maf <- maf[maf$Variant_Classification %in% MUT_KEEP_CLASSES, , drop = FALSE]
  maf <- maf[!is.na(maf$Hugo_Symbol) & nzchar(maf$Hugo_Symbol), , drop = FALSE]
  patients <- colnames(readRDS(file.path(p$processed, sprintf("TCGA-%s_rna_matched.rds", cohort))))
  genes <- sort(unique(maf$Hugo_Symbol))
  m <- matrix(0L, nrow = length(genes), ncol = length(patients),
              dimnames = list(genes, patients))
  hit <- cbind(match(maf$Hugo_Symbol, genes), match(maf$patient, patients))
  hit <- hit[stats::complete.cases(hit), , drop = FALSE]
  m[hit] <- 1L
  m <- m[rowSums(m) >= MUT_MIN_PATIENTS, , drop = FALSE]
  storage.mode(m) <- "double"
  m
}

# --- assemble ---------------------------------------------------------------
d <- list(rna = list(), meth = list(), cnv = list(), mut = list())
qc <- list()

for (cohort in names(ids)) {
  tumor <- sub("^TCGA-", "", cohort)
  cs6_log("INFO", tumor)
  parts <- list(rna = prep_rna(tumor), meth = prep_meth(tumor),
                cnv = prep_cnv(tumor), mut = prep_mut(tumor))
  for (v in names(parts)) {
    m <- parts[[v]]
    if (!is.null(m) && nrow(m) && ncol(m)) {
      d[[v]][[tumor]] <- m
      qc[[length(qc) + 1]] <- data.frame(view = v, tumor = tumor,
                                         samples = ncol(m), features = nrow(m))
      cs6_log("INFO", sprintf("  %-4s %-4s %5d features x %4d patients", v, tumor, nrow(m), ncol(m)))
    } else {
      cs6_log("WARN", sprintf("  %-4s %-4s is empty and will be left out", v, tumor))
    }
  }
}

# a view with no tumour at all cannot be fitted
empty <- names(d)[vapply(d, length, integer(1)) == 0]
if (length(empty)) {
  cs6_log("WARN", "dropping empty view(s): ", paste(empty, collapse = ", "))
  d <- d[!names(d) %in% empty]
}
extra <- setdiff(names(d), MOFA_VIEWS)
if (length(extra)) {
  cs6_log("WARN", "view(s) not in MOFA_VIEWS will not be fitted: ", paste(extra, collapse = ", "))
  d <- d[names(d) %in% MOFA_VIEWS]
}

saveRDS(d, file.path(p$preprocessed, "mofa_input.rds"))
qc <- if (length(qc)) do.call(rbind, qc) else data.frame(view = character(0),
                                                       tumor = character(0),
                                                       samples = integer(0),
                                                       features = integer(0))
utils::write.csv(qc, file.path(p$results, "preprocessing_qc.csv"), row.names = FALSE)
cs6_log("DONE", "  mofa_input.rds written: views ", paste(names(d), collapse = ", "))
print(qc)
