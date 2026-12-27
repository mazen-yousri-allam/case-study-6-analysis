# Working directory: the repository root. run_all.R sets it before sourcing
# this file; when the file is run on its own, the root is found by walking up
# from the current directory, so there is no folder dialog and no manual step.
cs6_root_dir <- get0("CS6_ROOT", ifnotfound = "")
if (is.null(cs6_root_dir) || !nzchar(cs6_root_dir)) {
  cs6_root_dir <- normalizePath(getwd())
  while (!(file.exists(file.path(cs6_root_dir, "config.R")) &&
           dir.exists(file.path(cs6_root_dir, "analysis")))) {
    if (identical(dirname(cs6_root_dir), cs6_root_dir))
      stop("Could not find the repository root: run this from inside the repository, or set CS6_ROOT.")
    cs6_root_dir <- dirname(cs6_root_dir)
  }
}
setwd(cs6_root_dir)

DRUG_SOURCE    <- "oncopredict"
RNA_MIN_SHARE  <- 70  
RESPONSE_GSE   <- "GSE25055"
RESPONSE_DRUGS <- "Paclitaxel|Docetaxel|Doxorubicin|Fluorouracil"   

score_sig <- function(m, s) {
  rownames(m) <- sub("_rna$", "", rownames(m))
  s <- s[s$gene %in% rownames(m), ]
  colMeans(t(scale(t(m[s$gene, ]))) * sign(s$value), na.rm = TRUE)
}

geo_genes <- function(g, gene_col) {
  m     <- Biobase::exprs(g)
  genes <- sub(" ///.*", "", Biobase::fData(g)[[gene_col]])
  o     <- order(rowMeans(m), decreasing = TRUE)
  ok    <- !duplicated(genes[o]) & genes[o] != ""
  m     <- m[o, ][ok, ]
  rownames(m) <- genes[o][ok]
  m
}

gdsc_train <- function() {
  expr_file <- list.files(".", pattern = "GDSC2_Expr.*\\.rds$", recursive = TRUE, full.names = TRUE)[1]
  stopifnot("GDSC2_Expr file not found: check the gdsc folder, or run run_oncopredict.R first" = !is.na(expr_file))
  res_file  <- list.files(dirname(expr_file), pattern = "GDSC2_Res.*\\.rds$", full.names = TRUE)[1]
  stopifnot("GDSC2_Res file not found next to GDSC2_Expr" = !is.na(res_file))
  list(expr = readRDS(expr_file), res = exp(readRDS(res_file)))
}

predict_drugs <- function(test_expr, train)
  oncoPredict::calcPhenotype(trainingExprData = train$expr, trainingPtype = train$res,
                             testExprData = test_expr, batchCorrect = "eb",
                             powerTransformPhenotype = TRUE, removeLowVaryingGenes = 0.2,
                             removeLowVaringGenesFrom = "rawData", minNumSamples = 10,
                             printOutput = TRUE)

rna_factors <- function(model, min_share = RNA_MIN_SHARE) {
  r2    <- MOFA2::get_variance_explained(model)$r2_per_factor
  share <- sapply(r2, function(m) { m <- pmax(m, 0); 100 * m[, "rna"] / rowSums(m) })
  rownames(share)[apply(share, 1, min) >= min_share]
}

keep_settings <- c("DRUG_SOURCE", "RNA_MIN_SHARE", "RESPONSE_GSE", "RESPONSE_DRUGS", "score_sig", "geo_genes",
                   "gdsc_train", "predict_drugs", "rna_factors", "keep_settings", "clean_session")
# Note on scope: clean_session() empties the global environment. Under
# run_all.R every step is sourced into its own environment, so this frees
# nothing there and is not a leak. It matters when the file is run from the
# top in an interactive session, where the parts share the global environment.
clean_session <- function() {
  rm(list = setdiff(ls(envir = globalenv()), keep_settings), envir = globalenv())
  gc()
}


# #############################################################################
# PART 1: candidate genes from the MOFA factors
# #############################################################################
suppressPackageStartupMessages({
  library(MOFA2); library(survival); library(SummarizedExperiment); library(dplyr)
})

N_TOP    <- 50
MAX_ZERO <- 0.2
FDR_CUT  <- 0.05
tumors   <- c("BRCA", "LUAD", "COAD")
dir.create("results", showWarnings = FALSE)

model <- load_model("results/mofa_model.hdf5")
final <- readRDS("preprocessed/mofa_input.rds")
meta  <- readRDS("preprocessed/meta.rds")

factor_cox  <- read.csv("results/factor_survival_cox.csv")
use_factors <- intersect(factor_cox$factor[factor_cox$FDR < FDR_CUT], rna_factors(model))
cat("Factors used for candidate genes:", use_factors, "\n")

w <- get_weights(model, views = "rna", factors = use_factors, as.data.frame = TRUE) %>%
  mutate(gene = gsub("^rna_|_rna$", "", feature), factor = as.character(factor)) %>%
  group_by(factor) %>% slice_max(abs(value), n = N_TOP, with_ties = FALSE) %>% ungroup() %>%
  transmute(gene, factor, weight = round(value, 3),
            direction = ifelse(value > 0, "higher in high-factor patients", "lower in high-factor patients"))

expr <- do.call(cbind, final$rna)
rownames(expr) <- gsub("^rna_|_rna$", "", rownames(expr))
clin <- meta[match(colnames(expr), meta$patient), ]

cox_gene <- function(g) {
  d  <- cbind(clin, x = as.numeric(expr[g, ]))
  d  <- d[!is.na(d$os_time) & d$os_time > 0, ]
  cf <- summary(coxph(Surv(os_time, os_event) ~ x + strata(tumor), data = d))$coefficients
  data.frame(gene = g, HR = round(cf[1, "exp(coef)"], 3), p = cf[1, "Pr(>|z|)"])
}
cox_tab <- bind_rows(lapply(unique(w$gene), cox_gene)) %>% mutate(FDR = p.adjust(p, "BH"))

zero_one <- function(t) {
  x    <- readRDS(paste0("processed/TCGA-", t, "_rna_matched.rds"))
  keep <- rowData(x)$gene_name %in% w$gene
  cnt  <- assay(x, "unstranded")[keep, ]
  data.frame(gene = rowData(x)$gene_name[keep], tumor = t, zero_frac = rowMeans(cnt == 0))
}
zero_tab <- bind_rows(lapply(tumors, zero_one)) %>%
  group_by(gene) %>% summarise(max_zero_frac = round(max(zero_frac), 3), .groups = "drop")

cand <- w %>% left_join(cox_tab, by = "gene") %>% left_join(zero_tab, by = "gene") %>%
  mutate(passes = !is.na(FDR) & FDR < FDR_CUT & !is.na(max_zero_frac) & max_zero_frac <= MAX_ZERO) %>%
  arrange(factor, desc(abs(weight)))
write.csv(cand, "results/candidate_genes.csv", row.names = FALSE)
print(table(factor = cand$factor, passes = cand$passes))

clean_session()


# #############################################################################
# PART 2: mutations, copy number, signature, drugs, targets, patient table
# #############################################################################
SEED       <- 2026
SIG_SIZES  <- c(10, 20, 30, 50, 100)
AMP_FOLD   <- 3
MIN_MUT    <- 5
FDR_CUT    <- 0.05
ROC_YEARS  <- c(3, 5)
N_SHOW     <- 20
PANEL_N    <- 5
N_DRUGS    <- 10
N_PANEL_DRUGS <- 3
N_REF      <- 5

suppressPackageStartupMessages({
  library(matrixStats); library(SummarizedExperiment); library(edgeR)
  library(MOFA2); library(clusterProfiler); library(msigdbr); library(timeROC)
  library(survival); library(tidyr); library(dplyr)
})

set.seed(SEED)
tumors <- c("BRCA", "LUAD", "COAD")
meta   <- readRDS("preprocessed/meta.rds")
ids    <- readRDS("processed/matched_patient_ids.rds")
n_pat  <- setNames(sapply(ids, length), sub("TCGA-", "", names(ids)))
d      <- readRDS("preprocessed/mofa_input.rds")
model  <- load_model("results/mofa_model.hdf5")

cox_terms <- function(formula, data) {
  s  <- summary(coxph(formula, data = data))
  ci <- s$conf.int
  data.frame(term = rownames(ci), HR = ci[, "exp(coef)"], lower = ci[, "lower .95"],
             upper = ci[, "upper .95"], p = s$coefficients[, "Pr(>|z|)"],
             c_index = s$concordance[1], row.names = NULL)
}

diff_test <- function(m, grp) {
  res <- as.data.frame(t(apply(m, 1, function(x)
    c(diff = mean(x[grp]) - mean(x[!grp]),
      p    = wilcox.test(x[grp], x[!grp], exact = FALSE)$p.value))))
  res$feature <- rownames(m)
  res$FDR     <- p.adjust(res$p, method = "BH")
  res[order(res$p), ]
}

cor_genes <- function(expr, y) {
  ok <- !is.na(y)
  r  <- cor(t(expr[, ok]), y[ok], method = "spearman")[, 1]
  n  <- sum(ok)
  tt <- r * sqrt((n - 2) / (1 - r^2))
  data.frame(gene = rownames(expr), rho = r, p = 2 * pt(-abs(tt), n - 2)) %>%
    mutate(FDR = p.adjust(p, method = "BH"))
}

# partial Spearman: signature scores removed from both sides
cor_genes_adj <- function(expr, y, z) {
  ok <- !is.na(y)
  X  <- cbind(1, z[ok, , drop = FALSE])
  resid_of <- function(m) m - X %*% solve(crossprod(X), crossprod(X, m))
  g  <- resid_of(apply(expr[, ok], 1, rank))
  yy <- resid_of(matrix(rank(y[ok]), ncol = 1))
  r  <- cor(g, yy)[, 1]
  df <- sum(ok) - 2 - ncol(z)
  tt <- r * sqrt(df / (1 - r^2))
  data.frame(gene = rownames(expr), rho_adj = r, p_adj = 2 * pt(-abs(tt), df)) %>%
    mutate(FDR_adj = p.adjust(p_adj, method = "BH"))
}

prep_full <- function(t) {
  x      <- readRDS(paste0("processed/TCGA-", t, "_rna_matched.rds"))
  x      <- x[rowData(x)$gene_type == "protein_coding", ]
  counts <- assay(x, "unstranded")
  genes  <- rowData(x)$gene_name
  keep   <- filterByExpr(counts)
  m      <- cpm(calcNormFactors(DGEList(counts[keep, ])), log = TRUE, prior.count = 1)
  g      <- genes[keep]
  o      <- order(rowVars(m), decreasing = TRUE)
  m <- m[o, ]; g <- g[o]
  ok <- !duplicated(g) & !is.na(g) & g != ""
  m <- m[ok, ]
  rownames(m) <- g[ok]
  m
}

# ---- 1. mutations ----
maf_all <- bind_rows(lapply(tumors, function(t)
  readRDS(paste0("processed/TCGA-", t, "_mut_matched.rds")) %>%
    mutate(patient = substr(Tumor_Sample_Barcode, 1, 12), tumor = t))) %>%
  filter(!Variant_Classification %in% c("Intron", "RNA", "3'UTR", "5'UTR",
                                        "3'Flank", "5'Flank", "IGR"),
         Hugo_Symbol != "Unknown") %>%
  distinct(tumor, patient, Hugo_Symbol, Chromosome, Start_Position,
           Reference_Allele, Tumor_Seq_Allele2, Variant_Classification) %>%
  mutate(nonsilent = Variant_Classification != "Silent")
maf <- filter(maf_all, nonsilent)

tmb <- meta %>%
  left_join(count(maf, tumor, patient, name = "n_mut"), by = c("tumor", "patient")) %>%
  mutate(n_mut = coalesce(n_mut, 0L), log_mut = log10(n_mut + 1)) %>%
  group_by(tumor) %>%
  mutate(hypermutated = {
    km <- kmeans(log_mut, centers = 2, nstart = 25)
    km$cluster == which.max(km$centers)
  }) %>% ungroup()

tmb_summary <- tmb %>% group_by(tumor) %>%
  summarise(n = n(), median_mut = median(n_mut), n_hyper = sum(hypermutated),
            pct_hyper = round(100 * mean(hypermutated), 1),
            data_cutoff = min(n_mut[hypermutated]))
print(tmb_summary)
print(cox_terms(Surv(os_time, os_event) ~ hypermutated + strata(tumor),
                filter(tmb, os_time > 0)))

p0 <- maf_all %>% group_by(tumor) %>% summarise(p0 = mean(nonsilent))
driver <- maf_all %>%
  group_by(tumor, Hugo_Symbol) %>%
  summarise(n = n(), k = sum(nonsilent),
            patients = n_distinct(patient[nonsilent]), .groups = "drop") %>%
  left_join(p0, by = "tumor") %>%
  filter(n >= MIN_MUT) %>%
  mutate(p = pbinom(k - 1, n, p0, lower.tail = FALSE),
         freq_pct = round(100 * patients / n_pat[tumor], 1)) %>%
  group_by(tumor) %>% mutate(FDR = p.adjust(p, method = "BH")) %>% ungroup() %>%
  filter(FDR < FDR_CUT) %>% arrange(tumor, FDR)
print(driver %>% group_by(tumor) %>% slice_head(n = N_SHOW) %>%
        select(tumor, Hugo_Symbol, freq_pct, FDR))
write.csv(driver, "results/candidate_driver_mutations.csv", row.names = FALSE)

cox_mut <- function(gn, x, hit) {
  x$mut <- x$patient %in% hit$patient[hit$Hugo_Symbol == gn]
  if (sum(x$mut) < MIN_MUT) return(NULL)
  cox_terms(Surv(os_time, os_event) ~ mut, x) %>% mutate(gene = gn, n_mut = sum(x$mut))
}
mut_surv <- bind_rows(lapply(tumors, function(t) {
  g   <- filter(driver, tumor == t)$Hugo_Symbol
  hit <- filter(maf, tumor == t, Hugo_Symbol %in% g) %>% distinct(patient, Hugo_Symbol)
  x   <- filter(meta, tumor == t, os_time > 0)
  bind_rows(lapply(g, cox_mut, x = x, hit = hit)) %>% mutate(tumor = t)
})) %>% group_by(tumor) %>% mutate(FDR = p.adjust(p, method = "BH")) %>% ungroup()
write.csv(mut_surv, "results/candidate_driver_survival.csv", row.names = FALSE)

hyper_diff <- bind_rows(lapply(tumors, function(t) {
  grp <- tmb$hypermutated[match(colnames(d$rna[[t]]), tmb$patient)]
  if (sum(grp) < MIN_MUT) return(NULL)
  bind_rows(lapply(c("rna", "meth"), function(v)
    diff_test(d[[v]][[t]], grp) %>% mutate(view = v, tumor = t)))
})) %>% filter(FDR < FDR_CUT)
write.csv(hyper_diff, "results/hypermutated_differences.csv", row.names = FALSE)
write.csv(tmb, "results/tmb_per_patient.csv", row.names = FALSE)

# ---- 2. copy number ----
load_cnv <- function(t) {
  x <- readRDS(paste0("processed/TCGA-", t, "_cnv_matched.rds"))
  m <- assay(x, "copy_number")
  rownames(m) <- rowData(x)$gene_name
  m[!is.na(rownames(m)) & !duplicated(rownames(m)), ]
}
cnv    <- setNames(lapply(tumors, load_cnv), tumors)
ploidy <- lapply(cnv, function(m) setNames(colMedians(m, na.rm = TRUE), colnames(m)))
amp_call <- function(m, p, fold) sweep(m, 2, fold * p, ">=")

amp_sens <- bind_rows(lapply(tumors, function(t)
  data.frame(tumor = t, fold = c(1.5, 2, 3, 4),
             pct_genome_amplified = sapply(c(1.5, 2, 3, 4), function(f)
               round(100 * mean(amp_call(cnv[[t]], ploidy[[t]], f), na.rm = TRUE), 2)))))
print(amp_sens)

cis_one <- function(tu) {
  m <- cnv[[tu]]
  r <- d$rna[[tu]]; rownames(r) <- sub("_rna$", "", rownames(r))
  g <- intersect(rownames(m), rownames(r))
  p <- intersect(colnames(m), colnames(r))
  m <- m[g, p]; r <- r[g, p]
  rs <- function(x) {
    x <- t(apply(x, 1, rank, na.last = "keep"))
    (x - rowMeans(x, na.rm = TRUE)) / rowSds(x, na.rm = TRUE)
  }
  rho <- rowSums(rs(m) * rs(r), na.rm = TRUE) / (length(p) - 1)
  tt  <- rho * sqrt((length(p) - 2) / (1 - rho^2))
  data.frame(tumor = tu, gene = g, rho = rho, p = 2 * pt(-abs(tt), length(p) - 2),
             amp_pct = round(100 * rowMeans(amp_call(m, ploidy[[tu]][p], AMP_FOLD), na.rm = TRUE), 1),
             del_pct = round(100 * rowMeans(m == 0, na.rm = TRUE), 1))
}
cis_sig <- bind_rows(lapply(tumors, cis_one)) %>%
  filter(!is.na(rho)) %>%
  group_by(tumor) %>% mutate(FDR = p.adjust(p, method = "BH")) %>% ungroup() %>%
  filter(FDR < FDR_CUT, rho > 0)

cnv_amp <- cis_sig %>% filter(amp_pct > 0) %>% arrange(tumor, desc(amp_pct), desc(rho)) %>%
  group_by(tumor) %>% slice_head(n = N_SHOW) %>% ungroup()
cnv_del <- cis_sig %>% filter(del_pct > 0) %>% arrange(tumor, desc(del_pct), desc(rho)) %>%
  group_by(tumor) %>% slice_head(n = N_SHOW) %>% ungroup()
print(cnv_amp); print(cnv_del)
write.csv(cnv_amp, "results/cnv_candidate_amplified.csv", row.names = FALSE)
write.csv(cnv_del, "results/cnv_candidate_deleted.csv",   row.names = FALSE)

cin <- bind_rows(lapply(tumors, function(t)
  data.frame(patient = colnames(cnv[[t]]), tumor = t,
             cin = colMeans(sweep(cnv[[t]], 2, ploidy[[t]], "!="), na.rm = TRUE))))
print(cox_terms(Surv(os_time, os_event) ~ scale(cin) + strata(tumor),
                inner_join(filter(meta, os_time > 0), cin, by = c("patient", "tumor"))))
rm(cnv); gc()

# ---- 3. signatures ----
W_rna <- get_weights(model, views = "rna", factors = "all", as.data.frame = TRUE) %>%
  mutate(gene = gsub("^rna_|_rna$", "", feature))

rd     <- rowData(readRDS("processed/TCGA-BRCA_rna_matched.rds"))
coding <- unique(rd$gene_name[rd$gene_type == "protein_coding"])
W_coding <- filter(W_rna, gene %in% coding)
cat("RNA genes in the model:", n_distinct(W_rna$gene), "| protein-coding:", n_distinct(W_coding$gene), "\n")

t2g <- bind_rows(msigdbr(species = "Homo sapiens", collection = "H"),
                 msigdbr(species = "Homo sapiens", collection = "C2",
                         subcollection = "CP:REACTOME")) %>%
  distinct(gs_name, gene_symbol)

factors_all <- paste0("Factor", 1:10)
gsea_obj <- setNames(lapply(factors_all, function(f) {
  x <- filter(W_rna, factor == f)
  GSEA(sort(setNames(x$value, x$gene), decreasing = TRUE), TERM2GENE = t2g,
       pvalueCutoff = FDR_CUT, eps = 0, verbose = FALSE)
}), factors_all)
gsea <- bind_rows(lapply(factors_all, function(f)
  as.data.frame(gsea_obj[[f]]) %>% mutate(factor = f)))
write.csv(gsea, "results/factor_gsea.csv", row.names = FALSE)

sig_label <- gsea %>% group_by(factor) %>%
  slice_min(p.adjust, n = 1, with_ties = FALSE) %>% ungroup() %>%
  select(factor, top_term = ID, NES, p.adjust)
write.csv(sig_label, "results/factor_labels.csv", row.names = FALSE)
print(sig_label)

cox_res     <- read.csv("results/factor_survival_cox.csv")
sig_factors <- intersect(cox_res$factor[cox_res$FDR < FDR_CUT], sig_label$factor)
sig_factors <- intersect(sig_factors, rna_factors(model))
cat("Signature factors:", sig_factors, "\n")

r2 <- get_variance_explained(model)$r2_per_factor
var_view <- bind_rows(lapply(names(r2), function(g)
  as.data.frame(r2[[g]]) %>% tibble::rownames_to_column("factor") %>% mutate(group = g)))
v <- pmax(as.matrix(var_view[, c("rna", "meth", "cnv", "mut")]), 0)
var_view$dominant_view  <- colnames(v)[max.col(v)]
var_view$dominant_share <- round(100 * apply(v, 1, max) / rowSums(v))
var_view[, c("rna", "meth", "cnv", "mut")] <- round(as.matrix(var_view[, c("rna", "meth", "cnv", "mut")]), 2)
print(var_view)
write.csv(var_view, "results/variance_explained_by_view.csv", row.names = FALSE)

w_cor <- W_rna %>% select(feature, factor, value) %>%
  pivot_wider(id_cols = feature, names_from = factor, values_from = value) %>%
  select(-feature) %>% cor(method = "spearman") %>% round(2)
print(w_cor[sig_factors, ])
write.csv(w_cor, "results/factor_weight_correlation.csv")

make_sig <- function(f, n)
  W_coding %>% filter(factor == f) %>% slice_max(abs(value), n = n, with_ties = FALSE) %>%
  select(gene, value)

score_all <- function(sig)
  bind_rows(lapply(tumors, function(t)
    data.frame(patient = colnames(d$rna[[t]]), score = score_sig(d$rna[[t]], sig))))

cindex <- function(sig) {
  x <- inner_join(filter(meta, os_time > 0), score_all(sig), by = "patient")
  summary(coxph(Surv(os_time, os_event) ~ score + strata(tumor), data = x))$concordance[1]
}

size_tab <- expand.grid(factor = sig_factors, n = SIG_SIZES, stringsAsFactors = FALSE)
size_tab$c_index <- mapply(function(f, n) cindex(make_sig(f, n)),
                           size_tab$factor, size_tab$n, USE.NAMES = FALSE)
print(size_tab)
write.csv(size_tab, "results/signature_size_selection.csv", row.names = FALSE)

best <- size_tab %>% group_by(factor) %>% slice_max(c_index, n = 1, with_ties = FALSE) %>% ungroup()
sigs <- setNames(lapply(sig_factors, function(f) make_sig(f, best$n[best$factor == f])), sig_factors)
invisible(lapply(sig_factors, function(f)
  write.csv(sigs[[f]], paste0("results/signature_genes_", f, ".csv"), row.names = FALSE)))

perf <- data.frame(factor  = sig_factors,
                   n_genes = best$n[match(sig_factors, best$factor)],
                   c_index = best$c_index[match(sig_factors, best$factor)])
print(perf)
write.csv(perf, "results/signature_performance.csv", row.names = FALSE)

scores <- inner_join(dplyr::select(meta, patient, tumor),
                     Reduce(function(a, b) inner_join(a, b, by = "patient"),
                            lapply(sig_factors, function(f)
                              setNames(score_all(sigs[[f]]), c("patient", f)))),
                     by = "patient")

clin <- bind_rows(lapply(tumors, function(t)
  readRDS(paste0("processed/TCGA-", t, "_clinical.rds")) %>%
    transmute(patient = submitter_id,
              age     = age_at_diagnosis / 365.25,
              stage   = sub("^Stage ([IV]+).*", "\\1", ajcc_pathologic_stage))))
clin$stage[!clin$stage %in% c("I", "II", "III", "IV")] <- NA

df <- meta %>%
  inner_join(scores, by = c("patient", "tumor")) %>%
  inner_join(clin, by = "patient") %>%
  filter(os_time > 0)

rhs      <- paste(c(sig_factors, "age", "stage"), collapse = " + ")
pooled   <- cox_terms(as.formula(paste("Surv(os_time, os_event) ~", rhs, "+ strata(tumor)")), df) %>%
  filter(term %in% sig_factors)
per_tumor <- bind_rows(lapply(tumors, function(t)
  cox_terms(as.formula(paste("Surv(os_time, os_event) ~", rhs)), filter(df, tumor == t)) %>%
    mutate(tumor = t))) %>% filter(term %in% sig_factors)
print(pooled); print(per_tumor)

hetero <- bind_rows(lapply(sig_factors, function(f) {
  dd <- filter(df, !is.na(age), !is.na(stage))
  fit0 <- coxph(as.formula(paste("Surv(os_time, os_event) ~", f, "+ age + stage + strata(tumor)")), data = dd)
  fit1 <- coxph(as.formula(paste("Surv(os_time, os_event) ~", f, ":tumor + age + stage + strata(tumor)")), data = dd)
  data.frame(factor = f, p_heterogeneity = anova(fit0, fit1)[2, "Pr(>|Chi|)"])
}))
print(hetero)
write.csv(pooled,    "results/signature_cox_pooled.csv",    row.names = FALSE)
write.csv(per_tumor, "results/signature_cox_per_tumor.csv", row.names = FALSE)
write.csv(hetero,    "results/signature_heterogeneity.csv", row.names = FALSE)

auc_tab <- bind_rows(lapply(tumors, function(t) bind_rows(lapply(sig_factors, function(f)
  tryCatch({
    x   <- filter(df, tumor == t)
    dir <- ifelse(pooled$HR[pooled$term == f] > 1, 1, -1)
    r   <- timeROC(T = x$os_time, delta = x$os_event, marker = dir * x[[f]],
                   cause = 1, weighting = "marginal", times = ROC_YEARS * 365)
    data.frame(tumor = t, factor = f, year = ROC_YEARS, AUC = as.numeric(r$AUC))
  }, error = function(e) NULL)))))
print(auc_tab)
write.csv(auc_tab, "results/signature_time_auc.csv", row.names = FALSE)

dd <- df %>% filter(!is.na(age), !is.na(stage)) %>%
  mutate(stage = factor(stage, levels = c("I", "II", "III", "IV"))) %>%
  group_by(tumor) %>% mutate(across(all_of(sig_factors), ~ as.numeric(scale(.x)))) %>% ungroup()
subsets <- c(list(character(0)),
             unlist(lapply(seq_along(sig_factors), function(k) combn(sig_factors, k, simplify = FALSE)),
                    recursive = FALSE))

eval_model <- function(fs) {
  f   <- as.formula(paste("Surv(os_time, os_event) ~", paste(c(fs, "age", "stage"), collapse = " + "),
                          "+ strata(tumor)"))
  fit <- coxph(f, data = dd)
  lp  <- stats::predict(fit, type = "lp")
  roc <- tryCatch(timeROC(T = dd$os_time, delta = dd$os_event, marker = lp, cause = 1,
                          weighting = "marginal", times = ROC_YEARS * 365), error = function(e) NULL)
  data.frame(model = ifelse(length(fs) == 0, "age + stage only", paste(fs, collapse = " + ")),
             n_factors = length(fs), AIC = AIC(fit), c_index = concordance(fit)$concordance,
             AUC_3y = if (is.null(roc)) NA else as.numeric(roc$AUC[1]),
             AUC_5y = if (is.null(roc)) NA else as.numeric(roc$AUC[2]))
}
model_cmp <- bind_rows(lapply(subsets, eval_model)) %>% arrange(AIC)
print(model_cmp)
write.csv(model_cmp, "results/signature_model_comparison.csv", row.names = FALSE)
cat("Best combination by AIC:", model_cmp$model[model_cmp$n_factors > 0][1], "\n")

# ---- external survival cohorts ----
ext_data <- function(m, clin_x) {
  sc <- data.frame(patient = colnames(m),
                   as.data.frame(lapply(setNames(sig_factors, sig_factors),
                                        function(f) score_sig(m, sigs[[f]]))))
  inner_join(sc, clin_x, by = "patient") %>% filter(!is.na(os_time), os_time > 0, !is.na(os_event))
}
ext_cox <- function(x, label)
  bind_rows(lapply(sig_factors, function(f)
    cox_terms(as.formula(paste("Surv(os_time, os_event) ~", f)), x))) %>%
  mutate(cohort = label, n = nrow(x))

mb_df <- NULL
mb_file <- "brca_metabric/data_mrna_illumina_microarray.txt"
if (file.exists(mb_file)) {
  expr <- read.delim(mb_file, check.names = FALSE)
  expr <- expr[expr$Hugo_Symbol != "" & !duplicated(expr$Hugo_Symbol), ]
  mb   <- as.matrix(expr[, -(1:2)]); rownames(mb) <- expr$Hugo_Symbol
  clin_mb <- read.delim("brca_metabric/data_clinical_patient.txt", comment.char = "#") %>%
    transmute(patient = PATIENT_ID, os_time = OS_MONTHS,
              os_event = as.integer(startsWith(OS_STATUS, "1")))
  mb_df <- ext_data(mb, clin_mb)
} else message("METABRIC folder not found: external BRCA validation skipped")

external <- if (is.null(mb_df)) data.frame() else ext_cox(mb_df, "METABRIC")
if (nrow(external) > 0) write.csv(external, "results/signature_external_validation.csv", row.names = FALSE)

# ---- 4. drug response (oncoPredict, resumable) ----
out_files <- paste0("results/", DRUG_SOURCE, "_", tumors, ".csv")
todo      <- if (DRUG_SOURCE == "oncopredict") tumors[!file.exists(out_files)] else character(0)

if (length(todo) > 0) {
  train <- gdsc_train()
  invisible(lapply(todo, function(t) {
    message(t, ": started ", Sys.time())
    tryCatch(write.csv(predict_drugs(prep_full(t), train), paste0("results/oncopredict_", t, ".csv")),
             error = function(e) message(t, ": FAILED - ", conditionMessage(e)))
    gc()
  }))
  rm(train); gc()
}
stopifnot("Missing drug files results/<DRUG_SOURCE>_<tumor>.csv: run run_oncopredict.R (or your MOLI run) first, then rerun" = all(file.exists(out_files)))

pred <- bind_rows(lapply(tumors, function(t)
  read.csv(paste0("results/", DRUG_SOURCE, "_", t, ".csv"), check.names = FALSE) %>%
    rename(patient = 1) %>% mutate(tumor = t)))
drugs <- setdiff(colnames(pred), c("patient", "tumor"))

# higher value = more resistant; MOLI gives P(response), so it is flipped
if (DRUG_SOURCE == "moli") {
  stopifnot("MOLI values must be probabilities between 0 and 1" = all(pred[, drugs] >= 0 & pred[, drugs] <= 1, na.rm = TRUE))
  pred[, drugs] <- 1 - pred[, drugs]
}

cor_sig <- bind_rows(lapply(tumors, function(t) {
  p <- inner_join(filter(pred, tumor == t), select(scores, patient, all_of(sig_factors)), by = "patient")
  bind_rows(lapply(sig_factors, function(f) {
    r  <- cor(p[, drugs], p[[f]], method = "spearman")[, 1]
    tt <- r * sqrt((nrow(p) - 2) / (1 - r^2))
    data.frame(tumor = t, factor = f, drug = drugs, rho = r,
               p = 2 * pt(-abs(tt), nrow(p) - 2))
  }))
})) %>% group_by(tumor, factor) %>% mutate(FDR = p.adjust(p, method = "BH")) %>% ungroup()
write.csv(cor_sig, "results/drug_vs_signature_correlation.csv", row.names = FALSE)

top_drugs <- cor_sig %>% group_by(drug) %>% summarise(s = mean(abs(rho))) %>%
  slice_max(s, n = N_DRUGS, with_ties = FALSE) %>% pull(drug)
print(top_drugs)

expr_all <- do.call(cbind, lapply(d$rna, function(r) { rownames(r) <- sub("_rna$", "", rownames(r)); r }))
pred_c <- pred %>% group_by(tumor) %>%
  mutate(across(all_of(drugs), ~ .x - mean(.x, na.rm = TRUE))) %>% ungroup()

z_sig <- as.matrix(scores[match(colnames(expr_all), scores$patient), sig_factors])
stopifnot(!anyNA(z_sig))
drug_genes <- bind_rows(lapply(top_drugs, function(dr) {
  y <- pred_c[[dr]][match(colnames(expr_all), pred_c$patient)]
  left_join(cor_genes(expr_all, y), cor_genes_adj(expr_all, y, z_sig), by = "gene") %>%
    mutate(rho_raw = rho) %>%
    mutate(rho = rho_adj, p = p_adj, FDR = FDR_adj, drug = dr) %>%
    select(gene, rho, p, FDR, rho_raw, drug)
}))
write.csv(drug_genes, "results/drug_response_genes.csv", row.names = FALSE)

mut_drug <- bind_rows(lapply(tumors, function(t) {
  g   <- filter(driver, tumor == t)$Hugo_Symbol
  pc  <- filter(pred_c, tumor == t)
  hit <- filter(maf, tumor == t, Hugo_Symbol %in% g) %>% distinct(patient, Hugo_Symbol)
  bind_rows(lapply(g, function(gn) {
    mutated <- pc$patient %in% hit$patient[hit$Hugo_Symbol == gn]
    if (sum(mutated) < MIN_MUT) return(NULL)
    bind_rows(lapply(top_drugs, function(dr)
      data.frame(tumor = t, gene = gn, drug = dr, n_mut = sum(mutated),
                 diff = mean(pc[[dr]][mutated], na.rm = TRUE) - mean(pc[[dr]][!mutated], na.rm = TRUE),
                 p = wilcox.test(pc[[dr]][mutated], pc[[dr]][!mutated], exact = FALSE)$p.value)))
  }))
})) %>% mutate(FDR = p.adjust(p, method = "BH"))
write.csv(mut_drug, "results/driver_vs_drug_response.csv", row.names = FALSE)

drug_pairs <- NULL
if (length(top_drugs) > 1) {
  drug_pairs <- as.data.frame(as.table(cor(pred_c[, top_drugs], use = "pairwise.complete.obs"))) %>%
    filter(as.character(Var1) < as.character(Var2)) %>% arrange(Freq) %>%
    rename(drug_1 = Var1, drug_2 = Var2, correlation = Freq)
  write.csv(drug_pairs, "results/drug_pairs.csv", row.names = FALSE)
}

# ---- 5. targets, reference genes, patient table ----
evidence <- bind_rows(
  driver   %>% transmute(gene = Hugo_Symbol, criterion = "candidate driver mutation"),
  cnv_amp  %>% transmute(gene, criterion = "amplified, drives its RNA"),
  cnv_del  %>% transmute(gene, criterion = "deleted, drives its RNA"),
  mut_surv %>% filter(FDR < FDR_CUT) %>% transmute(gene, criterion = "mutation linked to survival"),
  drug_genes %>% filter(FDR < FDR_CUT) %>% transmute(gene, criterion = "tracks predicted drug response"),
  mut_drug %>% filter(FDR < FDR_CUT) %>% transmute(gene, criterion = "mutation linked to predicted drug response"))
target_rank <- evidence %>% distinct(gene, criterion) %>%
  group_by(gene) %>% summarise(n_criteria = n(), criteria = paste(criterion, collapse = "; ")) %>%
  arrange(desc(n_criteria))
write.csv(target_rank, "results/target_ranking.csv", row.names = FALSE)
print(head(target_rank, N_SHOW))

full   <- setNames(lapply(tumors, prep_full), tumors)
common <- Reduce(intersect, lapply(full, rownames))
sd_tab <- sapply(full, function(m) {
  m <- m[common, ]
  ifelse(rowMeans(m) > median(rowMeans(m)), rowSds(m), NA)
})
rownames(sd_tab) <- common
sd_tab    <- sd_tab[rowSums(is.na(sd_tab)) == 0, ]
ref_genes <- names(sort(rowSums(apply(sd_tab, 2, rank))))[seq_len(N_REF)]
rm(full); gc()

Z <- get_factors(model, factors = "all", groups = "all", as.data.frame = TRUE) %>%
  select(sample, factor, value) %>%
  pivot_wider(names_from = factor, values_from = value) %>%
  rename_with(~ paste0("Z_", .x), starts_with("Factor"))
patient_table <- meta %>%
  left_join(scores %>% select(-tumor) %>% rename_with(~ paste0("sig_", .x), all_of(sig_factors)),
            by = "patient") %>%
  left_join(select(tmb, patient, n_mut, hypermutated), by = "patient") %>%
  left_join(cin, by = c("patient", "tumor")) %>%
  left_join(Z, by = c("patient" = "sample")) %>%
  left_join(select(pred, -tumor), by = "patient")
write.csv(patient_table, "results/patient_table.csv", row.names = FALSE)

# ---- 6. gene lists built from the tables above ----
W_chr <- W_coding %>% transmute(gene, factor = as.character(factor), weight = round(value, 3))
sig_genes <- bind_rows(lapply(sig_factors, function(f)
  data.frame(sigs[[f]], factor = f, label = sig_label$top_term[sig_label$factor == f]))) %>%
  rename(weight = value) %>% mutate(weight = round(weight, 3))
write.csv(sig_genes, "results/signature_genes.csv", row.names = FALSE)

leading_edge <- bind_rows(lapply(sig_factors, function(f) {
  r <- as.data.frame(gsea_obj[[f]]); r <- r[which.min(r$p.adjust), ]
  data.frame(gene = strsplit(r$core_enrichment, "/")[[1]], factor = f, pathway = r$ID)
})) %>% left_join(W_chr, by = c("gene", "factor")) %>% filter(!is.na(weight)) %>%
  group_by(factor) %>% slice_max(abs(weight), n = 30, with_ties = FALSE) %>% ungroup()
write.csv(leading_edge, "results/leading_edge_genes.csv", row.names = FALSE)

resp_genes <- drug_genes %>% filter(FDR < FDR_CUT) %>% group_by(drug) %>%
  slice_max(abs(rho), n = N_SHOW, with_ties = FALSE) %>% ungroup()

cand_file <- "results/candidate_genes.csv"
sig_ok <- if (file.exists(cand_file)) filter(sig_genes, gene %in% filter(read.csv(cand_file), passes)$gene) else sig_genes
panel <- bind_rows(
  sig_ok %>% group_by(factor) %>% slice_max(abs(weight), n = PANEL_N, with_ties = FALSE) %>% ungroup() %>%
    transmute(gene, role = paste(factor, "signature"), evidence = paste("MOFA weight", weight)),
  leading_edge %>% group_by(factor) %>% slice_max(abs(weight), n = PANEL_N, with_ties = FALSE) %>% ungroup() %>%
    transmute(gene, role = paste(factor, pathway), evidence = paste("MOFA weight", weight)),
  resp_genes %>% filter(drug %in% head(top_drugs, N_PANEL_DRUGS)) %>% group_by(drug) %>%
    slice_max(abs(rho), n = PANEL_N, with_ties = FALSE) %>% ungroup() %>%
    transmute(gene, role = paste("tracks predicted response to", drug, "(adjusted)"),
              evidence = paste("partial rho", round(rho, 2))),
  data.frame(gene = ref_genes, role = "reference gene",
             evidence = "high expression and lowest variability in all tumors")) %>%
  distinct(gene, .keep_all = TRUE)
write.csv(panel, "results/qpcr_panel.csv", row.names = FALSE)
print(panel)

sig_unique <- unique(sig_genes$gene)
gene_tumor <- bind_rows(lapply(tumors, function(t) {
  x <- filter(meta, tumor == t, os_time > 0)
  e <- d$rna[[t]]; rownames(e) <- sub("_rna$", "", rownames(e))
  g <- intersect(sig_unique, rownames(e))
  bind_rows(lapply(g, function(gn) {
    x$x <- as.numeric(e[gn, match(x$patient, colnames(e))])
    cox_terms(Surv(os_time, os_event) ~ x, x) %>% mutate(gene = gn, tumor = t)
  }))
}))
gene_survival <- gene_tumor %>% select(gene, tumor, HR, p) %>%
  pivot_wider(names_from = tumor, values_from = c(HR, p)) %>%
  mutate(n_protective = (HR_BRCA < 1 & p_BRCA < FDR_CUT) + (HR_LUAD < 1 & p_LUAD < FDR_CUT) + (HR_COAD < 1 & p_COAD < FDR_CUT),
         n_risk       = (HR_BRCA > 1 & p_BRCA < FDR_CUT) + (HR_LUAD > 1 & p_LUAD < FDR_CUT) + (HR_COAD > 1 & p_COAD < FDR_CUT),
         consistent   = pmax(n_protective, n_risk) >= 2) %>%
  left_join(distinct(select(sig_genes, gene, factor, weight)), by = "gene")
write.csv(gene_survival, "results/gene_survival_by_tumor.csv", row.names = FALSE)

meth_top <- get_weights(model, views = "meth", factors = sig_factors, as.data.frame = TRUE) %>%
  transmute(cpg = sub("^meth_|_meth$", "", feature), factor = as.character(factor), weight = round(value, 3)) %>%
  group_by(factor) %>% slice_max(abs(weight), n = N_SHOW, with_ties = FALSE) %>% ungroup()
write.csv(meth_top, "results/methylation_markers.csv", row.names = FALSE)

save(list = c("df", "per_tumor", "pooled", "hetero", "auc_tab", "size_tab", "perf", "sigs",
              "sig_factors", "sig_label", "gsea", "gsea_obj", "tmb", "driver", "cnv_amp",
              "cnv_del", "cin", "amp_sens", "pred", "cor_sig", "top_drugs", "drug_genes",
              "expr_all", "panel", "mb_df", "target_rank", "model_cmp"),
     file = "results/analysis_objects.RData")

clean_session()


# #############################################################################
# PART 3: predicted drug response against the real response (independent cohort)
# #############################################################################
suppressPackageStartupMessages({ library(GEOquery); library(Biobase) })

g <- getGEO(RESPONSE_GSE)[[1]]
p <- pData(g)
gene_col <- grep("^gene.?symbol$", colnames(fData(g)), ignore.case = TRUE, value = TRUE)[1]
resp_col <- grep("pcr", colnames(p), ignore.case = TRUE, value = TRUE)[1]
stopifnot(!is.na(gene_col), !is.na(resp_col))
print(table(p[[resp_col]], useNA = "ifany"))

m    <- geo_genes(g, gene_col)
keep <- grepl("^pcr|^rd", p[[resp_col]], ignore.case = TRUE)
y    <- setNames(as.integer(grepl("^pcr", p[[resp_col]][keep], ignore.case = TRUE)), colnames(m)[keep])
m    <- m[, keep]
cat("Patients:", length(y), "| pCR:", sum(y), "| RD:", sum(1 - y), "\n")

pred <- predict_drugs(m, gdsc_train())
pred <- pred[names(y), grepl(RESPONSE_DRUGS, colnames(pred)), drop = FALSE]
cat("Drugs used:", colnames(pred), "\n")

sig_files <- list.files("results", pattern = "^signature_genes_Factor.*\\.csv$", full.names = TRUE)
sig_sc <- sapply(setNames(sig_files, gsub("signature_genes_|\\.csv", "", basename(sig_files))),
                 function(x) {
                   s <- read.csv(x)
                   cat(basename(x), ": genes found", sum(s$gene %in% rownames(m)), "of", nrow(s), "\n")
                   score_sig(m, s)[names(y)]
                 })

auc <- function(score, y) {
  w <- wilcox.test(score[y == 1], score[y == 0], exact = FALSE)$statistic
  unname(w / (sum(y == 1) * sum(y == 0)))
}
auc_ci <- function(score, y) {
  b <- replicate(1000, { i <- sample(seq_along(y), replace = TRUE); auc(score[i], y[i]) })
  c(AUC = auc(score, y), low = unname(quantile(b, 0.025)), high = unname(quantile(b, 0.975)))
}
set.seed(1)
tab <- rbind(t(apply(-pred, 2, auc_ci, y = y)),
             t(apply(sig_sc, 2, auc_ci, y = y)))
tab <- data.frame(score = rownames(tab), round(tab, 3), row.names = NULL)
tab$n    <- length(y)
tab$type <- ifelse(tab$score %in% colnames(pred), "predicted drug sensitivity", "signature score")
print(tab)
write.csv(tab, paste0("results/response_validation_", RESPONSE_GSE, ".csv"), row.names = FALSE)

# does the prediction add information beyond ER status?
er <- p[names(y), "er_status_ihc:ch1"]
print(table(er, useNA = "ifany"))
ok   <- er %in% c("P", "N")
fit0 <- glm(y[ok] ~ er[ok], family = binomial)
add  <- sapply(colnames(pred), function(dr)
  anova(fit0, glm(y[ok] ~ er[ok] + scale(pred[ok, dr]), family = binomial), test = "Chisq")$`Pr(>Chi)`[2])
within_er <- sapply(split(which(ok), er[ok]), function(i) apply(-pred[i, , drop = FALSE], 2, auc, y = y[i]))
er_tab <- data.frame(drug = colnames(pred), p_after_ER = round(add, 4),
                     AUC_ER_negative = round(within_er[, "N"], 3), AUC_ER_positive = round(within_er[, "P"], 3))
print(er_tab)
write.csv(er_tab, paste0("results/response_validation_", RESPONSE_GSE, "_ER_adjusted.csv"), row.names = FALSE)

clean_session()


# #############################################################################
# PART 4: annotate the methylation markers (Illumina 450K, hg19)
# #############################################################################
if (!all(c("minfi", "IlluminaHumanMethylation450kanno.ilmn12.hg19") %in% rownames(installed.packages())))
  BiocManager::install(c("minfi", "IlluminaHumanMethylation450kanno.ilmn12.hg19"))
suppressPackageStartupMessages({
  library(minfi); library(dplyr); library(tidyr); library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})

anno <- as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)) %>%
  transmute(cpg = Name, chr, pos, gene = UCSC_RefGene_Name, region = UCSC_RefGene_Group,
            island = Relation_to_Island, regulatory = Regulatory_Feature_Group)

meth <- read.csv("results/methylation_markers.csv") %>% left_join(anno, by = "cpg")
cat("CpGs not found in the 450K annotation:", sum(is.na(meth$chr)), "of", nrow(meth), "\n")

meth_gene <- meth %>%
  separate_rows(gene, region, sep = ";") %>%
  distinct(cpg, factor, gene, region, .keep_all = TRUE) %>%
  mutate(promoter = region %in% c("TSS200", "TSS1500", "5'UTR", "1stExon"))

sig <- read.csv("results/signature_genes.csv")
meth_gene <- meth_gene %>% mutate(in_rna_signature = gene %in% sig$gene)
write.csv(meth_gene, "results/methylation_markers_annotated.csv", row.names = FALSE)
meth_gene %>% count(factor, promoter, in_rna_signature) %>% print()
