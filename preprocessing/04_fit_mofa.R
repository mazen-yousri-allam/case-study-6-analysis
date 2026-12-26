# #############################################################################
# 04_fit_mofa.R
#
# Fits the MOFA2 model on the four views from step 03, one group per tumour
# type, and screens the factors against overall survival. Both outputs are
# what the analysis reads.
#
# Writes:
#   results/mofa_model.hdf5        the fitted model (skipped when it exists,
#                                  unless REFIT_MOFA = TRUE or --refit is passed)
#   results/factor_survival_cox.csv  factor, HR, confidence interval, p, FDR, n
#
# The fit is seeded with SEED, so a rerun on the same inputs gives the same
# factors. MOFA runs through basilisk, which builds its own Python environment
# on the first fit; that first run takes a while and needs no manual steps.
# #############################################################################

if (!exists("cs6_log", mode = "function")) {
  if (!file.exists("R/utils.R")) stop("Run from the repository root, or use run_all.R.")
  source("R/utils.R"); source("config.R"); setwd(cs6_root())
}

cs6_require(c("MOFA2", "survival", "SummarizedExperiment"), "step 04")
p <- cs6_paths()
model_file <- file.path(p$results, "mofa_model.hdf5")
d    <- readRDS(cs6_need_file(file.path(p$preprocessed, "mofa_input.rds"), "Run step 03 first."))
meta <- readRDS(cs6_need_file(file.path(p$preprocessed, "meta.rds"), "Run step 02 first."))

cs6_log("STEP", "04  MOFA model")

# --- fit --------------------------------------------------------------------
if (file.exists(model_file) && !isTRUE(REFIT_MOFA)) {
  cs6_log("INFO", "  model exists, keeping it (--refit or REFIT_MOFA = TRUE to refit)")
} else {
  cs6_log("INFO", "  views: ", paste(names(d), collapse = ", "))
  cs6_log("INFO", "  groups: ", paste(names(d[[1]]), collapse = ", "))

  obj <- MOFA2::create_mofa(d)

  data_opts <- MOFA2::get_default_data_options(obj)
  data_opts$scale_views <- MOFA_SCALE_VIEWS

  model_opts <- MOFA2::get_default_model_options(obj)
  model_opts$num_factors <- MOFA_N_FACTORS
  lik <- MOFA_LIKELIHOODS[MOFA2::views_names(obj)]
  if (any(is.na(lik)))
    stop("No likelihood in config.R for view(s): ",
         paste(MOFA2::views_names(obj)[is.na(lik)], collapse = ", "), call. = FALSE)
  model_opts$likelihoods <- unname(lik)

  train_opts <- MOFA2::get_default_training_options(obj)
  train_opts$maxiter          <- MOFA_MAX_ITER
  train_opts$convergence_mode <- MOFA_CONVERGENCE
  train_opts$startELBO        <- MOFA_START_ITER
  train_opts$seed             <- SEED
  train_opts$verbose          <- TRUE

  obj <- MOFA2::prepare_mofa(obj, data_options = data_opts,
                             model_options = model_opts,
                             training_options = train_opts)
  set.seed(SEED)
  MOFA2::run_mofa(obj, outfile = model_file, save_data = TRUE)
  cs6_log("DONE", "  model written to ", basename(model_file))
}

# --- factor survival screen --------------------------------------------------
model <- MOFA2::load_model(model_file)
Z <- MOFA2::get_factors(model, factors = "all", groups = "all", as.data.frame = TRUE)
Z$patient <- ifelse(Z$sample %in% meta$patient, Z$sample, sub("_.*$", "", Z$sample))

screen_factor <- function(f) {
  dd <- merge(data.frame(patient = Z$patient[Z$factor == f],
                         value   = Z$value[Z$factor == f]),
              meta[, c("patient", "tumor", "os_time", "os_event")], by = "patient")
  dd <- dd[!is.na(dd$os_time) & dd$os_time > 0 & !is.na(dd$value), ]
  if (nrow(dd) < 20) return(NULL)
  fml <- stats::as.formula(paste0("survival::Surv(os_time, os_event) ~ value + strata(",
                                  FACTOR_COX_STRATA, ")"))
  s <- summary(survival::coxph(fml, data = dd))
  data.frame(factor = f,
             HR     = round(s$conf.int[1, "exp(coef)"], 3),
             lower  = round(s$conf.int[1, "lower .95"], 3),
             upper  = round(s$conf.int[1, "upper .95"], 3),
             p      = s$coefficients[1, "Pr(>|z|)"],
             n      = nrow(dd),
             events = sum(dd$os_event),
             stringsAsFactors = FALSE)
}

factors <- sort(unique(as.character(Z$factor)))
cox_tab <- do.call(rbind, lapply(factors, screen_factor))
if (is.null(cox_tab) || !nrow(cox_tab)) stop("The factor survival screen returned nothing.", call. = FALSE)
cox_tab$FDR <- stats::p.adjust(cox_tab$p, method = "BH")
cox_tab <- cox_tab[order(cox_tab$p), ]
utils::write.csv(cox_tab, file.path(p$results, "factor_survival_cox.csv"), row.names = FALSE)

cs6_log("DONE", "  factor survival screen: ", sum(cox_tab$FDR < 0.05), " factor(s) at FDR < 0.05")
print(cox_tab, row.names = FALSE)
