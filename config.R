# ===========================================================================
# config.R - every setting the pipeline uses
#
# run_all.R sources this file before anything else, so a value changed here
# reaches every step. The analysis script keeps its own analysis settings at
# the top of analysis/signature_scoring_and_drug_response.R; this file covers
# the data and model steps only.
# ===========================================================================

# --- project root ----------------------------------------------------------
# NULL finds the folder that holds config.R and run_all.R. Set a path here, or
# export CS6_ROOT, to run the pipeline from somewhere else.
CS6_ROOT <- Sys.getenv("CS6_ROOT", unset = "")
if (!nzchar(CS6_ROOT)) CS6_ROOT <- NULL

# --- reproducibility -------------------------------------------------------
SEED <- 2026          # used by every step that has a random component

# --- what to run -----------------------------------------------------------
COHORTS           <- c("BRCA", "LUAD", "COAD")
DOWNLOAD_TCGA     <- TRUE    # step 01: raw TCGA from the GDC
DOWNLOAD_GDSC     <- TRUE    # GDSC2 training data, needed by oncoPredict
DOWNLOAD_METABRIC <- TRUE    # METABRIC, the external breast validation
FORCE_DOWNLOAD    <- FALSE   # TRUE re-downloads even when the file exists
REFIT_MOFA        <- FALSE   # TRUE refits even when results/mofa_model.hdf5 exists
RUN_ANALYSIS      <- TRUE    # run the analysis script at the end
USE_RENV          <- TRUE    # restore renv.lock when present, snapshot when absent
AUTO_INSTALL_PACKAGES <- FALSE  # TRUE installs missing packages instead of stopping

# --- folders, relative to the repository root ------------------------------
DIR_RAW          <- "raw"           # downloaded raw objects
DIR_GDC          <- "raw/GDCdata"   # GDCdownload cache
DIR_PROCESSED    <- "processed"
DIR_PREPROCESSED <- "preprocessed"
DIR_RESULTS      <- "results"
DIR_GDSC         <- "gdsc"
DIR_METABRIC     <- "brca_metabric"
DIR_LOGS         <- "logs"

# --- TCGA download ---------------------------------------------------------
GDC_MUTATION_WORKFLOW <- "Aliquot Ensemble Somatic Variant Merging and Masking"
GDC_CNV_WORKFLOW      <- "ASCAT2"

# --- RNA view --------------------------------------------------------------
RNA_MIN_COUNT       <- 10      # filterByExpr minimum count
RNA_MIN_TOTAL_COUNT <- 15      # filterByExpr minimum total count
RNA_TOP_GENES       <- 5000    # most variable genes kept for the model
RNA_CODING_ONLY     <- TRUE    # keep protein-coding genes only

# --- methylation view ------------------------------------------------------
METH_DROP_SEX_CHROMOSOMES <- TRUE
METH_TOP_CPGS             <- 10000

# --- copy-number view ------------------------------------------------------
CNV_MIN_PATIENTS <- 5    # keep a gene when it has a call in this many patients

# --- mutation view ---------------------------------------------------------
MUT_KEEP_CLASSES <- c("Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation",
                      "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del",
                      "In_Frame_Ins", "Splice_Site", "Translation_Start_Site")
MUT_MIN_PATIENTS <- 5    # keep a gene mutated in at least this many patients

# --- centring --------------------------------------------------------------
# Each layer is centred inside each tumour type, which removes the
# tumour-of-origin signal before the factors are fitted.
CENTRE_PER_TUMOUR <- TRUE

# --- MOFA ------------------------------------------------------------------
# The views below must describe the model in results/mofa_model.hdf5. The
# analysis script reads variance for rna, meth, cnv and mut, so all four are
# expected. Check the model you already fitted with
#   MOFA2::views_names(MOFA2::load_model("results/mofa_model.hdf5"))
# and delete here any view the model does not have.
MOFA_VIEWS       <- c("rna", "meth", "cnv", "mut")
MOFA_LIKELIHOODS <- c(rna = "gaussian", meth = "gaussian",
                      cnv = "gaussian", mut = "bernoulli")
MOFA_N_FACTORS   <- 10
MOFA_SCALE_VIEWS <- TRUE
MOFA_MAX_ITER    <- 1000
MOFA_CONVERGENCE <- "slow"   # "slow" is the more stable of the two settings
MOFA_START_ITER  <- 15

# --- factor survival screen (step 04) --------------------------------------
# Writes results/factor_survival_cox.csv, which the analysis reads for the
# factors that survive FDR < 0.05.
FACTOR_COX_STRATA <- "tumor"
