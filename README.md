# Case Study 6: Precision Medicine and Pharmacogenomics Platform

Analysis code for a cancer precision-medicine case study across three TCGA cohorts: breast invasive carcinoma (BRCA), lung adenocarcinoma (LUAD) and colon adenocarcinoma (COAD).

A MOFA2 factor model summarises the multi-omics data of each cohort into latent factors. The pipeline turns those factors into candidate gene signatures, tests them against survival, mutation and copy-number data, predicts drug response with oncoPredict, checks the signatures in external cohorts, and builds the gene lists behind the qPCR panel and the methylation follow-up.

## Scope and status

- Every analysis runs on public data: TCGA, METABRIC and GSE25055.
- The tables in `results/` are computational outputs. No wet-lab experiment was performed for this study.
- The experimental work described in the full version of the report (Western blot, IHC, flow cytometry, ChIP-seq, qPCR) is a set of proposed protocols, not results. The paper itself reports the computational analysis only.
- Predicted drug response is a model estimate trained on GDSC2, not a measured sensitivity.
- `results/qpcr_panel.csv` is the discovery panel: `N_REF` reference genes chosen from the data and `PANEL_N` genes per role. It is not the manuscript's panel. The paper reports a curated panel of 38 genes in eight groups whose three reference genes are CIAO1 and HNRNPL from this selection plus SF3A1 from the published pan-cancer reference set (Krasnov et al., 2019), so the script's panel output and the paper's panel are deliberately different objects.
- Steps 01 to 04 (download, matching, preprocessing, model fit) were written from the pipeline that produced `results/` and follow the file formats the analysis reads. They have not been re-run end to end on a clean machine. Step 05, the analysis, is the script that produced the reported results.

## Repository layout

```
.
├── run_all.R                                   one entry point, steps 01 to 05
├── config.R                                    every setting the pipeline uses
├── dependencies.R                              package list and installer
├── R/
│   └── utils.R                                 root detection, logging, guards
├── preprocessing/
│   ├── 01_download_tcga.R                      TCGA download from the GDC
│   ├── 02_match_patients.R                     sample selection and patient matching
│   ├── 03_preprocess_multiomics.R              the four MOFA views
│   └── 04_fit_mofa.R                           MOFA fit and the factor survival screen
├── scripts/
│   └── fetch_public_data.R                     GDSC2 and METABRIC downloads
├── analysis/
│   └── signature_scoring_and_drug_response.R   the analysis, in four parts
├── data/README.md                              what each input is
├── results/README.md                           every table the pipeline writes
├── sessionInfo.txt                             written by every run
├── .gitignore
└── README.md
```

## Run

Install the packages once, then run the pipeline:

```sh
Rscript dependencies.R     # installs what is missing, prints the versions it found
Rscript run_all.R          # download, preprocess, fit, analyse
```

`run_all.R` takes a few switches:

```sh
Rscript run_all.R --from 03       # start at step 03 and go on
Rscript run_all.R --only 05       # the analysis only
Rscript run_all.R --no-analysis   # data and model only
Rscript run_all.R --refit         # refit MOFA even though the model exists
```

In RStudio, open `run_all.R` and source it. Nothing in the pipeline prompts for input: the working directory is resolved from the repository itself, the settings are in `config.R`, and the downloads are done by the scripts.

| Step | File | What it does | Writes |
| --- | --- | --- | --- |
| 01 | `preprocessing/01_download_tcga.R` | Downloads TCGA RNA, methylation, copy number, mutation and clinical data for each cohort, then GDSC2 and METABRIC | `raw/`, `gdsc/`, `brca_metabric/` |
| 02 | `preprocessing/02_match_patients.R` | Keeps primary tumour samples, one per patient, and matches patients across the four layers | `processed/` |
| 03 | `preprocessing/03_preprocess_multiomics.R` | Builds the four MOFA views: log2 CPM RNA, methylation M-values, gene-level copy number, binary mutations, each centred inside its tumour type | `preprocessed/mofa_input.rds`, `preprocessed/meta.rds`, `results/preprocessing_qc.csv` |
| 04 | `preprocessing/04_fit_mofa.R` | Fits MOFA2 with one group per tumour type and screens the factors against survival | `results/mofa_model.hdf5`, `results/factor_survival_cox.csv` |
| 05 | `analysis/signature_scoring_and_drug_response.R` | The analysis itself, in four parts | every other table in `results/` |

Each step keeps work that already exists: a downloaded file, a matched cohort, a fitted model. `FORCE_DOWNLOAD` and `REFIT_MOFA` in `config.R` override that. Every run writes `logs/run_<timestamp>.log` and refreshes `sessionInfo.txt`.

### Downloads

`scripts/fetch_public_data.R` fetches the two datasets the analysis reads from disk. GDSC2 comes from the oncoPredict OSF project (`https://osf.io/c6tfx/`): the script asks the OSF API what the project holds, downloads the single archive it publishes, and extracts only the two GDSC2 training files, about 100 MB out of the archive's 686 MB. METABRIC comes from the cBioPortal data hub as `brca_metabric.tar.gz`, and the script keeps only the two files the analysis reads. GSE25055 is downloaded by GEOquery inside the analysis.

Set `DOWNLOAD_METABRIC <- FALSE` in `config.R` for a run without the external breast validation; the analysis then skips it and prints a message.

### Versions

`renv` pins the library. When `renv.lock` exists, every run restores from it first. When it does not, the first run snapshots the library that worked into `renv.lock`, and that file belongs in the repository. `sessionInfo.txt` records the R version, platform and package versions of the last run. Both are controlled by `USE_RENV` in `config.R`.

## What the analysis does

Four parts, run in order. Each part clears the global environment down to the settings it needs (`clean_session()`), so the script runs from the top or part by part.

### Part 1: candidate genes from the MOFA factors

- Keeps the factors whose Cox FDR is below 0.05 and that draw at least 70% of their variance from the RNA view.
- Takes the 50 genes with the largest absolute weight per factor.
- Tests each gene against overall survival in a Cox model stratified by tumour type.
- Drops genes with more than 20% zero counts in any cohort.
- Writes `results/candidate_genes.csv` with weights, hazard ratios, FDR and a `passes` flag.

### Part 2: mutations, copy number, signatures, drugs, targets

- Mutations: driver candidates, mutation-survival links, hypermutated subgroups (two-cluster split on log mutation count per cohort), tumour mutation burden, and expression or methylation differences in hypermutated tumours.
- Copy number: amplifications of 3-fold or more, deletions, whether each drives its own RNA, and a copy-number instability score (fraction of genes away from ploidy) tested against survival.
- Signatures: GSEA of every factor against Hallmark and Reactome gene sets, variance explained per view, signature sizes from 10 to 100 genes scored by concordance index, and time-dependent AUC at 3 and 5 years.
- Survival: pooled and per-tumour Cox models for the signatures, a heterogeneity test across tumours, and a comparison of factor-only, signature-only and combined models by AIC.
- External validation: METABRIC for BRCA, when that folder is present.
- Drug response: oncoPredict per cohort from GDSC2, correlation between predicted response and signature scores, the genes that track predicted response, the 10 drugs with the strongest association, and pairwise correlations between those drugs.
- Targets and panel: genes ranked by how many independent criteria they satisfy, reference genes chosen for high expression and lowest variance across the three cohorts (`N_REF`, five by default), and a qPCR panel assembled from those lists (`PANEL_N` genes per role). The panel reported in the paper uses three reference genes: CIAO1 and HNRNPL from this selection, and SF3A1 from the published pan-cancer reference set (Krasnov et al., 2019).
- Patient table: factor scores, signature scores, mutation burden, copy-number instability and predicted drug response, one row per patient.
- Saves the working objects to `results/analysis_objects.RData`.

### Part 3: predicted response against real response

GSE25055, a breast cohort treated with neoadjuvant taxane and anthracycline. Compares predicted response with pathological complete response, reports AUC with confidence intervals, then repeats the test adjusted for oestrogen receptor status, because ER drives both response and the expression signature.

### Part 4: methylation markers

Annotates the strongest methylation markers from the model against the Illumina 450K hg19 manifest: gene, gene region, relation to CpG island, regulatory feature, and whether the gene also appears in the RNA signature.

## Inputs and outputs

Steps 01 to 04 produce every input the analysis reads. `data/README.md` lists each file, its format and where it comes from; `results/README.md` describes each table and the question it answers.

No data file is committed here. `raw/`, `processed/`, `preprocessed/`, `gdsc/` and `brca_metabric/` are all in `.gitignore`.

## Settings

`config.R` holds the pipeline settings: cohorts, folders, the RNA, methylation, copy-number and mutation filters, the MOFA views, likelihoods and number of factors, the seed, and the run switches. The analysis keeps its own analysis settings at the top of each part (`RNA_MIN_SHARE`, `FDR_CUT`, `SIG_SIZES`, `N_TOP`, `PANEL_N`, `DRUG_SOURCE`, `RESPONSE_GSE`, `RESPONSE_DRUGS` and others).

The random seed is 2026.

## Data sources

| Data | Source |
| --- | --- |
| TCGA BRCA, LUAD, COAD | Genomic Data Commons, TCGA PanCancer Atlas |
| METABRIC | cBioPortal, METABRIC breast cancer cohort |
| GSE25055 | GEO, breast neoadjuvant chemotherapy cohort |
| GDSC2 | Genomics of Drug Sensitivity in Cancer, release 2 (oncoPredict training set) |
| Illumina 450K annotation | Bioconductor, IlluminaHumanMethylation450kanno.ilmn12.hg19 |
