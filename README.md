# Case Study 6: Precision Medicine and Pharmacogenomics Platform

Analysis code for a cancer precision-medicine case study across three TCGA cohorts: breast invasive carcinoma (BRCA), lung adenocarcinoma (LUAD) and colon adenocarcinoma (COAD).

A MOFA2 factor model summarises the multi-omics data of each cohort into latent factors. The script turns those factors into candidate gene signatures, tests them against survival, mutation and copy-number data, predicts drug response with oncoPredict, checks the signatures in external cohorts, and builds the gene lists behind the qPCR panel and the methylation follow-up.

## Scope and status

- Every analysis runs on public data: TCGA, METABRIC and GSE25055.
- The tables in `results/` are computational outputs. No wet-lab experiment was performed for this study.
- The experimental work described in the full version of the report (Western blot, IHC, flow cytometry, ChIP-seq, qPCR) is a set of proposed protocols, not results. The paper itself reports the computational analysis only.
- Predicted drug response is a model estimate trained on GDSC2, not a measured sensitivity.
- `results/qpcr_panel.csv` is the discovery panel: `N_REF` reference genes chosen from the data and `PANEL_N` genes per role. It is not the manuscript's panel. The paper reports a curated panel of 38 genes in eight groups whose three reference genes are CIAO1 and HNRNPL from this selection plus SF3A1 from the published pan-cancer reference set (Krasnov et al., 2019), so the script's panel output and the paper's panel are deliberately different objects.

## Repository layout

```
.
├── analysis/
│   └── signature_scoring_and_drug_response.R   the pipeline, in four parts
├── data/
│   └── README.md                               required inputs and where each comes from
├── results/
│   └── README.md                               every table the script writes
├── .gitignore
└── README.md
```

The script reads and writes relative to the working directory, so run it with the working directory set to the repository root. See [Run](#run).

## What the script does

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

## Inputs

The script needs objects produced by an earlier preprocessing step that is not part of this repository: the MOFA input matrices, patient metadata, the matched TCGA matrices and the fitted MOFA model. `data/README.md` lists every required file, the format it must be in, and where it comes from. One cohort is downloaded at run time by GEOquery (GSE25055).

No data files are committed here.

## Outputs

`results/README.md` describes each table the script writes and the question it answers. The script also writes `results/analysis_objects.RData`, which holds the intermediate objects reused inside Part 2.

## Run

1. R with Bioconductor and these packages: MOFA2, SummarizedExperiment, matrixStats, edgeR, survival, timeROC, clusterProfiler, msigdbr, dplyr, tidyr, GEOquery, Biobase, oncoPredict, minfi, IlluminaHumanMethylation450kanno.ilmn12.hg19. Part 4 installs the last two if they are missing.
2. Put the input folders at the repository root, as `data/README.md` describes.
3. Open `analysis/signature_scoring_and_drug_response.R`. The first line is `setwd(choose.dir())`: the script asks for a folder and makes it the working directory. Choose the repository root, so `results/`, `preprocessed/`, `processed/`, `brca_metabric/` and `gdsc/` resolve.
4. Run the whole file, or one part at a time. Settings sit at the top of each part: `RNA_MIN_SHARE`, `FDR_CUT`, `SIG_SIZES`, `N_TOP`, `PANEL_N`, `DRUG_SOURCE`, `RESPONSE_GSE`, `RESPONSE_DRUGS` and others.
5. The oncoPredict step is resumable: existing `results/oncopredict_<tumour>.csv` files are kept and only missing cohorts are recomputed. Part 3 needs internet access for GEOquery.

The random seed is 2026.

## Data sources

| Data | Source |
| --- | --- |
| TCGA BRCA, LUAD, COAD | Genomic Data Commons, TCGA PanCancer Atlas |
| METABRIC | cBioPortal, METABRIC breast cancer cohort |
| GSE25055 | GEO, breast neoadjuvant chemotherapy cohort |
| GDSC2 | Genomics of Drug Sensitivity in Cancer, release 2 (oncoPredict training set) |
| Illumina 450K annotation | Bioconductor, IlluminaHumanMethylation450kanno.ilmn12.hg19 |

