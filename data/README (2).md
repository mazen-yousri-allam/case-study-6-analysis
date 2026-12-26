# Data

Nothing in this folder is committed. It documents the inputs the pipeline reads, the format each one is in, and where it comes from.

Everything is read relative to the working directory, which is the repository root. The folders below therefore sit at the repository root, next to `analysis/`, `data/` and `results/`.

## Produced by steps 01 to 04

`run_all.R` writes these. Run the whole pipeline, or the single step named in the last column, and they appear.

| Path | What it is | Written by |
| --- | --- | --- |
| `preprocessed/mofa_input.rds` | Named list of the matrices used to fit the MOFA model: one element per view (`rna`, `meth`, `cnv`, `mut`), and inside each one a matrix per tumour type, features in rows and patient barcodes in columns. | step 03 |
| `preprocessed/meta.rds` | One row per patient: `patient`, `tumor`, `os_time`, `os_event`, `age_at_index`, `gender`, `stage`. | step 02 |
| `processed/matched_patient_ids.rds` | Named list of matched patient IDs per tumour type, names `TCGA-BRCA`, `TCGA-LUAD`, `TCGA-COAD`. | step 02 |
| `processed/TCGA-<T>_rna_matched.rds` | `SummarizedExperiment` of gene-level RNA counts for the matched patients, assay `unstranded`, with `gene_name` and `gene_type` in `rowData`. | step 02 |
| `processed/TCGA-<T>_meth_matched.rds` | `SummarizedExperiment` of Illumina 450K beta values for the matched patients, assay `Beta`. | step 02 |
| `processed/TCGA-<T>_cnv_matched.rds` | `SummarizedExperiment` of gene-level copy number for the matched patients, assay `copy_number`, `gene_name` in `rowData`. | step 02 |
| `processed/TCGA-<T>_mut_matched.rds` | MAF table for the matched patients: `Tumor_Sample_Barcode`, `Hugo_Symbol`, `Variant_Classification`, `Chromosome`, `Start_Position`, alleles. | step 02 |
| `processed/TCGA-<T>_clinical.rds` | Clinical table for the matched patients: `submitter_id`, `age_at_diagnosis`, `ajcc_pathologic_stage`, `vital_status`, `days_to_death`, `days_to_last_follow_up`. | step 02 |
| `results/mofa_model.hdf5` | Fitted MOFA2 model with the `rna`, `meth`, `cnv` and `mut` views, one group per tumour type. | step 04 |
| `results/factor_survival_cox.csv` | Factor survival screen: one row per factor with the Cox result and `FDR`. | step 04 |

`<T>` is one of `BRCA`, `LUAD`, `COAD`. Every object is keyed by the 12-character patient barcode (`TCGA-XX-XXXX`), so any two of them join on their columns.

## Public data

| Data | Where it goes | Source | Fetched by |
| --- | --- | --- | --- |
| TCGA RNA, methylation, copy number, mutation and clinical | `raw/` | Genomic Data Commons, TCGA PanCancer Atlas | `preprocessing/01_download_tcga.R` |
| GDSC2 training set, `GDSC2_Expr*.rds` and `GDSC2_Res*.rds` | `gdsc/`; the analysis searches for them recursively from the working directory | oncoPredict GDSC2 training data, https://osf.io/c6tfx/ | `scripts/fetch_public_data.R` |
| METABRIC expression and clinical, `data_mrna_illumina_microarray.txt` and `data_clinical_patient.txt` | `brca_metabric/` | cBioPortal, METABRIC breast cancer study | `scripts/fetch_public_data.R` |
| GSE25055 | downloaded at run time | GEO, breast neoadjuvant chemotherapy cohort | GEOquery, inside the analysis |

METABRIC is optional. Without `brca_metabric/`, the external BRCA validation is skipped and the script prints a message.

## How the matched TCGA inputs are made

Step 01 downloads each layer for each cohort with TCGAbiolinks and caches the prepared object under `raw/`. Step 02 keeps primary tumour samples (`01`, `03`, `06`), takes one sample per patient, keeps the patients present in all four layers, and rewrites every object with the patient barcode as its column name. A cohort that is missing a layer is skipped with a warning rather than half-processed.
