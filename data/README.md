# Data

Nothing in this folder is committed. It documents the inputs the script expects and where each one comes from.

The script reads everything relative to the working directory, which is the repository root. The folders below therefore sit at the repository root, next to `analysis/`, `data/` and `results/`.

## Produced by the preprocessing step (not in this repository)

| Path | What it is |
| --- | --- |
| `preprocessed/mofa_input.rds` | Named list of the matrices used to fit the MOFA model, one element per view and tumour type. The RNA view is `rna`, the methylation view is `meth`. |
| `preprocessed/meta.rds` | One row per patient: `patient`, `tumor`, `os_time`, `os_event`, plus the clinical columns used in the patient table. |
| `processed/matched_patient_ids.rds` | Named list of matched patient IDs per tumour type, used for cohort sizes. |
| `processed/TCGA-<T>_rna_matched.rds` | `SummarizedExperiment` of gene-level RNA counts for the matched patients, assay `unstranded`, with `gene_name` and `gene_type` in `rowData`. |
| `processed/TCGA-<T>_mut_matched.rds` | MAF table for the matched patients: `Tumor_Sample_Barcode`, `Hugo_Symbol`, `Variant_Classification`, `Chromosome`, `Start_Position`, alleles. |
| `processed/TCGA-<T>_cnv_matched.rds` | Copy-number matrix for the matched patients, genes by samples. |
| `processed/TCGA-<T>_clinical.rds` | Clinical table for the matched patients. |
| `results/mofa_model.hdf5` | Fitted MOFA2 model with the `rna` and `meth` views. |
| `results/factor_survival_cox.csv` | Factor survival screen: one row per factor with the Cox result and `FDR`. |

`<T>` is one of `BRCA`, `LUAD`, `COAD`.

## Public data to download

| Data | Where it goes | Source |
| --- | --- | --- |
| GDSC2 training set, `GDSC2_Expr*.rds` and `GDSC2_Res*.rds` | a `gdsc/` folder; the script searches for them recursively from the working directory | oncoPredict GDSC2 training data, https://osf.io/c6tfx/ |
| METABRIC expression and clinical, `data_mrna_illumina_microarray.txt` and `data_clinical_patient.txt` | `brca_metabric/` | cBioPortal, METABRIC breast cancer study |
| GSE39582 | downloaded at run time | GEO, colon cancer cohort |
| GSE25055 | downloaded at run time | GEO, breast neoadjuvant chemotherapy cohort |

METABRIC is optional. Without `brca_metabric/`, the external BRCA validation is skipped and the script prints a message.

## How the TCGA inputs were made

TCGA data were downloaded from the Genomic Data Commons and matched across RNA, mutation, copy number and clinical tables outside this repository. The script assumes the matching is already done: every `*_matched` file must describe the same patients for a given tumour type, and `matched_patient_ids.rds` must list those patients.
