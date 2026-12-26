# Results

The repository ships this description only; the tables are produced when the pipeline runs against the inputs listed in `../data/README.md`. Most are written by `analysis/signature_scoring_and_drug_response.R`; the two in the first table come earlier, from `preprocessing/`.

`<T>` stands for a tumour type: `BRCA`, `LUAD` or `COAD`.

## Before the analysis

| File | What it answers |
| --- | --- |
| `preprocessing_qc.csv` | Samples and features per view and tumour type, written by step 03. |
| `factor_survival_cox.csv` | Cox model per MOFA factor against overall survival, with `FDR`. The analysis keeps the factors below 0.05. |

## Part 1

| File | What it answers |
| --- | --- |
| `candidate_genes.csv` | Genes with the largest weight per factor, with gene-level hazard ratio, FDR and zero-count fraction. `passes` marks the genes that clear both the survival and the expression filters. |

## Part 2: mutations and copy number

| File | What it answers |
| --- | --- |
| `candidate_driver_mutations.csv` | Recurrent non-silent mutations per tumour type. |
| `candidate_driver_survival.csv` | Survival difference between mutated and unmutated patients for each candidate driver. |
| `tmb_per_patient.csv` | Non-silent mutation count, log count and the hypermutated flag per patient. |
| `hypermutated_differences.csv` | RNA and methylation features that differ between hypermutated and the rest. |
| `cnv_candidate_amplified.csv` | Genes amplified three-fold or more, with whether the amplification drives RNA. |
| `cnv_candidate_deleted.csv` | Genes deleted, with whether the deletion drives RNA. |

## Part 2: signatures and survival

| File | What it answers |
| --- | --- |
| `factor_gsea.csv` | Hallmark and Reactome enrichment for every factor. |
| `factor_labels.csv` | Best enriched term per factor, used to name the signatures. |
| `variance_explained_by_view.csv` | Share of each factor's variance carried by each view. |
| `factor_weight_correlation.csv` | Correlation between factor weight profiles. |
| `signature_size_selection.csv` | Concordance index for signature sizes from 10 to 100 genes. |
| `signature_genes_Factor<k>.csv` | The chosen gene set for factor k. |
| `signature_performance.csv` | Performance of the chosen signatures. |
| `signature_cox_pooled.csv` | Signature scores against survival across all patients. |
| `signature_cox_per_tumor.csv` | The same model fitted inside each tumour type. |
| `signature_heterogeneity.csv` | Test of whether the effect differs between tumour types. |
| `signature_time_auc.csv` | Time-dependent AUC at 3 and 5 years. |
| `signature_model_comparison.csv` | Factor-only, signature-only and combined models compared by AIC. |
| `signature_external_validation.csv` | Signature survival in METABRIC, when available. |

## Part 2: drug response

| File | What it answers |
| --- | --- |
| `oncopredict_<T>.csv` | Predicted drug response per patient and drug, from oncoPredict with GDSC2. Written once per cohort and reused. |
| `drug_vs_signature_correlation.csv` | Correlation between predicted response and signature scores. |
| `drug_response_genes.csv` | Genes whose expression tracks predicted response, before and after removing the signature. |
| `driver_vs_drug_response.csv` | Candidate driver mutations against predicted drug response. |
| `drug_pairs.csv` | Pairwise correlation between predicted responses for the top drugs. |

## Part 2: targets, panel and patient table

| File | What it answers |
| --- | --- |
| `target_ranking.csv` | Genes ranked by how many independent evidence types point at them. |
| `signature_genes.csv` | All signature genes with factor, weight and signature label. |
| `leading_edge_genes.csv` | Leading-edge genes of the top enriched pathway per factor. |
| `qpcr_panel.csv` | The genes proposed for the qPCR panel, `PANEL_N` per role, with the evidence behind each. The panel reported in the paper uses three reference genes: CIAO1 and HNRNPL from the reference-gene selection, and SF3A1 from the published pan-cancer reference set (Krasnov et al., 2019). |
| `gene_survival_by_tumor.csv` | Per-gene hazard ratios per tumour type, with a consistency flag across tumours. |
| `methylation_markers.csv` | CpGs with the largest weight per signature factor. |
| `patient_table.csv` | One row per patient: factor scores, signature scores, mutation burden, copy-number instability, predicted drug response. |
| `analysis_objects.RData` | Working objects reused inside Part 2. Not a result in itself. |

## Part 3

| File | What it answers |
| --- | --- |
| `response_validation_GSE25055.csv` | Predicted response against pathological complete response in GSE25055, with AUC and confidence interval. |
| `response_validation_GSE25055_ER_adjusted.csv` | The same test adjusted for oestrogen receptor status. |

## Part 4

| File | What it answers |
| --- | --- |
| `methylation_markers_annotated.csv` | The Part 2 methylation markers with gene, region, island relation, regulatory feature and a flag for genes that are also in the RNA signature. |

