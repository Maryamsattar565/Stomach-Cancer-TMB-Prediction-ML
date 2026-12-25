# Predicting Tumor Mutational Burden from Gene Expression in Stomach Adenocarcinoma (TCGA-STAD)

Machine learning pipeline that predicts tumor mutational burden (TMB,
nonsynonymous mutations/Mb) from genomic and transcriptomic profiling data
(RSEM-normalized gene expression) plus clinical covariates, using data from
the [Stomach Adenocarcinoma (TCGA, PanCancer Atlas)](https://www.cbioportal.org/study?id=stad_tcga_pan_can_atlas_2018)
study (TCGA, *Cell* 2018).

## Why this matters 

TMB is a clinically used biomarker for immune checkpoint inhibitor response, but measuring it directly needs whole-exome or large-panel sequencing. If gene expression could approximate TMB, it could be estimated from data generated for other purposes. This project is an exploratory attempt at that idea, not a validated clinical tool.

## Data

Source: [Stomach Adenocarcinoma (TCGA, PanCancer Atlas)](https://www.cbioportal.org/study?id=stad_tcga_pan_can_atlas_2018), TCGA, *Cell* 2018, accessed via cBioPortal.

**Raw data files are not included in this repository** (size and data-use terms). To reproduce, download the study from cBioPortal and place these files in the working folder:

| File | Description |
|---|---|
| `data_clinical_patient.txt` | Patient-level clinical annotations |
| `data_clinical_sample.txt` | Sample-level annotations, incl. `TMB_NONSYNONYMOUS` (target) |
| `data_mrna_seq_v2_rsem.txt` | RSEM-normalized gene expression, genes x samples |

These are merged into one table of 412 samples x 20,567 columns (`STOMACH_MERGED_DATA_NEW.csv`) by the merge step in the notebook.

## Methods

1. **Target:** `TMB_NONSYNONYMOUS`. Rows with a missing target are dropped, the script checks for negative or constant values, and the target is `log1p`-transformed for training. Predictions are back-transformed with `expm1` to report results in mut/Mb.
2. **Identifier columns** (patient/sample IDs and unnamed index columns) are dropped.
3. **Leakage control:** columns whose names match summary-metric keywords are removed, because they describe or are derived from the mutation-calling pipeline that produces TMB itself. The keywords cover mutation counts, TMB, MSIsensor/MANTIS scores, hypermutation and molecular subtype. In the notebook run this removed `MSI_SCORE_MANTIS`, `MSI_SENSOR_SCORE` and `SUBTYPE`.
4. **Train/test split:** 80/20 (`random_state=42`), giving 329 training and 83 test samples.
5. **Preprocessing** (inside a scikit-learn `ColumnTransformer`, fit on training folds only): median imputation + `log1p` for numeric features; most-frequent imputation + one-hot encoding for categorical features.
6. **Feature selection:** `VarianceThreshold` then `SelectKBest(f_regression)`, with the threshold and `k` tuned in the search.
7. **Models:** Elastic Net (with a `StandardScaler` step), Random Forest and XGBoost, each tuned with `RandomizedSearchCV` (10 iterations, 3-fold CV, scored on R-squared).
8. **Evaluation:** 3-fold CV on the training set, plus the held-out 20% test set, reported on both the log scale and the original mut/Mb scale.
9. **Interpretation:** permutation importance for the best model (Elastic Net). It is computed on the test data after preprocessing and feature selection, using the final fitted model and the selected features only (up to 500).

## Results

3-fold cross-validation (training set), log-scale TMB:

| Model | CV R-squared (mean of 3 folds) |
|---|---|
| Elastic Net | 0.627 |
| XGBoost | 0.632 |
| Random Forest | 0.596 |

Held-out test set (20%, n = 83):

| Model | Test R-squared (log) | Test RMSE (log) | Test R-squared (mut/Mb) | Test RMSE (mut/Mb) | Test MAE (mut/Mb) |
|---|---|---|---|---|---|
| **Elastic Net** | **0.764** | **0.525** | **0.675** | **16.11** | **6.33** |
| XGBoost | 0.751 | 0.539 | 0.460 | 20.76 | 7.03 |
| Random Forest | 0.722 | 0.570 | 0.435 | 21.24 | 8.03 |

Elastic Net had the best test results on every metric, on both scales. XGBoost had a slightly higher CV score (0.632 vs 0.627), but Elastic Net was clearly better on the held-out test set.

Best Elastic Net settings: `alpha ~ 0.464`, `l1_ratio = 0.05` (mostly ridge-like), `select_kbest__k = 500`, `variance__threshold = 1e-5`.

### Top permutation-importance features (Elastic Net, test set)

| Rank | Gene | Mean decrease in test R-squared |
|---|---|---|
| 1 | MLH1 | 0.0355 |
| 2 | EFNA3 | 0.0256 |
| 3 | HOXA9 | 0.0204 |
| 4 | MSH4 | 0.0190 |
| 5 | RNF160 | 0.0142 |
| 6 | EPM2AIP1 | 0.0142 |
| 7 | GTF2A2 | 0.0138 |
| 8 | SMAP1 | 0.0127 |
| 9 | FUT10 | 0.0124 |
| 10 | HPSE | 0.0103 |

No single gene dominates; importance spreads across many features. Two of the top four genes (`MLH1`, `MSH4`) are DNA mismatch-repair genes, and loss of mismatch repair is a known cause of hypermutation, which makes the signal biologically plausible.

### Figures

| File | Description |
|---|---|
| `Model_comparison_1.png` | Test R-squared and RMSE by model |
| `observed_VS_predicted_2.png` | Observed vs. predicted log1p(TMB), best model |
| `Permutation_Importance_3.png` | Top 20 permutation-importance features |

## Limitations

- **Small test set (n = 83):** the gaps between models are suggestive, not statistically conclusive, and no independent cohort was used for validation.
- **Real-scale predictions are less reliable than log-scale ones:** real-scale R-squared (0.44 to 0.68) varies more between models than log-scale R-squared (0.72 to 0.76), because the log transform reduces the influence of a few hypermutated outliers.
- **Not precise enough for exact mutation counts:** the best real-scale RMSE (16.1 mut/Mb) is large compared with typical non-hypermutated TMB values, so the model is better for ranking samples (low vs. high TMB) than for predicting an exact value.
- **Permutation importance** is computed on the features that survived selection, and is shown for one random split, so the gene ranking may change with a different split.
- **Learning project:** results come from a single run of one pipeline and have not been peer reviewed.

## Workflow

```



  ┌─────────────────────────────┐   ┌─────────────────────────────┐   ┌─────────────────────────────┐
  │ data_clinical_patient.txt   │   │  data_clinical_sample.txt   │   │ data_mrna_seq_v2_rsem.txt   │
  │   (Patient Demographics)    │   │      (Sample Metadata)      │   │   (RNA-Seq Expression)      │
  └──────────────┬──────────────┘   └──────────────┬──────────────┘   └──────────────┬──────────────┘
                 │                                 │                                 │
                 └────────────────┬────────────────┘                                 │
                                  ▼                                                  │
                       Clinical Data Merge                                           │
                     (Primary Key: PATIENT_ID)                                       │
                                  │                                                  │
                                  │                                                  ▼
                                  │                                      Clean mRNA Matrix
                                  │                                  (Drop Duplicate Hugo_Symbols
                                  │                                   & Transpose Genes to Cols)
                                  │                                                  │
                                  └────────────────────────┬─────────────────────────┘
                                                           │
                                                           ▼
                                                [ INNER JOIN MERGE ]
                                           Match Patient IDs Across Datasets
                                                           │
                                                           ▼
                                            STOMACH_MERGED_DATA_NEW.csv
                                            (412 Samples x 20,567 Features)
                                                           │
                                                           ▼
                                             Target Variable Definition
                                     y = log1p(TMB_NONSYNONYMOUS) [np.log1p]
                                                           │
                                                           ▼
                                              Target Leakage Prevention
                                       (Drop MSI_SCORE_MANTIS, MSI_SENSOR_SCORE,
                                           SUBTYPE, IDs, and Raw Targets)
                                                           │
                                                           ▼
                                               Leak-Free Data Split
                                        (80% Train: N=329 | 20% Test: N=83)
                                                           │
                                                           ▼
                                             ML Preprocessing Pipeline
                                    ┌──────────────────────────────────────┐
                                    │ • Median/Mode Imputation            │
                                    │ • One-Hot Encoding (Categoricals)    │
                                    │ • VarianceThreshold Filtering        │
                                    │ • SelectKBest (f_regression)         │
                                    └──────────────────┬───────────────────┘
                                                       │
                                                       ▼
                                      Hyperparameter Tuning & 3-Fold CV
                                           (RandomizedSearchCV)
                                  ┌────────────────────┼────────────────────┐
                                  ▼                    ▼                    ▼
                             Elastic Net          XGBoost            Random Forest
                           (CV R² = 0.627)      (CV R² = 0.632)     (CV R² = 0.596)
                                  │                    │                    │
                                  └────────────────────┼────────────────────┘
                                                       │
                                                       ▼
                                     Final Evaluation on Hold-out Test Set
                                        (Winner: Elastic Net | Test R² = 0.764)
                                                       │
                            ┌──────────────────────────┼──────────────────────────┐
                            ▼                          ▼                          ▼
                   Permutation Importance      Visualizations Generated     Exported Artifacts
                  (Top Predictive Genes)      (Scatter Plots & Bar Charts) (Results & Parameter CSVs)

====================================================================================================
Raw TCGA files (clinical patient, clinical sample, mRNA-seq RSEM)
        │
        ▼
Merge on sample ID → wide table (412 samples × ~20,500 features)
        │
        ▼
Drop identifiers + leakage columns (MSI scores, SUBTYPE)
        │
        ▼
Train/test split (80/20) → log1p(TMB) target
        │
        ▼
ColumnTransformer: impute + log1p (numeric) / impute + one-hot (categorical)
        │
        ▼
VarianceThreshold → SelectKBest(f_regression)
        │
        ▼
RandomizedSearchCV over Elastic Net / Random Forest / XGBoost (3-fold CV)
        │
        ▼
Evaluate on held-out test set (log scale + back-transformed mut/Mb scale)
        │
        ▼
Permutation importance (final model, on the selected test features)
        │
        ▼
Export results, plots, and best hyperparameters
```

## Reproducing

This pipeline was developed and run in Google Colab.

1. Download the three data files from cBioPortal (see Data).
2. Run the merge step to create `STOMACH_MERGED_DATA_NEW.csv`.
3. Run the modelling script/notebook. It reads the merged file (default path `/content/STOMACH_MERGED_DATA_NEW.csv`, so change it if you run locally).
4. Install dependencies with `pip install -r requirements.txt`.
5. Run all cells to train the models and regenerate the results and figures.

## Output files

| File | Contents |
|---|---|
| `stomachTMB_Test_Results.csv` | Hold-out test metrics per model |
| `stomachTMB_CV_Results.csv` | Per-fold cross-validation metrics |
| `stomachTMB_Permutation_Importance.csv` | Permutation importance for the selected features |
| `stomachTMB_best_Parameters.csv` | Best hyperparameters per model |

## Planned next steps
- [ ] Repeat the train/test split with several random seeds and report a confidence interval on R-squared.
- [ ] Try an external gastric cancer cohort for validation, if one is available.

## Data source / citation

[Stomach Adenocarcinoma (TCGA, PanCancer Atlas)](https://www.cbioportal.org/study?id=stad_tcga_pan_can_atlas_2018), TCGA, *Cell* 2018, accessed via [cBioPortal](https://www.cbioportal.org). Please cite the TCGA Research Network and cBioPortal (Cerami et al. 2012; Gao et al. 2013) when using this analysis.

## License

MIT License

Copyright (c) 2026 Maryamsattar565
