# LASSO-based prognostic model for resected non-small cell lung cancer

Analysis code for "Development and External Validation of a LASSO-based Machine Learning Model for Predicting
Postoperative Prognosis of Non-Small Cell Lung Cancer".

Cox-LASSO models for recurrence-free survival (RFS) and overall survival (OS) are developed in one cohort and validated
in the other (KCC, Kyushu Cancer Center; KUH, Kyushu University Hospital); the cohorts are then swapped.

**No patient data are included in this repository.** Data are available from the corresponding author upon reasonable request.

## Primary analysis

- 25 explanatory variables. Adjuvant chemotherapy is not included, because it is given after the intended time of prediction.
- Imputation (MICE, 10 datasets) uses the explanatory variables only, not the outcomes. The imputation models are estimated
  in the development cohort only and are re-estimated within each cross-validation training fold.
- Lambda maximizes the 10-fold cross-validated C-index. Predictions are averaged over the 10 imputed datasets.
- S(5) = S0(5)^exp(prognostic index). S0(5) is the Breslow estimate in the development cohort and is applied to the
  validation cohort without modification.

Sensitivity analyses: imputation models that also include the outcome of the training rows (event indicator and
Nelson-Aalen cumulative hazard; outcomes of validation rows and held-out folds are masked); adjuvant chemotherapy added; indicator variables for surgical procedure and histological type;
and the model of the original submission (single imputation of the pooled cohorts with the outcomes included).

## Scripts

| Script | Content |
|---|---|
| `R/00_common.R` | Settings and shared functions |
| `R/01_fit_models.R` | Imputation, cross-validation, model fitting, sensitivity analyses |
| `R/02_bootstrap_auc.R` | 5-year time-dependent AUCs, 95% CIs, comparison with p-Stage |
| `R/03_calibration_groups.R` | External calibration, predicted-probability groups, reclassification |
| `R/04_decision_curve.R` | Decision curve analysis |
| `R/05_figures.R` | Figures |

## Running

R 4.6.1 with survival 3.8.6, glmnet 5.0, mice 3.19.0 and survivalROC 1.0.3.1.

```sh
DATA_DIR=/path/to/data OUT_DIR=/path/to/output sh run_all.sh
```

`DATA_DIR` must contain two files:

1. `analysis_dataset.rds`: data frame with one row per patient, missing values as `NA`.
2. `original_model.rds`: list with `imputed` (the completed dataset of the original submission, same rows and variable names)
   and `coef` (`coef$KCC$RFS` etc., named vectors of the original coefficients). Used only for the sensitivity analysis.

| Column | Definition |
|---|---|
| `site` | KCC or KUH |
| `age`, `BMI`, `PYI` | years; kg/m2; pack-year index |
| `sex` | 0, female; 1, male |
| `SUV` | SUV-max |
| `pFVC`, `pFEV1`, `FEV1r` | %FVC; %FEV1.0; FEV1.0/FVC (%) |
| `proc` | 0, wedge resection; 1, segmentectomy; 2, lobectomy; 3, bilobectomy; 4, pneumonectomy |
| `pl`, `ly`, `v` | pleural, lymphatic, vascular invasion (0, absent; 1, present) |
| `inv`, `tot` | invasive and total tumor size (mm) |
| `pN` | 0, N0; 1, N1; 2, N2 |
| `hist` | 1, adenocarcinoma; 2, squamous cell carcinoma; 3, other |
| `Alb`, `CRP`, `Hb`, `Plt` | g/dL; mg/L; g/dL; x10^3/uL |
| `WBC`, `Neut`, `Lymp` | /uL |
| `CYFRA`, `CEA` | ng/mL |
| `adj` | adjuvant chemotherapy: 0, none; 1, UFT; 2, platinum doublet; 3, S-1; 4, gefitinib |
| `pstage` | 1, IA1; 2, IA2; 3, IA3; 4, IB; 5, IIA; 6, IIB; 7, IIIA |
| `rfs_d`, `os_d` | follow-up time (days) |
| `rfs5`, `os5` | 1, event within 5 years; 0, otherwise |
