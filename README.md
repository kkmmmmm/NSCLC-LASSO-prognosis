# LASSO-based prognostic model for resected non-small cell lung cancer

Analysis code for "Development and External Validation of a LASSO-based Machine Learning Model for Predicting
Postoperative Prognosis of Non-Small Cell Lung Cancer".

Cox-LASSO models for recurrence-free survival (RFS) and overall survival (OS) are developed in the Kyushu Cancer Center (KCC)
cohort and validated in the Kyushu University Hospital (KUH) cohort. As an exploratory analysis, the cohorts are then swapped.

**No patient data are included in this repository.** Data are available from the corresponding author upon reasonable request.

## Primary analysis

- 25 explanatory variables. Adjuvant chemotherapy is not included, because it is given after the intended time of prediction.
- Imputation (MICE, 10 datasets) uses the explanatory variables only, not the outcomes. The imputation models are estimated
  in the development cohort only and are re-estimated within each cross-validation training fold.
- Lambda maximizes the 10-fold cross-validated C-index. Predictions are averaged over the 10 imputed datasets.
- S(5) = S0(5)^exp(prognostic index). S0(5) is the Breslow estimate in the development cohort and is applied to the
  validation cohort without modification.
- The predicted probabilities are recalibrated by isotonic regression fitted to out-of-fold predictions in the development
  cohort only. Results without recalibration are also written.
- Patients in the validation cohort are divided into fifths of the predicted probability (Q1, lowest; Q5, highest). The same
  fifths are used for calibration, survival curves and the limits drawn on the decision curves. No single risk threshold is set.

Sensitivity analyses: imputation models that also include the outcome of the training rows (event indicator and
Nelson-Aalen cumulative hazard; outcomes of validation rows and held-out folds are masked); adjuvant chemotherapy added; dummy variables for surgical procedure and histological type.

## Scripts

| Script | Content |
|---|---|
| `R/00_common.R` | Settings and shared functions |
| `R/01_fit_models.R` | Imputation, cross-validation, model fitting, sensitivity analyses |
| `R/01b_recalibrate.R` | Isotonic recalibration in the development cohort |
| `R/02_bootstrap_auc.R` | 5-year time-dependent AUCs, 95% CIs, comparison with p-Stage |
| `R/03_calibration_groups.R` | Missing values, external calibration, survival and outcomes in the fifths of the predicted rate (overall and by p-Stage) |
| `R/04_decision_curve.R` | Decision curve analysis, net benefit at the limits between the fifths |
| `R/05_figures.R` | Figures |

## Outputs and the article

`<dev>` is the development cohort (KCC or KUH), `<k>` is RFS or OS.

| Output | Article |
|---|---|
| `Figure1`-`Figure4`, `SFigure1`-`SFigure4` (png, pdf) | Figures 1-4, Supplementary Figures 1-4 (layout and fonts were edited for the article) |
| `auc_KCC_<k>_<cohort>.csv` | Table 2, Supplementary Table 8 |
| `coef_KCC_<k>.csv`, `coef_KUH_<k>.csv` | Supplementary Tables 2 and 3, 5 and 6 |
| `performance.csv` | Supplementary Table 4; S0(5) in Supplementary Table 12 |
| `auc_KUH_<k>_<cohort>.csv` | Supplementary Tables 7 and 8 |
| `dca_table_<dev>_<k>.csv` | Supplementary Table 9 |
| `reclassification.csv` | Supplementary Table 10 |
| `missing.csv` | Supplementary Table 11 |
| `isotonic_map_<dev>_<k>.csv` | Supplementary Table 13 |
| `calibration.csv`, `fifths_survival.csv`, `fifths_logrank.csv` | Values in the Results and in Figures 3 and 4 and Supplementary Figure 3 |

Table 1 and Supplementary Table 1 (patient characteristics) are not produced by these scripts.

## Running

R 4.6.1 with survival 3.8.6, glmnet 5.0, mice 3.19.0 and survivalROC 1.0.3.1.

```sh
DATA_DIR=/path/to/data OUT_DIR=/path/to/output CORES=4 sh run_all.sh
```

`CORES` is the number of processes for the bootstrap of the AUCs and does not affect the results.

`DATA_DIR` must contain `analysis_dataset.rds`: data frame with one row per patient, missing values as `NA`.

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
