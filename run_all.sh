#!/bin/sh
# Run from the repository root with DATA_DIR and OUT_DIR set (see README)
set -e
for tr in KCC KUH; do for k in RFS OS; do
  Rscript R/01_fit_models.R $tr $k
  for te in KCC KUH; do Rscript R/02_bootstrap_auc.R $tr $k $te; done
done; done
Rscript R/03_calibration_groups.R
Rscript R/04_decision_curve.R
Rscript R/05_figures.R
