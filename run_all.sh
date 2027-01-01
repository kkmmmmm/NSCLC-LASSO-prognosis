#!/bin/sh
# Run from the repository root with DATA_DIR and OUT_DIR set (see README)
set -e
for tr in KCC KUH; do for k in RFS OS; do
  Rscript R/01_fit_models.R $tr $k
  Rscript R/01b_recalibrate.R $tr $k
  for te in KCC KUH; do Rscript R/02_bootstrap_auc.R $tr $k $te; done
done; done
Rscript R/03_calibration_groups.R
for tr in KCC KUH; do for k in RFS OS; do Rscript R/04_decision_curve.R $tr $k; done; done
Rscript R/05_figures.R
