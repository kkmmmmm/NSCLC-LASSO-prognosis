# Shared settings and functions.
# DATA_DIR: folder with the (non-public) analysis dataset; OUT_DIR: folder for all outputs.
suppressMessages({library(survival); library(glmnet); library(survivalROC)})
DATA_DIR <- Sys.getenv("DATA_DIR", "data"); OUT_DIR <- Sys.getenv("OUT_DIR", "output")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
out <- function(...) file.path(OUT_DIR, paste0(...))

HORIZON <- 1825                      # 5 years, in days
COHORTS <- c("KCC", "KUH"); OUTCOMES <- c("RFS", "OS")
# 25 explanatory variables of the primary model (adjuvant chemotherapy is not included)
PREDICTORS <- c("age","sex","BMI","PYI","SUV","pFVC","FEV1r","pFEV1","proc","pl","ly","v","inv",
                "tot","pN","hist","Alb","CRP","WBC","Hb","Plt","Neut","Lymp","CYFRA","CEA")
MODELS <- c("primary", "with_outcome", "with_adjuvant", "indicator")

d <- readRDS(file.path(DATA_DIR, "analysis_dataset.rds"))   # see README for the columns
time_of  <- function(k) d[[if (k == "OS") "os_d" else "rfs_d"]]
event_of <- function(k) d[[if (k == "OS") "os5" else "rfs5"]]  # events within 5 years
other    <- function(tr) setdiff(COHORTS, tr)

# Time-dependent AUC at 5 years (Kaplan-Meier method)
auc5 <- function(t, e, marker) survivalROC(Stime = t, status = e, marker = marker,
                                           predict.time = HORIZON, method = "KM")$AUC
# Baseline 5-year survival (Breslow) for a fixed linear predictor; development cohort only
breslow_s0 <- function(t, e, lp) {
  r <- exp(lp); u <- sort(unique(t[e == 1 & t <= HORIZON]))
  exp(-sum(sapply(u, function(s) sum(t == s & e == 1) / sum(r[t >= s]))))
}
# Kaplan-Meier estimate at 5 years with 95% CI
km5 <- function(t, e) {
  z <- summary(survfit(Surv(t, e) ~ 1), times = HORIZON, extend = TRUE); c(z$surv, z$lower, z$upper)
}
# Fifths of the predicted 5-year survival probability in the validation cohort (Q1, lowest; Q5, highest), used for the calibration
# plots, the survival curves (overall and within p-Stage) and the limits drawn on the decision curves. Isotonic regression
# produces ties, so patients are ordered by the prognostic index.
fifths <- function(s) factor(cut(rank(s, ties.method = "first"), 5, labels = FALSE), 1:5, paste0("Q", 1:5))
EPS <- 1e-9                          # tolerance when risks are compared with a threshold
