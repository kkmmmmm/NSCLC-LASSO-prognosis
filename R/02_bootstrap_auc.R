# AUCs with percentile bootstrap CIs and paired comparison with p-Stage.
# Usage: Rscript R/02_bootstrap_auc.R <development cohort> <RFS|OS> <evaluation cohort>
a <- commandArgs(TRUE); tr <- a[1]; k <- a[2]; te <- a[3]
source("R/00_common.R"); B <- 1000
fit <- readRDS(out("fit_", tr, "_", k, ".rds")); i <- which(d$site == te)
t <- time_of(k)[i]; e <- event_of(k)[i]
m <- cbind(sapply(fit[if (te == tr) "primary" else MODELS], function(z) z$lp[i]), pstage = d$pstage[i])
if (te == tr) colnames(m)[1] <- "primary"
est <- apply(m, 2, function(v) auc5(t, e, v)); set.seed(2026)
idx <- replicate(B, sample(length(i), replace = TRUE), simplify = FALSE)
one <- function(j) apply(m[j, ], 2, function(v) survivalROC::survivalROC(Stime = t[j], status = e[j], marker = v,
                                                                       predict.time = HORIZON, method = "KM")$AUC)
cl <- parallel::makeCluster(as.integer(Sys.getenv("CORES", "1")))   # number of processes; does not affect the results
parallel::clusterExport(cl, c("m", "t", "e", "HORIZON")); b <- t(parallel::parSapply(cl, idx, one)); parallel::stopCluster(cl)
q <- function(v) unname(quantile(v, c(.025, .975)))
r <- do.call(rbind, lapply(setdiff(colnames(m), "pstage"), function(n) {
  df <- b[, n] - b[, "pstage"]; ci <- q(b[, n]); cs <- q(b[, "pstage"]); cd <- q(df)
  data.frame(train = tr, test = te, end = k, model = n, auc = est[[n]], lo = ci[1], hi = ci[2],
             stg = est[["pstage"]], slo = cs[1], shi = cs[2], diff = est[[n]] - est[["pstage"]], dlo = cd[1],
             dhi = cd[2], p_boot = min(1, 2 * min(mean(df <= 0), mean(df >= 0))))
}))
write.csv(r, out("auc_", tr, "_", k, "_", te, ".csv"), row.names = FALSE); print(format(r, digits = 3))
