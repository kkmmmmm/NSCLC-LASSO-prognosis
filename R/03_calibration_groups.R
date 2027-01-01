# Missing values, external calibration with and without recalibration, and survival in the fifths of the predicted
# probability, overall and within p-Stage (primary model)
source("R/00_common.R")
miss <- sapply(COHORTS, function(s) colSums(is.na(d[d$site == s, PREDICTORS])))
write.csv(data.frame(variable = PREDICTORS, miss, pct = round(100 * sweep(miss, 2, table(d$site)[COHORTS], "/"), 1), row.names = NULL),
          out("missing.csv"), row.names = FALSE)
# Mean predicted and observed 5-year rates, observed-to-expected event ratio and calibration slope
calibration <- function(s, t, e) {
  o <- km5(t, e); cl <- log(-log(pmin(pmax(s, .001), .999))); f <- coxph(Surv(t, e) ~ cl); b <- coef(f)[[1]]; se <- sqrt(vcov(f))[1]
  data.frame(mean_pred = mean(s), obs = o[1], lo = o[2], hi = o[3], OE = (1 - o[1]) / (1 - mean(s)),
             slope = b, slo = b - 1.96 * se, shi = b + 1.96 * se, minp = min(s), maxp = max(s))
}
perf <- cal <- fif <- ftest <- rec <- NULL; pred <- list()
for (tr in COHORTS) for (k in OUTCOMES) {
  z <- readRDS(out("fit_", tr, "_", k, ".rds"))$primary; i <- which(d$site == other(tr))
  t <- time_of(k)[i]; e <- event_of(k)[i]; st <- d$pstage[i]; s <- z$s[i]; id <- data.frame(train = tr, end = k)
  perf <- rbind(perf, cbind(id, recalibrated = TRUE, S0 = z$s0, calibration(s, t, e)),
                cbind(id, recalibrated = FALSE, S0 = z$s0, calibration(z$raw[i], t, e)))
  Q <- fifths(-z$lp[i]); q <- as.integer(Q)
  for (g in 1:5) {u <- km5(t[q == g], e[q == g])
    cal <- rbind(cal, cbind(id, q = g, n = sum(q == g), pred = mean(s[q == g]), obs = u[1], lo = u[2], hi = u[3]))}
  pred[[paste(tr, k)]] <- data.frame(s = s, Q = Q, t = t, e = e, st = st)
  # Survival in the fifths, overall and within p-Stage; log-rank tests, also stratified by the detailed p-Stage
  for (sub in c("All", "IA", "IB-IIIA")) {
    w <- if (sub == "All") rep(TRUE, length(i)) else if (sub == "IA") st <= 3 else st > 3; y <- Surv(t[w], e[w]); x <- droplevels(Q[w])
    P <- function(z) pchisq(z$chisq, nlevels(x) - 1, lower.tail = FALSE)
    ftest <- rbind(ftest, cbind(id, sub = sub, n = sum(w), logrank_p = P(survdiff(y ~ x)), stratified_p = P(survdiff(y ~ x + strata(st[w])))))
    for (g in levels(Q)) {j <- w & Q == g; u <- if (any(j)) km5(t[j], e[j]) else rep(NA, 3)
      fif <- rbind(fif, cbind(id, sub = sub, q = g, n = sum(j), ev = sum(e[j]), obs = u[1], lo = u[2], hi = u[3]))}
  }
  # p-Stage x fifth x outcome at 5 years
  S <- list(IA1 = 1, IA2 = 2, IA3 = 3, "All IA" = 1:3, IB = 4, IIA = 5, IIB = 6, IIIA = 7, "All IB-IIIA" = 4:7, "All stages" = 1:7)
  for (sg in names(S)) for (g in levels(Q)) {
    j <- st %in% S[[sg]] & Q == g; u <- if (any(j)) km5(t[j], e[j]) else rep(NA, 3)
    rec <- rbind(rec, cbind(id, stage = sg, group = g, n = sum(j), n_stage = sum(st %in% S[[sg]]), event = sum(e[j]),
      event_free = sum(e[j] == 0 & t[j] >= HORIZON), censored = sum(e[j] == 0 & t[j] < HORIZON),
      adjuvant = sum(d$adj[i][j] > 0), obs = u[1], lo = u[2], hi = u[3]))
  }
}
saveRDS(pred, out("predictions.rds"))
write.csv(perf, out("performance.csv"), row.names = FALSE); write.csv(cal, out("calibration.csv"), row.names = FALSE)
write.csv(rec, out("reclassification.csv"), row.names = FALSE)
write.csv(fif, out("fifths_survival.csv"), row.names = FALSE); write.csv(ftest, out("fifths_logrank.csv"), row.names = FALSE)
options(width = 200); print(perf, digits = 3); print(cal, digits = 3); print(fif, digits = 3); print(ftest, digits = 3); print(rec, digits = 3)
