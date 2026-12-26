# External calibration, predicted-probability groups and reclassification within p-Stage (primary model)
source("R/00_common.R"); perf <- cal <- grp <- rec <- NULL; pred <- list()
for (tr in COHORTS) for (k in OUTCOMES) {
  z <- readRDS(out("fit_", tr, "_", k, ".rds"))$primary; i <- which(d$site == other(tr))
  t <- time_of(k)[i]; e <- event_of(k)[i]; st <- d$pstage[i]; s <- z$s0^exp(z$lp[i]); id <- data.frame(train = tr, end = k)
  o <- km5(t, e); f <- coxph(Surv(t, e) ~ z$lp[i]); se <- sqrt(vcov(f))[1]
  perf <- rbind(perf, cbind(id, S0 = z$s0, mean_pred = mean(s), obs = o[1], lo = o[2], hi = o[3],
    OE = (1 - o[1]) / (1 - mean(s)), slope = coef(f)[[1]], slo = coef(f)[[1]] - 1.96 * se,
    shi = coef(f)[[1]] + 1.96 * se, minp = min(s), maxp = max(s)))
  q <- cut(rank(s, ties.method = "first"), 5, labels = FALSE)
  for (g in 1:5) {u <- km5(t[q == g], e[q == g])
    cal <- rbind(cal, cbind(id, q = g, n = sum(q == g), pred = mean(s[q == g]), obs = u[1], lo = u[2], hi = u[3]))}
  G <- risk_group(s); pred[[paste(tr, k)]] <- data.frame(s = s, G = G, t = t, e = e, st = st)
  for (sub in c("All", "IA", "IB-IIIA")) {            # p-Stage codes: 1-3, IA1-IA3; 4, IB; 5-7, IIA-IIIA
    w <- if (sub == "All") rep(TRUE, length(i)) else if (sub == "IA") st <= 3 else st > 3
    sd <- survdiff(Surv(t[w], e[w]) ~ droplevels(G[w])); p <- pchisq(sd$chisq, length(sd$n) - 1, lower.tail = FALSE)
    for (g in levels(G)) {j <- w & G == g; u <- if (any(j)) km5(t[j], e[j]) else rep(NA, 3)
      grp <- rbind(grp, cbind(id, sub = sub, g = g, n = sum(j), ev = sum(e[j]), obs = u[1], lo = u[2], hi = u[3], logrank_p = p))}
  }
  for (sg in c("IA", "IB", "II-IIIA")) for (low in c(TRUE, FALSE)) {
    j <- (if (sg == "IA") st <= 3 else if (sg == "IB") st == 4 else st >= 5) & (s < .8) == low
    u <- if (any(j)) km5(t[j], e[j]) else rep(NA, 3)
    rec <- rbind(rec, cbind(id, stage = sg, pred = if (low) "<80" else ">=80", n = sum(j), ev = sum(e[j]), obs = u[1], lo = u[2], hi = u[3]))
  }
}
saveRDS(pred, out("predictions.rds"))
write.csv(perf, out("performance.csv"), row.names = FALSE); write.csv(cal, out("calibration.csv"), row.names = FALSE)
write.csv(grp, out("groups.csv"), row.names = FALSE); write.csv(rec, out("reclassification.csv"), row.names = FALSE)
options(width = 200); print(perf, digits = 3); print(cal, digits = 3); print(grp, digits = 3); print(rec, digits = 3)
