# Decision curve analysis at 5 years: primary model vs p-Stage (stage-specific Kaplan-Meier risks, development cohort)
source("R/00_common.R")
net_benefit <- function(x, pt, t, e) {
  h <- x >= pt; if (!any(h)) return(0); R <- 1 - km5(t[h], e[h])[1]; mean(h) * (R - (1 - R) * pt / (1 - pt))
}
for (tr in COHORTS) for (k in OUTCOMES) {
  z <- readRDS(out("fit_", tr, "_", k, ".rds"))$primary; dev <- d$site == tr; i <- which(!dev)
  t <- time_of(k); e <- event_of(k); st <- sapply(1:7, function(g) km5(t[dev & d$pstage == g], e[dev & d$pstage == g])[1])
  X <- data.frame(model = 1 - z$s0^exp(z$lp[i]), stage = 1 - st[d$pstage[i]], all = 1); t <- t[i]; e <- e[i]
  nb <- function(pt, j = seq_along(i)) sapply(X, function(x) net_benefit(x[j], pt, t[j], e[j]))
  th <- seq(.02, .5, .02); write.csv(data.frame(pt = th, t(sapply(th, nb))), out("dca_", tr, "_", k, ".csv"), row.names = FALSE)
  set.seed(5); pts <- c(.1, .2, .3)
  b <- replicate(1000, {j <- sample(length(i), replace = TRUE); sapply(pts, function(p) {v <- nb(p, j); v[["model"]] - v[["stage"]]})})
  r <- data.frame(train = tr, end = k, pt = pts, t(sapply(pts, nb)), lo = apply(b, 1, quantile, .025), hi = apply(b, 1, quantile, .975))
  write.csv(r, out("dca_table_", tr, "_", k, ".csv"), row.names = FALSE); print(r, digits = 3)
}
