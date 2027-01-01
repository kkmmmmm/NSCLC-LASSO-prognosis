# Decision curve analysis at 5 years: primary model vs p-Stage (stage-specific Kaplan-Meier risks, development cohort)
source("R/00_common.R"); only <- commandArgs(TRUE)
net_benefit <- function(x, pt, t, e) {
  h <- x >= pt - EPS; if (!any(h)) return(0); R <- 1 - km5(t[h], e[h])[1]; mean(h) * (R - (1 - R) * pt / (1 - pt))
}
for (tr in only[1]) for (k in only[2]) {
  z <- readRDS(out("fit_", tr, "_", k, ".rds"))$primary; dev <- d$site == tr; i <- which(!dev)
  t <- time_of(k); e <- event_of(k); T0 <- t; E0 <- e; st <- sapply(1:7, function(g) km5(t[dev & d$pstage == g], e[dev & d$pstage == g])[1])
  X <- data.frame(model = 1 - z$s[i], stage = 1 - st[d$pstage[i]], all = 1); t <- t[i]; e <- e[i]
  nb <- function(pt, j = seq_along(i)) sapply(X, function(x) net_benefit(x[j], pt, t[j], e[j]))
  th <- seq(.01, .5, .01); write.csv(data.frame(pt = th, t(sapply(th, nb))), out("dca_", tr, "_", k, ".csv"), row.names = FALSE)
  # Development cohort: decision curve
  D <- data.frame(model = 1 - z$s[dev], stage = 1 - st[d$pstage[dev]], all = 1)
  v <- data.frame(pt = th, t(sapply(th, function(p) sapply(D, function(x) net_benefit(x, p, T0[dev], E0[dev])))))
  write.csv(v, out("dca_dev_", tr, "_", k, ".csv"), row.names = FALSE)
  # Limits of the fifths of predicted risk (same fifths as in the calibration plots)
  for (s in c("dev", "ext")) {r <- if (s == "dev") D$model else X$model; f <- cut(rank(-z$lp[if (s == "dev") dev else i], ties.method = "first"), 5, labels = FALSE)
    write.csv(data.frame(q = 1:5, lo = tapply(r, f, min), hi = tapply(r, f, max)), out("fifths_", s, "_", tr, "_", k, ".csv"), row.names = FALSE)}
  set.seed(5); f <- read.csv(out("fifths_ext_", tr, "_", k, ".csv")); lim <- f$lo[1:4]   # lower limits of risk of Q1-Q4
  pts <- c(.1, .2, .3, lim); lab <- c("10%", "20%", "30%", paste0("Q", 1:4))
  b <- replicate(1000, {j <- sample(length(i), replace = TRUE); sapply(pts, function(p) {v <- nb(p, j); v[["model"]] - v[["stage"]]})})
  r <- data.frame(train = tr, end = k, label = lab, pt = pts, t(sapply(pts, nb)), lo = apply(b, 1, quantile, .025), hi = apply(b, 1, quantile, .975))
  write.csv(r, out("dca_table_", tr, "_", k, ".csv"), row.names = FALSE); print(r, digits = 3)
}
