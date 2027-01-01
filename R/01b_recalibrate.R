# Isotonic recalibration learned in the development cohort only. Usage: Rscript R/01b_recalibrate.R <KCC|KUH> <RFS|OS>
# Out-of-fold predictions (10 folds, imputation re-estimated in the training folds, selected lambda) -> isotonic regression of
# 5-year event-free status, weighted by the inverse probability of censoring -> applied unchanged to all patients.
source("R/00_common.R"); suppressMessages(library(mice)); a <- commandArgs(TRUE); tr <- a[1]; k <- a[2]
R <- readRDS(out("fit_", tr, "_", k, ".rds")); z <- R$primary; dev <- d$site == tr; t <- time_of(k); e <- event_of(k); y <- Surv(t, e); x <- d[, PREDICTORS]
set.seed(11); fold <- integer(nrow(d)); fold[dev] <- sample(rep(1:10, length.out = sum(dev)))
oof <- rep(NA, nrow(d))
for (f in 1:10) {trn <- dev & fold != f; h <- dev & fold == f
  im <- suppressWarnings(mice(x, m = 10, method = "pmm", ignore = !trn, maxit = 5, seed = 100 + f, printFlag = FALSE))
  lp <- rowMeans(sapply(1:10, function(q) {X <- as.matrix(complete(im, q)[, PREDICTORS]); X <- X[, apply(X[trn, ], 2, sd) > 0]
    g <- suppressWarnings(glmnet(X[trn, ], y[trn], family = "cox")); drop(X %*% as.matrix(coef(g, s = z$lambda)))}))
  oof[h] <- breslow_s0(t[trn], e[trn], lp[trn])^exp(lp[h])}
ipcw <- function(t, e) {ev <- e == 1 & t <= HORIZON; c0 <- survfit(Surv(t, 1 - ev) ~ 1); G <- stepfun(c0$time, c(1, c0$surv))
  ifelse(ev, 1 / G(t - 1e-6), ifelse(t >= HORIZON, 1 / G(HORIZON - 1e-6), 0))}
isotonic <- function(p, t, e) {        # weighted pool-adjacent-violators; returns the block values at the sorted predictions
  w <- ipcw(t, e); v <- as.numeric(!(e == 1 & t <= HORIZON)); o <- order(p); o <- o[w[o] > 0]; p <- p[o]; v <- v[o]; w <- w[o]; B <- list()
  for (i in seq_along(v)) {B[[length(B) + 1]] <- c(v[i], w[i], 1)
    while (length(B) > 1 && B[[length(B) - 1]][1] >= B[[length(B)]][1]) {u <- B[[length(B) - 1]]; b <- B[[length(B)]]; B <- B[-length(B)]
      B[[length(B)]] <- c((u[1] * u[2] + b[1] * b[2]) / (u[2] + b[2]), u[2] + b[2], u[3] + b[3])}}
  data.frame(x = p, y = rep(sapply(B, `[`, 1), sapply(B, `[`, 3)))}
m <- isotonic(oof[dev], t[dev], e[dev]); raw <- z$s0^exp(z$lp)
R$primary$raw <- raw; R$primary$map <- m; R$primary$s <- approx(m$x, m$y, raw, rule = 2, ties = mean)$y; saveRDS(R, out("fit_", tr, "_", k, ".rds"))
q <- unique(rbind(m[!duplicated(m$y), ], m[!duplicated(m$y, fromLast = TRUE), ])); write.csv(q[order(q$x), ], out("isotonic_map_", tr, "_", k, ".csv"), row.names = FALSE)
cat(tr, k, "steps", length(unique(m$y)), "range", range(R$primary$s), "ext range", range(R$primary$s[!dev]), "\n")
