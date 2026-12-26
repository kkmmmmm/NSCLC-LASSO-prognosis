# Develop the Cox-LASSO models in one cohort. Usage: Rscript R/01_fit_models.R <KCC|KUH> <RFS|OS>
# Primary analysis: imputation models use the explanatory variables only (no outcomes), are estimated in the
# development cohort only (mice `ignore`), and are re-estimated within each cross-validation training fold.
a <- commandArgs(TRUE); tr <- a[1]; k <- a[2]
source("R/00_common.R"); suppressMessages(library(mice))
M <- 10                                              # imputed datasets
dev <- d$site == tr; t <- time_of(k); e <- event_of(k); y <- Surv(t, e)

numeric_x <- function(z) as.matrix(z)
indicator_x <- function(z) {                         # indicator variables for the nominal predictors
  z$proc <- relevel(factor(z$proc, levels = 0:4), "2"); z$hist <- factor(z$hist, levels = 1:3)
  model.matrix(~ ., z)[, -1]
}
impute <- function(x, ignore, m, seed) {
  z <- suppressWarnings(mice(x, m = m, method = "pmm", ignore = ignore, maxit = 5, seed = seed, printFlag = FALSE))
  lapply(seq_len(m), function(q) complete(z, q))
}
# Add the outcome of the training rows (event indicator, Nelson-Aalen cumulative hazard) to the imputation model.
# The outcomes of all other rows are masked, so they cannot influence the imputed values.
add_outcome <- function(x, train) {
  n <- survfit(Surv(t[train], e[train]) ~ 1); H <- stepfun(n$time, c(0, n$cumhaz))
  x$imp_event <- ifelse(train, e, NA); x$imp_cumhaz <- ifelse(train, H(t), NA); x
}
fit_lasso <- function(vars, design, outcome = FALSE) {
  impute_x <- function(train, m, seed) {
    z <- impute(if (outcome) add_outcome(x, train) else x, !train, m, seed)
    z <- lapply(z, function(q) q[, vars]); stopifnot(!anyNA(unlist(z))); z
  }
  x <- d[, vars]; set.seed(11)
  fold <- integer(nrow(d)); fold[dev] <- sample(rep(1:10, length.out = sum(dev)))
  imp <- impute_x(dev, M, 1)
  use <- function(X) X[, apply(X[dev, ], 2, sd) > 0, drop = FALSE]   # drop columns constant in development data
  lambdas <- suppressWarnings(glmnet(use(design(imp[[1]]))[dev, ], y[dev], family = "cox")$lambda)
  cv <- sapply(1:10, function(f) {                   # Harrell's C-index, imputation inside the training folds
    X <- design(impute_x(dev & fold != f, 1, 100 + f)[[1]]); trn <- dev & fold != f; hld <- dev & fold == f
    X <- X[, apply(X[trn, ], 2, sd) > 0]
    g <- suppressWarnings(glmnet(X[trn, ], y[trn], family = "cox", lambda = lambdas))
    apply(predict(g, X[hld, ], s = lambdas), 2, function(v) concordance(y[hld] ~ v, reverse = TRUE)$concordance)
  })
  lambda <- lambdas[which.max(rowMeans(cv))]
  fits <- lapply(imp, function(z) {
    X <- design(z); b <- setNames(numeric(ncol(X)), colnames(X)); U <- use(X)
    b[colnames(U)] <- as.matrix(coef(suppressWarnings(glmnet(U[dev, ], y[dev], family = "cox")), s = lambda))[, 1]
    list(lp = drop(X %*% b), b = b)
  })
  lp <- rowMeans(sapply(fits, `[[`, "lp"))           # predictions averaged over the imputed datasets
  list(lp = lp, b = rowMeans(sapply(fits, `[[`, "b")), s0 = breslow_s0(t[dev], e[dev], lp[dev]), lambda = lambda)
}

res <- list(primary       = fit_lasso(PREDICTORS, numeric_x),
            with_outcome  = fit_lasso(PREDICTORS, numeric_x, outcome = TRUE),
            with_adjuvant = fit_lasso(c(PREDICTORS, "adj"), numeric_x),
            indicator     = fit_lasso(PREDICTORS, indicator_x))
# Model of the original submission: single imputation of the pooled cohorts with the outcomes included
o <- readRDS(file.path(DATA_DIR, "original_model.rds")); b <- o$coef[[tr]][[k]]
lp <- drop(as.matrix(o$imputed[, names(b)]) %*% b)
res$original <- list(lp = lp, b = b, s0 = breslow_s0(t[dev], e[dev], lp[dev]))
saveRDS(res, out("fit_", tr, "_", k, ".rds"))
write.csv(data.frame(variable = names(res$primary$b), coefficient = res$primary$b, row.names = NULL),
          out("coef_", tr, "_", k, ".csv"), row.names = FALSE)
for (m in names(res)) cat(tr, k, m, "nonzero", sum(res[[m]]$b != 0), "S0", signif(res[[m]]$s0, 5), "external AUC",
                          round(auc5(t[!dev], e[!dev], res[[m]]$lp[!dev]), 3), "\n")
