# Figures: time-dependent ROC curves, calibration plots, Kaplan-Meier curves and decision curves
source("R/00_common.R")
cal <- read.csv(out("calibration.csv")); pred <- readRDS(out("predictions.rds"))
cols <- c(Q1 = "#E8384F", Q2 = "#E07B00", Q3 = "#1FA84A", Q4 = "#1C9CC8", Q5 = "#2F5BEA")
group_label <- function(v) ifelse(v == "Q1", "Q1 (lowest)", ifelse(v == "Q5", "Q5 (highest)", v))
long <- c(RFS = "Recurrence-free survival", OS = "Overall survival")
panel <- function(l) mtext(l, 3, line = 1.2, adj = 0, at = grconvertX(.02, "nfc", "user"), cex = 1.25, family = "serif")
save_fig <- function(name, w, h, draw) {
  png(out(name, ".png"), w, h, units = "in", res = 400, type = "cairo"); draw(); dev.off()
  cairo_pdf(out(name, ".pdf"), w, h); draw(); dev.off()
}

roc_panel <- function(tr, te, k, what, l, title) {
  i <- d$site == te; m <- if (what == "pstage") d$pstage else readRDS(out("fit_", tr, "_", k, ".rds"))$primary$lp
  r <- survivalROC(Stime = time_of(k)[i], status = event_of(k)[i], marker = m[i], predict.time = HORIZON, method = "KM")
  par(mar = c(4.5, 5, 3, 1), mgp = c(2.8, .7, 0), las = 1, pty = "s")
  plot(r$FP, r$TP, type = "l", lwd = 1.6, xlim = 0:1, ylim = 0:1, xlab = "1 - Specificity", ylab = "Sensitivity"); abline(0, 1, col = "grey55")
  title(title, font.main = 1, cex.main = 1.1); text(1, .04, sprintf("5-year AUC = %.3f", r$AUC), adj = 1, cex = 1.1); panel(l)
}
fig_roc <- function(te) function() {par(mfrow = c(2, 2)); l <- 1
  for (w in c("pstage", "model")) for (k in OUTCOMES) {
    roc_panel("KCC", te, k, w, paste0(LETTERS[l], "."), paste0("tdROC curve for ", k, if (w == "pstage") " (p-Stage)" else " (ML model)")); l <- l + 1}}
fig_roc_swap <- function() {par(mfrow = c(2, 2)); l <- 1
  for (te in c("KUH", "KCC")) for (k in OUTCOMES) {
    roc_panel("KUH", te, k, "model", paste0(LETTERS[l], "."), paste0("tdROC curve for ", k, " (", te, " cohort)")); l <- l + 1}}

km_panel <- function(z, k, l, title = NULL, by = "Q") {
  z$G <- droplevels(z[[by]]); lv <- rev(levels(z$G)); z$G <- factor(z$G, lv)
  t <- pmin(round(z$t), 1826) / 365; e <- z$e * (z$t <= 1825.5); f <- survfit(Surv(t, e) ~ z$G)
  par(mar = c(if (length(lv) > 3) 9.8 else 9.2, 7, 3, 1), mgp = c(2.3, .7, 0), las = 1, pty = "m")
  plot(f, col = cols[lv], lwd = 2.2, mark.time = TRUE, pch = 3, cex = .5, xlim = c(0, 5), yscale = 100,
       xlab = "Time after surgery (years)", ylab = "", bty = "l", xaxs = "i")
  mtext(paste(long[k], "(%)"), 2, line = 3, las = 0, cex = .85); n <- table(z$G)
  legend("bottomleft", paste0(group_label(lv), " (N=", n, ")"), col = cols[lv], lwd = 2.2, bty = "n", cex = .95)
  if (!is.null(title)) title(title, font.main = 1, cex.main = 1.15)
  p <- pchisq(survdiff(Surv(t, e) ~ z$G)$chisq, length(lv) - 1, lower.tail = FALSE)
  legend("bottomright", paste("Log-rank", if (p < .001) "P < 0.001" else paste("P =", sprintf("%.3f", p))), bty = "n", cex = .95)
  mtext("Number at risk", 1, line = 3.6, at = -.95, adj = 0, cex = .62)
  for (i in seq_along(lv)) {y <- 3.6 + i * .95
    mtext(group_label(lv[i]), 1, line = y, at = -.25, adj = 1, cex = .62, col = cols[lv[i]])
    mtext(sapply(0:5, function(u) sum(t[z$G == lv[i]] >= u)), 1, line = y, at = 0:5, cex = .62)}
  panel(l)
}
cal_panel <- function(tr, k, l) {
  z <- cal[cal$train == tr & cal$end == k, ]; par(mar = c(9.2, 5, 3, 1), mgp = c(2.8, .7, 0), las = 1, pty = "m")
  plot(NA, xlim = c(30, 100), ylim = c(30, 100), xlab = paste("Predicted 5-year", k, "rate (%)"), ylab = paste("Observed 5-year", k, "rate (%)"), bty = "l")
  abline(0, 1, col = "grey55"); segments(100 * z$pred, 100 * z$lo, 100 * z$pred, 100 * z$hi, lwd = 1.6, col = "#2F5BEA")
  points(100 * z$pred, 100 * z$obs, pch = 19, cex = 1.3, col = "#2F5BEA")
  mtext("Fifths of predicted rate (lowest to highest)", 1, line = 4.6, cex = .62); mtext("Predicted / observed, %", 1, line = 5.6, adj = 0, cex = .62)
  mtext(paste(sprintf("%.1f / %.1f", 100 * z$pred, 100 * z$obs), collapse = "    "), 1, line = 6.7, cex = .62); panel(l)
}
fig_cal <- function(tr) function() {par(mfrow = c(2, 2)); l <- 1
  for (k in OUTCOMES) {cal_panel(tr, k, paste0(LETTERS[l], ".")); km_panel(pred[[paste(tr, k)]], k, paste0(LETTERS[l + 1], ".")); l <- l + 2}}
fig_stage <- function() {par(mfrow = c(2, 2)); l <- 1
  for (s in 1:2) for (k in OUTCOMES) {z <- pred[[paste("KCC", k)]]; z <- z[if (s == 1) z$st <= 3 else z$st > 3, ]
    km_panel(z, k, paste0(LETTERS[l], "."), if (s == 1) "p-Stage IA" else "p-Stage IB\u2013IIIA"); l <- l + 1}}
# Decision curves with the fifths of predicted risk (Q1, lowest predicted survival) and the range in which the model exceeds p-Stage
dca_panel <- function(s, tr, k, l) {
  z <- read.csv(out(if (s == "dev") "dca_dev_" else "dca_", tr, "_", k, ".csv")); f <- read.csv(out("fifths_", s, "_", tr, "_", k, ".csv"))
  par(mar = c(4.5, 5, 3, 3), mgp = c(3, .7, 0), las = 1, pty = "m")
  plot(NA, xlim = c(0, 50), ylim = c(-.05, .3), bty = "l", yaxt = "n", ylab = "Net benefit",
       xlab = paste0("Threshold probability of 5-year ", if (k == "RFS") "recurrence or death" else "death", " (%)"))
  axis(2, seq(-.05, .25, .05)); x <- 100 * z$pt; u <- z$model > z$stage + EPS; rect(x[u] - .5, -.05, x[u] + .5, .245, col = "#E3F1E3", border = NA)
  abline(h = 0, col = "grey40"); lines(x, z$all, col = "grey55", lty = 3, lwd = 2)
  lines(x, z$stage, col = "#D55E00", lty = 2, lwd = 2.2); lines(x, z$model, col = "#0072B2", lwd = 2.2)
  v <- 100 * f$lo[1:4]; v <- v[v <= 50]; segments(v, -.05, v, .245, lty = 5, lwd = 1.1, col = "grey25")   # limits between the fifths
  fc <- c("#3F74BA", "#739FD6", "#A3C3E8", "#CADCF3", "#EAF1FB"); hi <- c(50, 100 * f$lo[1:4]); lo <- c(100 * f$lo[1:4], 0); w <- pmin(hi, 50) - pmin(lo, 50) > .05
  rect(pmin(lo, 50)[w], .262, pmin(hi, 50)[w], .285, col = fc[w], border = "white"); nm <- paste0("Q", 1:5)
  for (q in which(!w)) {u <- max(which(w & seq_along(w) < q)); nm[u] <- paste0(nm[u], ", ", nm[q])}   # fifths with identical predicted risk
  text(((pmin(lo, 50) + pmin(hi, 50)) / 2)[w], .295, nm[w], cex = .68); mtext("Fifths", 4, line = -.4, at = .2735, cex = .55)
  legend(50, .245, c("ML prognostic model", "p-Stage", "All patients", "No patients"), col = c("#0072B2", "#D55E00", "grey55", "grey40"),
         lty = c(1, 2, 3, 1), lwd = 2, bty = "o", box.col = NA, bg = "white", cex = .85, xjust = 1)
  title(paste0(k, if (s == "dev") paste0(" (", tr, ", development)") else paste0(" (", tr, " to ", other(tr), ", external)")), font.main = 1, cex.main = 1.1); panel(l)
}
fig_dca <- function() {par(mfrow = c(2, 2)); par(cex = .66); l <- 1
  for (p in list(c("dev", "KCC"), c("ext", "KCC"))) for (k in OUTCOMES) {dca_panel(p[1], p[2], k, paste0(LETTERS[l], ".")); l <- l + 1}}

stages <- c("IA1", "IA2", "IA3", "IB", "IIA", "IIB", "IIIA")
stage_cols <- c("#2F5BEA", "#1C9CC8", "#17B890", "#1FA84A", "#C2A800", "#E07B00", "#E8384F")
fig_pstage <- function() {par(mfrow = c(2, 2)); l <- 1
  for (s in COHORTS) for (k in OUTCOMES) {
    i <- d$site == s; g <- factor(d$pstage[i], 1:7); t <- pmin(time_of(k)[i], 1826) / 365; e <- event_of(k)[i]
    par(mar = c(10.5, 7, 3, 1), mgp = c(2.3, .7, 0), las = 1, pty = "m")
    plot(survfit(Surv(t, e) ~ g), col = stage_cols, lwd = 2, mark.time = TRUE, pch = 3, cex = .5, xlim = c(0, 5), yscale = 100,
         xlab = "Time after surgery (years)", ylab = "", bty = "l", xaxs = "i")
    mtext(paste(long[k], "(%)"), 2, line = 3, las = 0, cex = .85); title(paste(s, "cohort"), font.main = 1, cex.main = 1.15)
    legend("bottomleft", paste0(stages, " (N=", table(g), ")"), col = stage_cols, lwd = 2, bty = "n", cex = .9)
    mtext("Number at risk", 1, line = 3.4, at = -.95, adj = 0, cex = .62)
    for (j in 1:7) {y <- 3.4 + j * .88
      mtext(stages[j], 1, line = y, at = -.25, adj = 1, cex = .62, col = stage_cols[j])
      mtext(sapply(0:5, function(u) sum(t[g == j] >= u)), 1, line = y, at = 0:5, cex = .62)}
    panel(paste0(LETTERS[l], ".")); l <- l + 1}}

save_fig("SFigure1", 9.6, 10.2, fig_pstage)
save_fig("Figure1", 9.6, 9.6, fig_roc("KCC")); save_fig("Figure2", 9.6, 9.6, fig_roc("KUH"))
save_fig("Figure3", 9.6, 9.6, fig_cal("KCC")); save_fig("Figure4", 9.6, 9.6, fig_stage)
save_fig("SFigure2", 9.6, 9.6, fig_roc_swap); save_fig("SFigure3", 9.6, 9.6, fig_cal("KUH")); save_fig("SFigure4", 9.6, 8.4, fig_dca)
