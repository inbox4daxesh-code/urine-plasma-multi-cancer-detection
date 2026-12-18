# =============================================================================
# Multi-cancer urine and plasma metabolite panel: all analyses, tables and figures
#
# A urine and plasma metabolite panel enables multi-cancer detection with
# supervised and unsupervised learning (Nature Medicine, submitted).
#
# Before running, load the participant-level data into R as a data frame named
# `dat` (one row per sample; columns as described in README.md).
# All tables (.csv) and figures (.svg and .pdf) are written to the folder
# "output" inside the current working directory.
#
# Packages: pROC, mclust, ranger (>= 0.16), survival, svglite (jsonlite optional)
# All reported numbers were generated with this script (R 4.5.3, pROC 1.19.1,
# mclust 6.1.4, ranger 0.18.0, survival; set.seed(2026)). Run it from top to
# bottom in one session to reproduce them exactly; bootstrap CIs and the random
# forest depend on the random-number sequence.
# =============================================================================

suppressPackageStartupMessages({
  library(pROC); library(mclust); library(ranger); library(survival)
})
stopifnot(requireNamespace("svglite", quietly = TRUE))   # for SVG output with Arial text

# ---- 0. Data ---------------------------------------------------------------
if (!exists("dat")) stop("Load the data into R as a data frame named `dat` before running")
cat("Data:", nrow(dat), "rows\n")
set.seed(2026)

# ---- 1. Clean data and apply exclusions ------------------------------------
d <- as.data.frame(dat)
names(d) <- trimws(names(d))
d <- d[!is.na(d$CASECAT), ]                         # 3 samples without case status
d$CANCER <- trimws(d$`CANCER TYPE`)
d$Matrix <- trimws(d$Matrix)
d$y      <- as.integer(d$CASECAT)                   # 1 = case, 0 = control
d$gid    <- paste(d$Cohort, d$ID)                  # individual = study ID within cohort (two IDs recur across cohorts)
d$stratum <- paste(d$CANCER, d$Cohort, d$Matrix, sep = " | ")
cat("Samples:", nrow(d), " cases:", sum(d$y == 1), " controls:", sum(d$y == 0),
    " individuals:", length(unique(d$gid)), "\n")    # expect 4225, 2555, 1670, 4107

# Exclusion 1: liver NCI-MD cortisol sulfate values are integer codes, not concentrations
d$CS <- ifelse(d$CANCER == "Liver" & d$Cohort == "NCIMD", NA, as.numeric(d$CSUM))
# Exclusion 2: the 561.3 column is NOT merged into CPG (different scale, no controls)
d$CR <- as.numeric(d$CRUM); d$NANA <- as.numeric(d$NANAUM); d$CPG <- as.numeric(d$CPGUM)
AN <- c("CR", "NANA", "CS", "CPG")
cat("Measured n:", sapply(AN, function(a) sum(!is.na(d[[a]]))), "\n")   # expect 4225 4193 3021 3126

# ---- 2. Z-scores -------------------------------------------------------------
# zc = relative to controls of the same sample type (description, Figs 1 and 2a)
# z  = relative to all samples of the same sample type (no case labels; models)
for (a in AN) {
  L <- ifelse(d[[a]] > 0, log(d[[a]]), NA)
  d[[paste0(a, "_z")]] <- NA; d[[paste0(a, "_zc")]] <- NA
  for (m in unique(d$Matrix)) {
    i <- d$Matrix == m; c0 <- i & d$y == 0
    d[[paste0(a, "_z")]][i]  <- (L[i] - mean(L[i], na.rm = TRUE)) / sd(L[i], na.rm = TRUE)
    d[[paste0(a, "_zc")]][i] <- (L[i] - mean(L[c0], na.rm = TRUE)) / sd(L[c0], na.rm = TRUE)
  }
}
clip <- function(x) pmin(pmax(x, -10), 10)
d$comb  <- clip(rowMeans(d[, paste0(AN, "_z")],  na.rm = TRUE))
d$combc <- clip(rowMeans(d[, paste0(AN, "_zc")], na.rm = TRUE))
d$stg <- ifelse(d$STAGECAT %in% c(1, 2), "I-II", ifelse(d$STAGECAT %in% c(3, 4), "III-IV", NA))

auc_ci <- function(y, s) {
  r <- roc(y, s, quiet = TRUE, direction = "<", levels = c(0, 1))
  ci <- ci.auc(r, method = "bootstrap", boot.n = 1000)
  round(c(AUC = as.numeric(ci[2]), lo = ci[1], hi = ci[3]), 3)
}
wilson <- function(k, n) {
  ci <- prop.test(k, n, correct = FALSE)$conf.int
  round(100 * c(sens = k / n, lo = ci[1], hi = ci[2]), 1)
}

# ---- 3. Per cancer type: combined Z difference, AUC, P, analyte means --------
types <- c("Mesothelioma", "Glioblastoma", "Pancreas", "Lung", "Prostate", "Colon", "Breast", "Liver")
tab1 <- do.call(rbind, lapply(types, function(t) {
  ca <- d[d$y == 1 & d$CANCER == t & !is.na(d$combc), ]
  co <- d[d$y == 0 & d$Matrix %in% unique(ca$Matrix) & !is.na(d$combc), ]
  bs <- replicate(1000, mean(sample(ca$combc, replace = TRUE)) - mean(sample(co$combc, replace = TRUE)))
  a  <- auc_ci(c(rep(1, nrow(ca)), rep(0, nrow(co))), c(ca$combc, co$combc))
  am <- sapply(AN, function(x) { v <- ca[[paste0(x, "_zc")]]; if (mean(!is.na(v)) >= 0.5) round(mean(v, na.rm = TRUE), 2) else NA })
  data.frame(cancer = t, n = nrow(ca),
             dZ = round(mean(ca$combc) - mean(co$combc), 2),
             dZ_lo = round(quantile(bs, .025), 2), dZ_hi = round(quantile(bs, .975), 2),
             AUC = a[1], AUC_lo = a[2], AUC_hi = a[3],
             P = signif(wilcox.test(ca$combc, co$combc)$p.value, 2), t(am), row.names = NULL)
}))
cat("\n== Extended Data Table 1 / Fig. 2b ==\n"); print(tab1)
# expect dZ: Meso 2.58, GBM 2.64, Pancreas 2.41, Lung 2.03, Prostate 1.69, Colon 1.54, Breast 0.93, Liver 0.31

# ---- 4. Stage I-II and III-IV (Fig. 2c) ------------------------------------
stage_tab <- do.call(rbind, lapply(c("All cancers", "Lung", "Prostate", "Colon", "Breast"), function(t) {
  do.call(rbind, lapply(c("I-II", "III-IV"), function(g) {
    ca <- d[d$y == 1 & d$stg %in% g & (d$CANCER == t | t == "All cancers") & !is.na(d$combc), ]
    co <- d[d$y == 0 & d$Matrix %in% unique(ca$Matrix) & !is.na(d$combc), ]
    a <- auc_ci(c(rep(1, nrow(ca)), rep(0, nrow(co))), c(ca$combc, co$combc))
    data.frame(cancer = t, stage = g, cases = nrow(ca), AUC = a[1], lo = a[2], hi = a[3], row.names = NULL)
  }))
}))
cat("\n== Fig. 2c ==\n"); print(stage_tab)   # expect all cancers I-II 0.954, III-IV 0.983

# ---- 5. Sensitivity at 95% specificity (Fig. 3a, Extended Data Fig. 1) -----
thr <- tapply(d$combc[d$y == 0], d$Matrix[d$y == 0], quantile, probs = 0.95, na.rm = TRUE)
d$pos <- d$combc > thr[d$Matrix]
sens_tab <- do.call(rbind, lapply(c("All cancers", types), function(t) {
  ca <- d[d$y == 1 & (d$CANCER == t | t == "All cancers") & !is.na(d$combc), ]
  w <- wilson(sum(ca$pos), nrow(ca))
  data.frame(cancer = t, detected = sum(ca$pos), n = nrow(ca), sens = w[1], lo = w[2], hi = w[3], row.names = NULL)
}))
cat("\n== Fig. 3a ==\n"); print(sens_tab)   # expect all cancers 2058/2555 (80.5%)
ca12 <- d[d$y == 1 & d$stg %in% "I-II" & !is.na(d$combc), ]
cat("Stage I-II detected:", sum(ca12$pos), "/", nrow(ca12), "\n")   # expect 1295/1470

# ---- 6. Unsupervised Gaussian mixture model (Fig. 3b, Table 2) -------------
cat("\n== Combined score (all-sample Z), all samples (text only) ==\n"); auc_comb <- auc_ci(d$y, d$comb); print(auc_comb)
g <- Mclust(d$comb, G = 1:6, modelNames = "V", verbose = FALSE)
elev <- g$parameters$mean > median(d$comb)
d$gmm <- rowSums(g$z[, elev, drop = FALSE])
gp <- d$gmm > 0.5
cat("\n== Unsupervised model ==\nComponents:", g$G, "\n")
auc_u <- auc_ci(d$y, d$gmm); print(auc_u)   
metrics <- function(pred, y) { tp <- sum(pred & y == 1); fp <- sum(pred & y == 0); tn <- sum(!pred & y == 0); fn <- sum(!pred & y == 1)
  se <- tp / (tp + fn); sp <- tn / (tn + fp); pr <- tp / (tp + fp)
  round(c(accuracy = (tp + tn) / length(y), sensitivity = se, specificity = sp, precision = pr, F1 = 2 * pr * se / (pr + se)), 3) }
met_u <- metrics(gp, d$y); print(met_u)

# ---- 7. Supervised random forest, 5-fold CV grouped by individual ----------
feat <- c(paste0(AN, "_z"), "comb", "AGE", "BMI", "SEXCAT", "RACECAT", "SMOKINGCAT2")
X <- d[, feat]; X[] <- lapply(X, function(v) suppressWarnings(as.numeric(v)))
ids <- unique(d[, c("gid", "y")]); ids <- ids[!duplicated(ids$gid), ]
ids$fold <- NA
for (yy in 0:1) { k <- which(ids$y == yy); ids$fold[k] <- sample(rep(1:5, length.out = length(k))) }
d$fold <- ids$fold[match(d$gid, ids$gid)]
d$rf <- NA
for (f in 1:5) {
  tr <- d$fold != f
  fit <- ranger(x = X[tr, ], y = factor(d$y[tr]), num.trees = 500, min.node.size = 2,
                probability = TRUE, na.action = "na.learn", seed = 2026)
  d$rf[!tr] <- predict(fit, X[!tr, ])$predictions[, "1"]
}
r_rf <- roc(d$y, d$rf, quiet = TRUE, direction = "<", levels = c(0, 1))
best <- coords(r_rf, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"))
cat("\n== Supervised random forest ==\n"); auc_s <- auc_ci(d$y, d$rf); print(auc_s); met_s <- metrics(d$rf > best$threshold[1], d$y); print(met_s)

# Missing-analyte pattern only (negative control)
M <- data.frame(sapply(c("NANAUM", "CSUM", "CPGUM"), function(v) as.integer(!is.na(d[[v]]))))
d$miss <- NA
for (f in 1:5) {
  tr <- d$fold != f
  fit <- ranger(x = M[tr, ], y = factor(d$y[tr]), num.trees = 300, probability = TRUE, seed = 2026)
  d$miss[!tr] <- predict(fit, M[!tr, ])$predictions[, "1"]
}
miss_all <- round(as.numeric(auc(roc(d$y, d$miss, quiet = TRUE, direction = "<"))), 3)
cat("Missing-pattern AUC, all samples:", miss_all, "\n")
cc <- complete.cases(d[, AN])
cat("Missing-pattern AUC, samples with all four analytes (n =", sum(cc), "):",
    round(auc(roc(d$y[cc], d$miss[cc], quiet = TRUE, direction = "<")), 3), "\n")

# ---- 8. Positive predictive value (Fig. 3c, Table 2) -----------------------
ppv <- function(se, sp, p) round(100 * se * p / (se * p + (1 - sp) * (1 - p)), 1)
se_u <- mean(gp[d$y == 1]); sp_u <- mean(!gp[d$y == 0])
cat("\n== PPV, unsupervised (0.5%, 2%, 7%) ==", ppv(se_u, sp_u, c(.005, .02, .07)), "\n")
se_s <- mean(d$rf[d$y == 1] > best$threshold[1]); sp_s <- mean(d$rf[d$y == 0] <= best$threshold[1])
cat("== PPV, supervised ==", ppv(se_s, sp_s, c(.005, .02, .07)), "\n")
cat("== PPV at study prevalence, unsupervised ==", ppv(se_u, sp_u, mean(d$y)), "\n")

# ---- 9. Survival (Extended Data Fig. 6) ---------------------------------------------------
s <- d[d$y == 1, ]
tm <- grep("^TIME ALIVE \\(M\\)", names(s), value = TRUE)          # two month columns (names differ by import tool)
s$T <- ifelse(is.na(s[[tm[1]]]), s[[tm[2]]], s[[tm[1]]])
s$E <- s$SURVIVALCAT
s <- s[!is.na(s$T) & !is.na(s$E) & !is.na(s$combc) & s$T > 0, ]
s <- s[order(s$Matrix != "Urine"), ]; s <- s[!duplicated(s$gid), ]       # one sample per person, urine preferred
s$score_sd <- (s$combc - mean(s$combc)) / sd(s$combc)
s$stage_lo <- as.integer(s$stg %in% "I-II"); s$stage_hi <- as.integer(s$stg %in% "III-IV")
s$male <- suppressWarnings(as.numeric(s$SEXCAT)); s$AGE <- suppressWarnings(as.numeric(s$AGE))
hr <- function(fit) { co <- summary(fit)$coefficients["score_sd", ]; ci <- exp(confint(fit)["score_sd", ])
  round(c(HR = exp(co[["coef"]]), lo = ci[[1]], hi = ci[[2]], P = signif(co[["Pr(>|z|)"]], 2)), 4) }
cat("\n== Survival ==\nPatients:", nrow(s), " deaths:", sum(s$E), "\n")   # expect 2297, 1151
hr_un <- hr(coxph(Surv(T, E) ~ score_sd, data = s)); print(hr_un)                                 
hr_adj <- hr(coxph(Surv(T, E) ~ score_sd + AGE + male + stage_lo + stage_hi + strata(stratum), data = s)); print(hr_adj)
surv_tab <- data.frame(group = "All cases", patients = nrow(s), deaths = sum(s$E), t(hr_adj))
for (t in setdiff(types, "Pancreas")) {
  g1 <- s[s$CANCER == t, ]
  f <- "Surv(T, E) ~ score_sd + AGE + male"
  if (sum(g1$stage_hi) > 5 && length(unique(g1$stage_hi)) > 1) f <- paste(f, "+ stage_hi")
  h <- hr(coxph(as.formula(f), data = g1)); cat(t, ": "); print(h)
  surv_tab <- rbind(surv_tab, data.frame(group = t, patients = nrow(g1), deaths = sum(g1$E), t(h)))
}

# ---- 10. Same-cohort comparisons (Extended Data Fig. 3a) --------------------
within <- c("Lung | NCIMD | Urine", "Lung | Colorado | Urine", "Prostate | NCIMD | Urine",
            "Liver | NCIMD | Urine", "Prostate | NCIMD | Plasma", "Liver | SCC | Urine")
cat("\n== Same-cohort comparisons ==\n"); within_tab <- NULL
for (st in within) {
  g1 <- d[d$stratum == st, ]
  ok <- AN[sapply(AN, function(a) mean(!is.na(g1[g1$y == 1, a])) > .8 & mean(!is.na(g1[g1$y == 0, a])) > .8)]
  g1 <- g1[complete.cases(g1[, ok]), ]
  sc <- clip(rowMeans(g1[, paste0(ok, "_z"), drop = FALSE]))
  a <- auc_ci(g1$y, sc); cat(st, "(", paste(ok, collapse = ","), ")", sum(g1$y), "/", sum(1 - g1$y), ": "); print(a)
  within_tab <- rbind(within_tab, data.frame(comparison = st, analytes = paste(ok, collapse = ", "), cases = sum(g1$y), controls = sum(1 - g1$y),
                                             AUC = a[1], lo = a[2], hi = a[3], other_study = FALSE))
}


# Cases versus controls from another study in the same cohort (urine CR and NANA)
other <- list(c("Colon | SCC | Urine", "Liver | SCC | Urine"), c("Breast | NCIMD | Plasma", "Prostate | NCIMD | Plasma"))
for (o in other) {
  g1 <- rbind(d[d$stratum == o[1] & d$y == 1, ], d[d$stratum == o[2] & d$y == 0, ])
  g1 <- g1[complete.cases(g1[, c("CR", "NANA")]), ]
  sc <- clip(rowMeans(g1[, c("CR_z", "NANA_z")]))
  a <- auc_ci(g1$y, sc); cat(o[1], "cases vs", o[2], "controls", sum(g1$y), "/", sum(1 - g1$y), ": "); print(a)
  within_tab <- rbind(within_tab, data.frame(comparison = paste(o[1], "vs", o[2], "controls"), analytes = "CR, NANA", cases = sum(g1$y),
                                             controls = sum(1 - g1$y), AUC = a[1], lo = a[2], hi = a[3], other_study = TRUE))
}

# ---- 11. Control groups compared with each other (Extended Data Fig. 3b) ---
cu <- d[d$y == 0 & d$Matrix == "Urine" & !is.na(d$CR) & !is.na(d$NANA), ]
cu$s2 <- rowMeans(cu[, c("CR_z", "NANA_z")])
src <- unique(cu$stratum); out <- c(); ctrl_tab <- NULL
for (i in 1:(length(src) - 1)) for (j in (i + 1):length(src)) {
  x <- cu[cu$stratum %in% c(src[i], src[j]), ]
  a <- as.numeric(auc(roc(x$stratum == src[i], x$s2, quiet = TRUE)))
  out <- c(out, max(a, 1 - a)); cat(src[i], "vs", src[j], ":", round(max(a, 1 - a), 3), "\n")
  ctrl_tab <- rbind(ctrl_tab, data.frame(group_a = src[i], group_b = src[j], AUC = round(max(a, 1 - a), 3)))
}
cat("Median control-vs-control AUC:", round(median(out), 2), "\n")   # expect 0.77

# =============================================================================
# ---- 12. Save all tables (.csv) and figures (.svg and .pdf) -----------------
# =============================================================================
out_dir <- "output"
dir.create(file.path(out_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
wcsv <- function(x, name) write.csv(x, file.path(out_dir, "tables", paste0(name, ".csv")), row.names = FALSE)

# ---- Tables ------------------------------------------------------------------
# Table 2 is written in section 14, after the held-out analysis
wcsv(merge(tab1, sens_tab, by = "cancer", sort = FALSE), "ExtendedDataTable1_by_cancer_type")
wcsv(within_tab, "ExtendedDataFig3_same_cohort")
cov_tab <- do.call(rbind, lapply(split(d, d$stratum), function(g) data.frame(
  stratum = g$stratum[1], cases = sum(g$y), controls = sum(1 - g$y),
  t(sapply(AN, function(a) round(100 * mean(!is.na(g[[a]]))))))))
wcsv(cov_tab, "SupplementaryTable1_analyte_coverage")
wcsv(stage_tab, "Fig2c_stage_AUC"); wcsv(sens_tab, "Fig3a_sensitivity_95pct_specificity")
wcsv(surv_tab, "ExtendedDataFig6_survival_hazard_ratios")
# Power of each cancer-type Cox model to detect its own HR per s.d. (Schoenfeld 1983; two-sided alpha 0.05)
surv_pow <- transform(surv_tab, power = round(pnorm(sqrt(deaths) * abs(log(HR)) - qnorm(0.975)), 2),
                      deaths_for_80pct = ceiling((qnorm(0.975) + qnorm(0.8))^2 / log(HR)^2))
cat("\n== Survival: power by cancer type ==\n"); print(surv_pow[, c("group", "HR", "deaths", "power", "deaths_for_80pct")])
wcsv(surv_pow, "ExtendedDataFig6_survival_power"); wcsv(ctrl_tab, "Control_group_vs_control_group_AUCs")
wcsv(data.frame(model = c("Combined score (all-sample Z)", "Missing-analyte pattern, all samples"),
                AUC = c(auc_comb[1], miss_all)), "Other_AUCs")

# ---- Figure helpers (Arial 9.5 pt everywhere, panel letters bold; lines 0.5 pt; within 7.5 x 9.95 in) ----
LW <- 0.5 / 0.75   # line width 0.5 pt (R lwd 1 = 0.75 pt); data curves keep their own, heavier widths
axis <- function(side, ..., lwd = LW) graphics::axis(side, ..., lwd = lwd)
plot0 <- function(..., axes = TRUE, xaxt = par("xaxt"), yaxt = par("yaxt"), bty = par("bty")) {
  plot(..., axes = FALSE)   # axes and frame redrawn at 0.5 pt
  if (axes) { if (xaxt != "n") axis(1); if (yaxt != "n") axis(2); if (bty != "n") box(bty = bty, lwd = LW) } }
COL <- c(Controls = "#9E9E9E", Mesothelioma = "#E69F00", Glioblastoma = "#56B4E9", Pancreas = "#009E73",
         Lung = "#0072B2", Prostate = "#D55E00", Colon = "#CC79A7", Breast = "#F0E442", Liver = "#7F3C8D")
CASE <- "#0072B2"; GREEN <- "#009E73"; ORANGE <- "#D55E00"; GREY <- "#6B6B6B"
save_fig <- function(name, w, h, draw) {
  for (ext in c("svg", "pdf")) {
    f <- file.path(out_dir, "figures", paste0(name, ".", ext))
    # all text in Arial at 9.5 pt; SVG keeps text as editable Arial text
    if (ext == "svg") svglite::svglite(f, width = w, height = h, pointsize = 9.5, system_fonts = list(sans = "Arial"))
    else cairo_pdf(f, width = w, height = h, pointsize = 9.5, family = "Arial")
    par(cex = 1, cex.axis = 1, cex.lab = 1, cex.main = 1, las = 1, mgp = c(2.2, 0.6, 0), tcl = -0.3, bty = "l", lwd = LW)
    draw(); dev.off()
  }
}
LET <- 1   # panel letters 9.5 pt bold
letter <- function(l) { pl <- par("plt"); mtext(l, side = 3, line = 0.8, font = 2, cex = LET, adj = -(pl[1] - 0.01) / (pl[2] - pl[1])) }
fmtn <- function(x) formatC(x, big.mark = ",", format = "d")
fp <- function(q) ifelse(q < 1e-4, "< 0.0001", ifelse(q < 0.001, sprintf("%.4f", q), ifelse(q < 0.1, sprintf("%.3f", q), sprintf("%.2f", q))))
title_l <- function(t) mtext(t, side = 3, adj = 0, line = 0.3, cex = 1)
ci_h <- function(x, lo, hi, y, col) segments(lo, y, hi, y, col = col, lwd = LW)

# ---- Figure 2 ----------------------------------------------------------------
groups <- c("Controls", types)
d$grp <- ifelse(d$y == 0, "Controls", d$CANCER)
o <- order(match(d$grp, groups), d$combc); dd <- d[o, ]
save_fig("Figure2", 7.2, 7.8, function() {
  layout(matrix(c(1, 1, 2, 2, 3, 3, 4, 4, 5, 6), ncol = 2, byrow = TRUE), heights = c(0.8, 0.12, 0.85, 0.55, 1.75), widths = c(1.3, 1)); par(cex = 1)
  n <- nrow(dd); v <- ifelse(is.na(dd$combc), 0, dd$combc)
  par(mar = c(0.2, 6, 2, 5))
  plot0(NA, xlim = c(0.5, n + 0.5), ylim = range(v), xaxs = "i", xaxt = "n", yaxt = "n", xlab = "", ylab = "Combined Z", bty = "n")
  axis(2, at = c(-2, 0, 2, 4, 6))
  segments(1:n, 0, 1:n, v, col = ifelse(v >= 0, "#C0392B", "#2C7FB8"), lwd = LW); abline(h = 0, lwd = LW)
  letter("a"); title_l("Every sample: 2,555 cancer cases and 1,670 controls")
  par(mar = c(0.2, 6, 0.2, 5))
  image(1:n, 1, matrix(match(dd$grp, groups)), col = COL[groups], zlim = c(1, length(groups)), axes = FALSE, xlab = "", ylab = "")
  par(mar = c(0.5, 6, 0.2, 5))
  Z <- as.matrix(dd[, paste0(AN, "_zc")]); Z[Z > 6] <- 6; Z[Z < -3] <- -3
  pal <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(91)
  brk <- c(seq(-3, 0, length.out = 31), seq(0, 6, length.out = 62)[-1])
  image(1:n, 1:4, Z[, 4:1], col = pal, breaks = brk, axes = FALSE, xlab = "", ylab = "")
  na <- which(is.na(Z[, 4:1]), arr.ind = TRUE); rect(na[, 1] - 0.5, na[, 2] - 0.5, na[, 1] + 0.5, na[, 2] + 0.5, col = "#D9D9D9", border = NA)
  axis(2, at = 1:4, labels = rev(AN), tick = FALSE)
  axis(4, at = 1:4, labels = fmtn(rev(colSums(!is.na(Z)))), tick = FALSE)
  par(mar = c(0, 6, 0, 5)); plot.new()
  legend(-0.02, 1, legend = c(groups, "Not measured"), fill = c(COL[groups], "#D9D9D9"), border = NA, ncol = 3, bty = "n", x.intersp = 0.5, xpd = TRUE)
  kx <- seq(0.78, 0.98, length.out = 92); rect(kx[-92], 0.42, kx[-1], 0.66, col = pal, border = NA)
  text(0.88, 0.85, "Analyte Z-score"); text(c(0.78, 0.78 + 0.2 / 3, 0.98), 0.24, c("\u22123", "0", "+6"))
  # b: combined Z by group (box 25-75%, whiskers 5-95%)
  par(mar = c(3.5, 9, 2, 1))
  vals <- c(list(d$combc[d$y == 0]), lapply(types, function(t) d$combc[d$y == 1 & d$CANCER == t]))
  vals <- lapply(vals, function(x) x[!is.na(x)]); pos <- length(vals):1
  st <- sapply(vals, quantile, probs = c(.05, .25, .5, .75, .95))
  plot0(NA, xlim = c(-3, 7.6), ylim = c(0.4, length(vals) + 1.3), yaxt = "n", xaxt = "n", xlab = "Combined Z-score (relative to controls)", ylab = ""); axis(1, at = c(-2, 0, 2, 4, 6))
  for (i in seq_along(vals)) { segments(st[1, i], pos[i], st[5, i], pos[i])
    rect(st[2, i], pos[i] - 0.3, st[4, i], pos[i] + 0.3, col = COL[groups[i]], border = "#333333")
    segments(st[3, i], pos[i] - 0.3, st[3, i], pos[i] + 0.3, lwd = 1.5) }
  abline(v = 0, lty = 2, col = GREY)
  axis(2, at = pos, labels = paste0(groups, " (", fmtn(sapply(vals, length)), ")"), tick = FALSE)
  text(5.4, pos[-1], "***", adj = 0); text(7.6, length(vals) + 0.95, "***P < 0.0001 vs controls", adj = 1)
  letter("b"); title_l("Elevated in all eight cancer types")
  # c: stage AUC
  par(mar = c(3.5, 6.2, 2, 1)); sets <- c("All cancers", "Lung", "Prostate", "Colon", "Breast")
  plot0(NA, xlim = c(0.62, 1.005), ylim = c(0.5, length(sets) + 1.6), yaxt = "n", xlab = "AUC (95% CI)", ylab = "")
  for (j in seq_along(sets)) for (k in 1:2) {
    g <- c("I-II", "III-IV")[k]; r <- stage_tab[stage_tab$cancer == sets[j] & stage_tab$stage == g, ]
    yy <- length(sets) + 1 - j + c(0.15, -0.15)[k]; cl <- c(CASE, ORANGE)[k]
    ci_h(r$AUC, r$lo, r$hi, yy, cl); points(r$AUC, yy, pch = c(16, 15)[k], col = cl) }
  axis(2, at = length(sets):1, labels = sets, tick = FALSE)
  for (j in seq_along(sets)) { n12 <- stage_tab$cases[stage_tab$cancer == sets[j]]
    text(0.625, length(sets) + 1 - j + c(0.15, -0.15), paste0("n = ", fmtn(n12)), adj = 0, col = c(CASE, ORANGE), cex = 1) }
  legend("topleft", c("Stage I\u2013II", "Stage III\u2013IV"), pch = c(16, 15), col = c(CASE, ORANGE), bty = "n")
  letter("c"); title_l("Stage I\u2013II cancers are detected")
})

# ---- PPV helper (Figure 3c) -------------------------------------------------
pv_curve <- function() {
  p <- 10^seq(-3, log10(0.3), length.out = 300); pv <- function(se, sp) 100 * se * p / (se * p + (1 - sp) * (1 - p))
  plot0(100 * p, pv(se_s, sp_s), type = "l", log = "x", col = CASE, lwd = 1.6, ylim = c(0, 100), xaxt = "n",
       xlab = "Cancer prevalence (%)", ylab = "Positive predictive value (%)")
  lines(100 * p, pv(se_u, sp_u), col = GREEN, lwd = 1.6, lty = 2)
  axis(1, at = c(0.1, 0.5, 2, 7, 30), labels = c("0.1", "0.5", "2", "7", "30")); abline(v = c(0.5, 2, 7), col = "#BDBDBD")
  sx <- c(0.005, 0.02, 0.07)
  points(100 * sx, pv(se_s, sp_s)[sapply(sx, function(z) which.min(abs(p - z)))], pch = 16, col = CASE)
  points(100 * sx, pv(se_u, sp_u)[sapply(sx, function(z) which.min(abs(p - z)))], pch = 17, col = GREEN)
  text(100 * sx[1] * 0.93, 100, "Screening", col = "#4D4D4D", adj = 1)
  text(100 * sx[2] * 0.93, 90, "High risk", col = "#4D4D4D", adj = 1)
  text(100 * sx[3] * 1.07, 100, "Symptomatic", col = "#4D4D4D", adj = 0, xpd = TRUE)
  legend("bottomright", c("Supervised", "Unsupervised"), col = c(CASE, GREEN), lty = c(1, 2), pch = c(16, 17), lwd = 1.6, bty = "n", text.col = c(CASE, "#007A5A"))
}

# ---- Extended Data Fig. 6: survival (moved from main Figure 4) ---------------
save_fig("ExtendedDataFig6", 7.2, 3.0, function() {
  par(mar = c(3.5, 10, 2, 11.5))
  st <- surv_tab[c(1, order(-surv_tab$HR[-1]) + 1), ]; yy <- nrow(st):1
  par(mar = c(3.5, 10, 2, 11.5))
  plot0(NA, xlim = c(0.7, 4.6), ylim = c(0.5, nrow(st) + 0.6), log = "x", yaxt = "n", xaxt = "n", xlab = "Adjusted hazard ratio per s.d. of score", ylab = "")
  axis(1, at = c(1, 2, 4)); abline(v = 1, lty = 2, col = GREY)
  for (i in seq_len(nrow(st))) { cl <- ifelse(i == 1, "black", CASE); ci_h(st$HR[i], st$lo[i], st$hi[i], yy[i], cl)
    points(st$HR[i], yy[i], pch = ifelse(i == 1, 18, 16), col = cl, cex = ifelse(i == 1, 1.5, 1.1))
    mtext(sprintf("%.2f (%.2f\u2013%.2f)", st$HR[i], st$lo[i], st$hi[i]), side = 4, at = yy[i], line = 0.5, adj = 0, las = 1)
    mtext(fp(st$P[i]), side = 4, at = yy[i], line = 8.2, adj = 0, las = 1) }
  mtext("HR (95% CI)", side = 4, at = nrow(st) + 0.7, line = 0.5, adj = 0, las = 1)
  mtext("P", side = 4, at = nrow(st) + 0.7, line = 8.2, adj = 0, las = 1, font = 3)
  axis(2, at = yy, labels = paste0(st$group, " (", fmtn(st$patients), "/", fmtn(st$deaths), ")"), tick = FALSE)
  title_l("Higher score, shorter survival")
})

# ---- Extended Data Figure 1: ROC curves ---------------------------------------
save_fig("ExtendedDataFig1", 7.2, 5.2, function() {
  ord <- sens_tab$cancer[sens_tab$cancer != "All cancers"][order(-sens_tab$sens[sens_tab$cancer != "All cancers"])]
  RL <- lapply(ord, function(t) {
    ca <- d[d$y == 1 & d$CANCER == t & !is.na(d$combc), ]; co <- d[d$y == 0 & d$Matrix %in% unique(ca$Matrix) & !is.na(d$combc), ]
    r <- roc(c(rep(1, nrow(ca)), rep(0, nrow(co))), c(ca$combc, co$combc), quiet = TRUE, direction = "<")
    fpr <- 100 * (1 - r$specificities); o2 <- order(fpr, r$sensitivities); a <- tab1[tab1$cancer == t, ]
    list(t = t, fpr = fpr[o2], tpr = 100 * r$sensitivities[o2], s5 = sens_tab$sens[sens_tab$cancer == t],
         lab = sprintf("%s, %.3f (%.3f\u2013%.3f)", t, a$AUC, a$AUC_lo, a$AUC_hi)) })
  layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 0.3)); par(cex = 1)
  # a: full ROC curves on linear axes
  par(mar = c(3.5, 3.8, 2.5, 1))
  plot0(NA, xlim = c(0, 100), ylim = c(0, 100), xlab = "False-positive rate (%)", ylab = "Sensitivity (%)", xaxs = "i", yaxs = "i")
  abline(0, 1, lty = 3, col = GREY); abline(v = 5, lty = 2, col = GREY)
  for (x in RL) { lines(x$fpr, x$tpr, type = "s", col = COL[x$t], lwd = 1.5); points(5, x$s5, pch = 21, bg = COL[x$t], col = "black") }
  letter("a"); title_l("Full ROC curves")
  # b: the low false-positive region (0.1-10%) on a logarithmic axis
  par(mar = c(3.5, 3.8, 2.5, 1))
  plot0(NA, xlim = c(0.1, 10), ylim = c(0, 100), log = "x", xaxt = "n", xlab = "False-positive rate (%, log scale)", ylab = "Sensitivity (%)")
  axis(1, at = c(0.1, 1, 5, 10), labels = c("0.1", "1", "5", "10")); abline(v = 5, lty = 2, col = GREY)
  for (x in RL) { lines(pmax(x$fpr, 0.1), x$tpr, type = "s", col = COL[x$t], lwd = 1.5); points(5, x$s5, pch = 21, bg = COL[x$t], col = "black") }
  letter("b"); title_l("Low false-positive region")
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = sapply(RL, `[[`, "lab"), col = COL[ord], lwd = 1.5, bty = "n", ncol = 2, title = "Cancer type, AUC (95% CI)")
})

# ---- Extended Data Figure 3: cases vs same-cohort controls --------------------
save_fig("ExtendedDataFig3", 7.2, 3.6, function() {
  w <- within_tab; yy <- nrow(w):1
  par(mar = c(3.5, 15, 2, 9))
  plot0(NA, xlim = c(0.3, 1.04), ylim = c(0.5, nrow(w) + 0.5), yaxt = "n", xlab = "AUC (95% CI)", ylab = "")
  mtext(sprintf("%.3f (%.3f\u2013%.3f)", w$AUC, w$lo, w$hi), side = 4, at = yy, line = 0.6, adj = 0, las = 1)
  mtext("AUC (95% CI)", side = 4, at = nrow(w) + 0.75, line = 0.6, adj = 0, las = 1)
  abline(v = 0.5, lty = 2, col = GREY)
  for (i in seq_len(nrow(w))) { ci_h(w$AUC[i], w$lo[i], w$hi[i], yy[i], CASE)
    points(w$AUC[i], yy[i], pch = ifelse(w$other_study[i], 22, 16), col = CASE, bg = "white") }
  lab3 <- c("Lung, NCI-MD", "Lung, Colorado", "Prostate, urine", "Liver, NCI-MD", "Prostate, plasma", "Liver, SCCS",
            "Colon, SCCS controls", "Breast, NCI-MD controls")
  axis(2, at = yy, labels = paste0(lab3, " (", w$cases, "/", w$controls, ")"), tick = FALSE)
  legend(0.53, nrow(w) + 0.6, c("Same-cohort controls", "Controls from another cohort"), pch = c(16, 22), col = CASE, pt.bg = "white", bty = "n", cex = 1)
  title_l("Cases vs controls from the same cohort")
})
# ---- 13. Additional analyses: held-out studies, subgroups, demographics, stage
# Uses objects from sections 1-12.

# 13a. Leave-one-study-out validation (Extended Data Fig. 4, Table 2) ------------------------------------------
# A study is one cancer type in one cohort and sample type, with its own controls
# where they exist. For each held-out study, Z-scores are standardized with the
# remaining studies only, models are fitted on the remaining studies only, and the
# 95%-specificity threshold is set on the remaining controls only.
set.seed(2026)
studies <- sort(unique(d$stratum))
logv <- function(v) ifelse(v > 0, log(v), NA)
lab <- vector("list", length(studies))
d$loso_comb <- NA; d$loso_gmm <- NA; d$loso_rf <- NA
d$loso_pos_comb <- NA; d$loso_pos_gmm <- NA; d$loso_pos_rf <- NA
for (k in seq_along(studies)) {
  te <- d$stratum == studies[k]; tr <- !te
  Z <- matrix(NA, nrow(d), length(AN), dimnames = list(NULL, AN))
  for (a in AN) { L <- logv(d[[a]])
    for (m in unique(d$Matrix)) { i <- d$Matrix == m; j <- i & tr
      if (sum(!is.na(L[j])) > 10) Z[i, a] <- (L[i] - mean(L[j], na.rm = TRUE)) / sd(L[j], na.rm = TRUE) } }
  cs <- clip(rowMeans(Z, na.rm = TRUE)); cs[is.nan(cs)] <- NA
  ok <- !is.na(cs)
  # combined score: threshold = 95th percentile of training controls of the same sample type
  thr <- tapply(cs[tr & d$y == 0], d$Matrix[tr & d$y == 0], quantile, probs = 0.95, na.rm = TRUE)
  d$loso_comb[te] <- cs[te]; d$loso_pos_comb[te] <- cs[te] > thr[d$Matrix[te]]   # NA where no training controls of that sample type
  # unsupervised GMM fitted on training scores only (no labels)
  g <- Mclust(cs[tr & ok], G = 1:6, modelNames = "V", verbose = FALSE)
  el <- g$parameters$mean > median(cs[tr & ok])
  pz <- rep(NA, nrow(d)); pz[te & ok] <- rowSums(predict(g, cs[te & ok])$z[, el, drop = FALSE])
  d$loso_gmm[te] <- pz[te]; d$loso_pos_gmm[te] <- pz[te] > 0.5
  # supervised random forest; threshold at 95% specificity among training controls (out-of-bag)
  Xk <- data.frame(Z, comb = cs, d[, c("AGE", "BMI", "SEXCAT", "RACECAT", "SMOKINGCAT2")])
  Xk[] <- lapply(Xk, function(v) suppressWarnings(as.numeric(v)))
  fit <- ranger(x = Xk[tr & ok, ], y = factor(d$y[tr & ok]), num.trees = 500, min.node.size = 2,
                probability = TRUE, na.action = "na.learn", seed = 2026)
  oob <- fit$predictions[, "1"]; thr_rf <- quantile(oob[d$y[tr & ok] == 0], 0.95, na.rm = TRUE)
  pr <- rep(NA, nrow(d)); pr[te & ok] <- predict(fit, Xk[te & ok, ])$predictions[, "1"]
  d$loso_rf[te] <- pr[te]; d$loso_pos_rf[te] <- pr[te] > thr_rf
  yt <- d$y[te & ok]
  au <- function(s) if (length(unique(yt)) == 2) auc_ci(yt, s[te & ok]) else c(AUC = NA, lo = NA, hi = NA)
  sen <- function(p) { k1 <- sum(p[te & ok & d$y == 1], na.rm = TRUE); n1 <- sum(te & ok & d$y == 1); if (n1) wilson(k1, n1) else c(NA, NA, NA) }
  spe <- function(p) { n0 <- sum(te & ok & d$y == 0); if (n0) wilson(sum(!p[te & ok & d$y == 0], na.rm = TRUE), n0) else c(NA, NA, NA) }
  pc <- d$loso_pos_comb; pg <- d$loso_pos_gmm; pf <- d$loso_pos_rf
  if (all(is.na(pc[te]))) { sen <- spe <- function(p) c(NA, NA, NA) }   # threshold not estimable
  lab[[k]] <- data.frame(study = studies[k], cases = sum(te & ok & d$y == 1), controls = sum(te & ok & d$y == 0),
    not_scored = sum(te & !ok),
    AUC_comb = au(cs)[1], AUC_comb_lo = au(cs)[2], AUC_comb_hi = au(cs)[3],
    AUC_rf = au(pr)[1], AUC_rf_lo = au(pr)[2], AUC_rf_hi = au(pr)[3],
    sens_comb = sen(pc)[1], sens_comb_lo = sen(pc)[2], sens_comb_hi = sen(pc)[3],
    spec_comb = spe(pc)[1], sens_gmm = sen(pg)[1], spec_gmm = spe(pg)[1],
    sens_rf = sen(pf)[1], spec_rf = spe(pf)[1], row.names = NULL)
}
loso_tab <- do.call(rbind, lab)
sc <- !is.na(d$loso_comb) & !is.na(d$loso_pos_comb)       # studies with an estimable threshold
pool_row <- function(lbl, s, p) { a <- auc_ci(d$y[sc], s[sc])
  data.frame(score = lbl, AUC = a[1], AUC_lo = a[2], AUC_hi = a[3],
             sens = wilson(sum(p[sc & d$y == 1]), sum(sc & d$y == 1))[1], sens_lo = wilson(sum(p[sc & d$y == 1]), sum(sc & d$y == 1))[2], sens_hi = wilson(sum(p[sc & d$y == 1]), sum(sc & d$y == 1))[3],
             spec = wilson(sum(!p[sc & d$y == 0]), sum(sc & d$y == 0))[1], spec_lo = wilson(sum(!p[sc & d$y == 0]), sum(sc & d$y == 0))[2], spec_hi = wilson(sum(!p[sc & d$y == 0]), sum(sc & d$y == 0))[3], row.names = NULL) }
loso_pool <- rbind(pool_row("Combined score", d$loso_comb, d$loso_pos_comb),
                   pool_row("Unsupervised model", d$loso_gmm, d$loso_pos_gmm),
                   pool_row("Supervised random forest", d$loso_rf, d$loso_pos_rf))
loso_pool$cases <- sum(sc & d$y == 1); loso_pool$controls <- sum(sc & d$y == 0)
cat("\n== Leave-one-study-out validation ==\n"); print(loso_tab, digits = 3); print(loso_pool)

# 13b. Detection and specificity by subgroup (Extended Data Fig. 5) (combined Z-score, 95% specificity threshold)
d$sex_g <- factor(ifelse(d$SEXCAT == 0, "Male", ifelse(d$SEXCAT == 1, "Female", NA)), levels = c("Male", "Female"))
ag <- suppressWarnings(as.numeric(d$AGE))
d$age_g <- cut(ag, c(-Inf, 54, 64, 74, Inf), labels = c("<55", "55–64", "65–74", "≥75"))
d$race_g <- factor(c("White", "Black", "Other")[as.numeric(d$RACECAT) + 1], levels = c("White", "Black", "Other"))
d$smk_g <- factor(c("Never", "Former", "Current")[as.numeric(d$SMOKINGCAT2) + 1], levels = c("Never", "Former", "Current"))
sub_tab <- do.call(rbind, lapply(names(c(sex_g = 1, age_g = 1, race_g = 1, smk_g = 1)), function(v) {
  lv <- levels(d[[v]])
  do.call(rbind, lapply(lv, function(l) {
    ca <- d$y == 1 & d[[v]] %in% l & !is.na(d$combc); co <- d$y == 0 & d[[v]] %in% l & !is.na(d$combc)
    s <- wilson(sum(d$pos[ca]), sum(ca)); p <- if (sum(co) > 0) wilson(sum(!d$pos[co]), sum(co)) else c(NA, NA, NA)
    data.frame(variable = c(sex_g = "Sex", age_g = "Age (years)", race_g = "Race", smk_g = "Smoking")[v], group = l,
               cases = sum(ca), sens = s[1], sens_lo = s[2], sens_hi = s[3],
               controls = sum(co), spec = p[1], spec_lo = p[2], spec_hi = p[3], row.names = NULL) })) }))
cat("\n== Subgroups ==\n"); print(sub_tab)

# 13c. Adjustment for demographic confounders (Extended Data Table 2) --------------------------------
# For each cancer type versus controls of the same sample type: cross-validated AUC of
# demographics alone (age, sex, smoking, race, BMI), the combined score alone, and both;
# plus the odds ratio per s.d. of the combined score with and without adjustment (all cancers).
d$zs <- (d$comb - mean(d$comb)) / sd(d$comb)
dd <- d; dd$AGEn <- suppressWarnings(as.numeric(d$AGE)); dd$BMIn <- suppressWarnings(as.numeric(d$BMI))
cvauc <- function(sub, f) { set.seed(2026); fo <- sample(rep(1:5, length.out = nrow(sub))); p <- rep(NA, nrow(sub))
  for (i in 1:5) { m <- suppressWarnings(glm(f, binomial, data = sub[fo != i, ])); p[fo == i] <- suppressWarnings(predict(m, sub[fo == i, ], type = "response")) }
  auc_ci(sub$y, p) }
adj_tab <- do.call(rbind, lapply(c("All cancers", "Lung", "Prostate", "Colon", "Breast", "Liver", "Mesothelioma", "Glioblastoma", "Pancreas"), function(t) {
  ca <- dd$y == 1 & (dd$CANCER == t | t == "All cancers"); mx <- unique(dd$Matrix[ca])
  sub <- dd[ca | (dd$y == 0 & dd$Matrix %in% mx), ]
  cv <- c("AGEn", "sex_g", "smk_g", "race_g", "BMIn")
  cv <- cv[sapply(cv, function(x) sum(!is.na(sub[[x]][sub$y == 1])) > 0.8 * sum(sub$y == 1) && length(unique(na.omit(sub[[x]][sub$y == 1]))) > 1 && length(unique(na.omit(sub[[x]][sub$y == 0]))) > 1)]
  if (t == "Breast") cv <- setdiff(cv, "sex_g")   # all breast-comparison controls are male
  if (length(unique(sub$Matrix)) > 1) cv <- c(cv, "Matrix")
  sub <- sub[complete.cases(sub[, c("y", "zs", cv)]), ]
  for (x in cv) if (is.factor(sub[[x]])) sub[[x]] <- droplevels(sub[[x]])
  a0 <- cvauc(sub, as.formula(paste("y ~", paste(cv, collapse = " + "))))
  a1 <- auc_ci(sub$y, sub$zs)
  a2 <- cvauc(sub, as.formula(paste("y ~ zs +", paste(cv, collapse = " + "))))
  data.frame(cancer = t, covariates = paste(sub("n$", "", sub("_g$", "", cv)), collapse = ", "), cases = sum(sub$y), controls = sum(!sub$y),
             AUC_demo = a0[1], AUC_demo_lo = a0[2], AUC_demo_hi = a0[3], AUC_score = a1[1], AUC_score_lo = a1[2], AUC_score_hi = a1[3],
             AUC_both = a2[1], AUC_both_lo = a2[2], AUC_both_hi = a2[3], row.names = NULL) }))
cv_all <- c("AGEn", "sex_g", "smk_g", "race_g", "BMIn", "Matrix"); sa <- dd[complete.cases(dd[, c("y", "zs", cv_all)]), ]
orf <- function(f) { b <- coef(summary(glm(f, binomial, data = sa)))["zs", ]; round(c(OR = exp(b[1]), lo = exp(b[1] - 1.96 * b[2]), hi = exp(b[1] + 1.96 * b[2])), 2) }
or_un <- orf(y ~ zs); or_adj <- orf(as.formula(paste("y ~ zs +", paste(cv_all, collapse = " + "))))
cat("\n== Demographics vs score (cross-validated AUC) ==\n"); print(adj_tab)
cat("OR per s.d., all cancers (n =", nrow(sa), "): unadjusted", or_un, " adjusted", or_adj, "\n")

# 13d. Detection by individual stage within cancer type (Extended Data Fig. 2) ------------------------
stg_tab <- do.call(rbind, lapply(c("Lung", "Prostate", "Colon", "Breast"), function(t) {
  do.call(rbind, lapply(1:4, function(s) {
    ca <- d$y == 1 & d$CANCER == t & d$STAGECAT %in% s & !is.na(d$combc)
    if (sum(ca) < 5) return(NULL)
    co <- d$y == 0 & d$Matrix %in% unique(d$Matrix[ca]) & !is.na(d$combc)
    w <- wilson(sum(d$pos[ca]), sum(ca)); a <- auc_ci(c(rep(1, sum(ca)), rep(0, sum(co))), c(d$combc[ca], d$combc[co]))
    data.frame(cancer = t, stage = c("I", "II", "III", "IV")[s], cases = sum(ca), detected = sum(d$pos[ca]),
               sens = w[1], lo = w[2], hi = w[3], AUC = a[1], AUC_lo = a[2], AUC_hi = a[3], row.names = NULL) })) }))
cat("\n== Detection by stage ==\n"); print(stg_tab)

wcsv(loso_tab, "ExtendedDataFig4_held_out_studies"); wcsv(loso_pool, "Held_out_pooled_Table2_Fig3b")
wcsv(sub_tab, "ExtendedDataFig5_subgroups"); wcsv(adj_tab, "ExtendedDataTable3_demographics_vs_score")
wcsv(stg_tab, "ExtendedDataFig2_stage_within_type")

# ---- 14. Figures added in version 15 ----------------------------------------
# Fig. 1 (participant flow and study design), Extended Data Figs. 2, 4, 5 and 6. Uses helpers from section 12.

# Fig. 1: a, participants and samples (body figure with the eight cancer sites; participant flow, STARD);
# b, measurement and analysis workflow. Uses helpers from section 12.
library(grid)
# Body outline: smooth vector trace of a full-body silhouette (pixel units, y down, 298 x 740 frame).
# Organs are original drawings placed on it; the figure uses flat colours (no gradients or shadows).
SIL <- data.frame(
  x = c(143.6,148.8,153.5,157.9,161.6,165.1,168.2,170.9,173.5,175.8,177.6,179.2,180.2,180.9,180.6,179.9,180.9,183.2,
  183.9,183.3,181.6,179.5,177.0,174.3,173.1,171.6,170.4,169.9,169.9,170.8,173.7,177.4,181.0,184.5,187.9,191.4,
  194.6,198.4,201.9,205.6,210.0,214.1,217.9,221.4,224.7,227.7,230.5,232.9,235.2,237.2,239.1,240.7,242.2,243.6,
  244.6,245.7,245.9,245.8,245.1,244.9,245.1,246.1,247.5,248.6,249.8,250.7,251.7,252.5,253.4,253.9,253.9,254.7,
  254.9,254.5,254.8,256.0,257.4,258.5,259.6,259.9,260.6,261.1,261.8,261.9,261.9,262.1,262.8,262.9,263.6,263.9,
  263.9,264.2,264.9,265.8,267.2,269.4,271.6,274.0,276.0,277.7,279.1,280.0,281.0,282.2,283.7,285.4,287.0,284.7,
  280.5,277.3,274.5,275.1,275.8,275.9,276.1,276.8,274.9,272.0,270.3,269.1,267.7,266.1,266.1,266.0,265.9,264.8,
  261.2,259.8,258.6,256.6,255.9,254.1,251.1,248.1,245.1,244.9,244.9,244.8,244.2,243.8,243.1,242.9,242.9,242.5,
  241.9,242.7,243.6,243.9,243.4,242.1,240.6,239.2,237.8,236.5,235.3,234.3,233.1,231.8,230.6,229.4,228.1,227.0,
  225.9,225.0,224.1,223.9,223.9,223.9,223.9,223.2,221.6,219.9,218.2,216.8,215.5,214.1,211.4,210.1,209.9,209.9,
  209.4,208.6,207.9,207.9,207.9,207.9,207.9,207.9,207.9,207.9,207.9,208.9,209.8,210.1,210.5,209.9,210.8,211.8,
  212.6,213.6,214.3,215.5,216.2,217.4,218.1,219.2,219.9,220.7,221.6,222.0,222.7,223.5,223.9,224.0,224.7,224.9,
  224.9,224.9,224.9,224.9,224.2,223.9,223.8,223.0,222.1,221.9,221.5,220.9,220.9,220.9,221.6,222.0,222.8,223.0,
  223.7,223.9,223.9,225.0,226.4,227.6,228.3,229.5,229.9,230.3,230.9,230.9,231.6,231.9,231.9,231.9,231.9,231.9,
  231.9,231.9,231.9,231.9,231.9,231.9,231.9,231.9,231.9,231.9,231.9,231.9,232.0,233.3,234.7,236.4,238.5,240.8,
  242.9,245.1,247.3,249.7,251.7,254.1,256.4,258.5,260.9,263.2,265.8,268.6,271.5,273.7,274.8,273.3,270.5,266.5,
  262.1,258.6,254.2,250.2,247.4,244.3,240.9,236.9,233.7,231.0,228.7,226.3,224.2,221.8,219.2,216.6,213.6,210.4,
  207.4,204.8,202.8,201.9,201.9,202.6,202.6,201.9,202.1,202.8,202.8,202.1,201.8,201.0,200.1,199.7,198.6,197.8,
  197.0,196.0,195.2,193.9,192.7,191.3,189.6,187.6,186.0,184.5,183.3,182.3,181.9,181.9,181.9,181.9,181.9,182.4,
  183.4,183.9,183.6,182.1,180.4,179.3,178.1,177.9,177.4,176.9,176.4,175.5,174.0,172.3,170.6,168.9,167.5,166.1,
  164.6,163.4,162.1,160.9,159.8,158.8,157.7,156.5,155.6,154.4,153.7,152.4,149.8,148.4,147.7,146.5,145.7,144.7,
  143.7,142.5,141.7,140.5,139.5,138.1,136.8,135.5,134.1,132.6,131.1,129.3,127.6,126.5,125.9,125.9,125.9,125.6,
  124.3,123.0,121.5,120.2,120.9,121.7,122.1,122.8,123.1,123.8,123.9,123.8,123.0,122.3,121.1,119.6,118.1,116.4,
  114.8,113.2,111.9,110.8,109.8,108.9,108.0,107.5,106.7,106.0,105.4,104.6,103.9,103.9,103.9,104.3,104.8,104.3,
  104.7,105.7,105.9,105.1,103.0,100.6,97.7,94.7,91.6,88.5,86.0,83.8,81.5,79.3,76.7,74.1,71.1,67.4,63.5,60.5,57.4,
  53.9,49.5,45.9,41.5,37.4,34.5,33.0,33.9,36.2,38.8,41.7,44.2,46.7,49.1,51.4,53.7,56.1,58.4,60.8,63.0,65.2,67.2,
  69.2,71.1,72.8,74.0,75.1,75.8,75.9,75.9,75.4,74.9,74.9,74.6,73.9,73.9,73.9,73.9,73.8,73.0,72.9,72.9,73.0,73.7,
  73.9,73.9,73.9,73.9,74.0,74.8,75.4,76.1,77.0,78.0,79.4,79.9,79.9,79.9,80.4,81.2,81.9,81.9,81.9,81.9,81.6,80.8,
  80.0,79.9,79.2,78.1,77.8,77.2,76.9,76.9,76.9,76.9,76.9,77.5,77.9,77.9,78.3,78.9,79.7,80.1,81.0,81.9,82.7,83.6,
  84.1,85.0,85.8,86.7,87.7,88.3,89.5,89.8,89.2,89.7,89.9,90.6,91.7,91.8,91.1,90.9,90.9,90.9,90.8,90.1,89.9,89.9,
  89.5,88.6,87.9,87.9,87.2,85.1,82.8,81.6,80.1,78.8,77.3,75.6,74.2,73.9,73.9,73.9,73.3,72.8,72.0,71.3,70.1,69.1,
  67.9,66.8,65.5,64.1,63.0,61.7,60.5,59.4,58.0,56.7,55.4,54.0,53.1,53.8,53.9,53.9,53.9,53.9,53.9,53.8,53.1,52.4,
  51.9,51.9,51.9,51.3,47.7,45.3,42.4,40.7,39.4,38.1,36.8,34.0,32.0,31.9,31.8,31.1,29.1,27.9,26.6,24.7,21.2,20.1,
  20.8,21.1,21.8,21.9,21.8,18.3,14.7,10.8,10.7,12.6,14.4,15.8,16.7,17.8,18.7,20.3,22.3,24.5,26.9,29.3,31.1,31.9,
  32.2,32.9,33.7,33.9,33.9,33.9,34.6,34.9,34.9,35.6,35.9,35.9,36.7,37.4,38.3,39.3,40.5,41.9,42.8,42.6,41.9,42.0,
  42.7,43.3,43.9,44.7,45.8,46.8,47.8,48.8,50.1,51.4,52.3,52.0,51.9,51.9,51.9,52.0,53.2,54.4,55.7,57.2,59.0,61.0,
  63.1,65.5,68.2,71.2,74.4,77.6,81.2,85.2,89.3,93.4,96.9,100.2,103.4,106.9,110.2,113.6,117.0,120.6,123.8,125.3,
  124.9,124.2,123.3,121.6,120.2,118.6,115.3,113.0,110.8,109.5,108.9,109.9,112.3,112.1,111.9,111.9,112.7,114.1,
  115.7,117.7,120.2,122.8,125.6,129.0,132.5,136.2,140.8),
  y = c(10.9,10.9,11.5,12.2,13.8,15.5,17.8,20.4,23.0,25.9,29.4,32.9,37.2,41.8,46.7,51.3,55.5,58.4,63.1,67.7,71.3,74.4,
  77.2,79.7,83.7,87.6,91.7,96.3,101.6,105.9,108.2,109.7,111.4,113.2,115.1,116.9,118.7,120.4,122.0,123.5,124.4,
  125.5,127.1,128.7,130.7,133.1,135.5,138.3,141.3,144.5,147.9,151.5,155.2,159.1,163.4,167.6,172.6,177.8,182.2,
  187.3,192.4,196.6,200.5,204.6,208.7,213.1,217.2,221.6,226.0,230.8,236.0,240.6,245.6,250.4,255.1,259.2,263.1,
  267.1,271.2,276.3,280.9,285.6,290.1,295.3,300.6,305.6,310.1,315.3,319.9,324.8,330.1,335.1,339.5,343.8,347.8,
  350.9,353.8,356.7,359.9,363.4,367.4,371.8,375.9,380.0,383.8,387.2,391.0,393.6,393.1,391.0,392.0,396.6,401.1,
  406.3,411.4,415.8,419.0,416.9,413.3,409.2,405.3,402.1,406.3,411.4,416.6,420.8,420.7,417.1,412.9,411.2,415.6,
  419.1,416.9,415.0,413.0,407.9,402.7,397.4,392.8,387.9,383.5,378.4,373.2,368.4,363.7,359.3,354.8,349.9,345.1,
  341.3,337.5,333.6,329.8,325.9,321.8,317.5,313.4,309.5,305.5,301.4,297.5,293.3,289.3,284.9,280.5,275.4,270.2,
  264.9,259.7,255.1,251.5,247.9,244.4,240.6,236.5,232.6,232.1,236.1,241.1,246.3,251.0,255.6,260.1,265.3,270.6,
  275.8,281.1,286.3,291.6,296.8,302.0,306.3,310.6,315.6,320.2,324.8,329.1,333.4,337.8,342.1,346.6,350.6,355.2,
  359.3,363.7,368.1,372.6,377.1,381.2,386.3,390.7,395.3,400.1,405.3,409.7,414.8,420.1,425.3,430.6,435.8,440.5,
  445.3,450.5,454.8,459.2,464.3,469.2,473.8,479.1,484.3,488.9,493.7,498.2,503.3,507.7,512.8,518.0,522.1,526.0,
  530.1,534.6,538.6,543.6,548.3,553.1,558.3,562.9,567.8,573.1,578.3,583.6,588.8,594.1,599.3,604.6,609.8,615.1,
  620.3,625.6,630.8,636.1,641.3,646.6,651.8,657.0,660.9,664.9,668.4,671.4,674.4,677.5,680.6,683.7,686.6,689.7,
  692.6,695.6,698.7,701.5,704.5,707.3,709.6,712.0,714.9,719.0,722.8,725.2,726.5,727.2,729.1,729.8,728.6,726.2,
  724.0,722.2,720.8,718.9,716.3,713.4,710.5,707.4,704.4,701.7,699.2,697.0,694.9,692.7,690.1,686.7,682.4,677.2,
  672.7,668.0,663.4,658.4,653.9,648.7,644.2,639.3,634.9,630.5,625.7,621.5,617.0,612.5,608.2,603.9,599.9,595.9,
  591.9,588.5,585.2,581.6,577.9,573.8,569.5,564.7,559.4,554.2,548.9,543.7,538.9,534.8,529.9,525.0,521.3,517.6,
  513.6,509.5,504.4,499.8,494.9,490.1,485.8,482.1,478.5,474.9,471.4,467.6,463.8,460.0,455.9,451.9,447.9,443.8,
  439.5,435.3,431.3,427.0,422.9,418.3,414.4,413.0,416.8,421.4,425.4,430.0,434.1,438.5,442.4,447.0,450.9,455.2,
  459.1,463.0,467.1,470.8,474.6,478.4,481.7,485.3,489.4,494.1,499.3,504.6,509.6,513.5,517.4,521.1,525.1,529.5,
  533.9,538.7,543.3,548.4,552.9,558.1,563.3,567.7,572.2,576.3,580.1,583.8,587.4,591.0,594.6,598.7,602.7,607.0,
  611.3,615.6,620.3,625.0,629.4,634.0,638.6,643.1,648.3,653.6,658.3,663.1,667.6,672.2,676.6,681.6,686.1,689.3,
  691.9,694.4,696.7,698.7,700.9,703.7,706.7,709.7,712.7,715.5,718.1,720.2,721.7,723.2,725.4,727.5,729.2,729.1,
  727.5,726.5,725.3,723.2,719.4,715.1,712.1,709.5,707.3,704.5,701.6,698.9,695.9,693.1,690.1,687.2,684.3,681.3,
  678.2,675.0,671.8,668.4,664.9,660.8,656.7,652.2,646.9,641.7,636.9,632.2,626.9,622.0,617.4,612.2,606.9,601.7,
  596.5,592.0,586.9,581.7,576.5,572.0,566.9,561.7,556.4,551.2,546.0,541.5,536.9,532.3,528.2,523.8,520.0,515.2,
  509.9,504.7,499.9,495.5,490.9,485.7,480.4,475.2,470.2,465.8,461.4,456.2,451.6,447.5,442.4,437.8,432.9,427.7,
  422.4,417.2,411.9,407.3,402.4,397.2,392.4,387.7,383.2,378.4,374.2,369.7,365.3,360.8,356.2,351.8,347.4,343.0,
  338.9,334.1,330.1,325.2,320.6,316.0,310.9,306.4,302.2,297.2,292.7,287.7,282.4,277.2,271.9,267.5,262.4,257.2,
  252.4,248.0,243.4,238.2,233.6,230.6,233.2,237.3,241.1,245.0,248.8,252.4,256.1,261.1,266.3,271.6,276.3,281.0,
  285.6,290.0,294.1,298.3,302.3,306.5,310.4,314.2,318.4,322.5,326.4,330.6,334.4,338.4,342.4,346.1,350.6,355.2,
  360.3,365.6,370.8,376.1,381.3,386.6,391.1,395.7,400.3,405.6,410.8,415.4,416.2,419.1,420.0,416.3,412.9,416.7,
  420.8,422.9,419.9,414.7,409.5,405.0,407.1,411.0,415.1,418.3,419.5,415.8,411.4,406.4,401.9,396.7,392.1,393.0,
  394.7,393.8,389.9,386.4,382.9,379.0,374.9,370.5,366.3,362.6,359.4,356.4,353.4,350.6,347.1,342.7,337.7,333.3,
  328.9,323.7,318.4,313.2,308.7,303.7,298.4,293.8,288.9,283.7,279.2,274.8,270.4,266.1,262.0,258.2,253.9,249.0,
  244.4,239.3,234.9,230.1,225.4,221.0,216.9,212.6,208.4,204.1,200.2,196.3,191.9,187.0,181.9,176.7,171.4,166.3,
  162.2,158.2,154.4,150.4,147.1,143.8,140.6,137.7,135.2,133.0,130.9,128.8,127.3,126.0,124.9,123.7,121.9,120.0,
  118.1,116.1,114.3,112.5,110.6,109.0,106.8,103.0,98.4,93.8,89.4,86.0,82.1,78.5,76.5,73.6,70.5,66.5,62.0,57.8,
  54.8,50.5,45.4,40.2,35.9,31.9,28.3,25.1,22.1,19.5,17.1,15.3,13.6,12.1,11.4))
draw_body <- function(x, y, h, lw = 0.75, flat = TRUE) {
  S <- SIL; W <- 298; H <- 740; w <- h * W / H
  pushViewport(viewport(x = unit(x, "in"), y = unit(y, "in"), width = unit(w, "in"), height = unit(h, "in"),
                        just = c("left", "bottom"), xscale = c(0, W), yscale = c(H, 0)))
  skin <- radialGradient(c("#FBE3C4", "#F4CC98", "#E6B27A"), stops = c(0, 0.6, 1), cx1 = 0.5, cy1 = 0.62, r1 = 0, cx2 = 0.5, cy2 = 0.62, r2 = 0.75)
  if (flat) skin <- "#F5D3A8"
  grid.polygon(S$x, S$y, default.units = "native", gp = gpar(fill = skin, col = "#D7A26A", lwd = LW))
  # torso frame -> silhouette pixels
  mx <- function(u) 148.5 + 0.265 * u
  my <- function(v) approx(c(0, 70, 386, 500, 600, 918, 1100, 1400, 1500), c(-6, 12, 88, 118, 140, 235, 283, 358, 385), v, rule = 2)$y
  P <- function(px, py, shape = 1, open = FALSE) { s <- xsplinePoints(xsplineGrob(mx(px), my(py), default.units = "native", shape = shape, open = open))
    list(x = convertX(s$x, "native", TRUE), y = convertY(s$y, "native", TRUE)) }
  dk <- function(k, f = 2) colorRampPalette(c(COL[k], "black"))(5)[f]
  lt <- function(k, f = 5) colorRampPalette(c("white", COL[k]))(10)[f]
  shade <- function(k, f = 5) if (flat) lt(k, f + 1) else radialGradient(c(lt(k, f), COL[k]), cx1 = 0.4, cy1 = 0.6, r1 = 0, cx2 = 0.5, cy2 = 0.5, r2 = 0.75)
  org <- function(px, py, k, f = 5, shape = 1) { p <- P(px, py, shape)
    grid.polygon(p$x, p$y, default.units = "native", gp = gpar(fill = shade(k, f), col = dk(k), lwd = LW)) }
  ln <- function(px, py, col, lwd = LW) grid.lines(mx(px), my(py), default.units = "native", gp = gpar(col = col, lwd = lwd))
  # brain
  org(c(-112,-102,-45,40,104,116,82,0,-82), c(212,138,94,92,134,206,262,278,262), "Glioblastoma", f = 4)
  for (gx in seq(-80, 80, by = 32)) { yy <- seq(120, 255, len = 30); ln(gx + 10 * sin(yy / 10 + gx), yy, dk("Glioblastoma", 2), LW) }
  ln(c(0, 0), c(96, 276), dk("Glioblastoma", 3), LW)
  # trachea, pleura (mesothelioma), lungs
  grid.rect(mx(0), my(540), 0.265 * 26, my(600) - my(470), default.units = "native", gp = gpar(fill = "#EEE6DC", col = "#B79A7C", lwd = LW))
  lr <- rbind(c(-30,600),c(-92,584),c(-162,640),c(-203,762),c(-212,902),c(-150,918),c(-62,892),c(-34,762))
  ll <- rbind(c(30,600),c(92,584),c(162,640),c(203,762),c(212,902),c(150,918),c(82,906),c(46,842),c(66,786),c(36,758))
  for (lg in list(lr, ll)) { m <- colMeans(lg); p <- P(m[1] + (lg[,1] - m[1]) * 1.09, m[2] + (lg[,2] - m[2]) * 1.07)
    grid.polygon(p$x, p$y, default.units = "native", gp = gpar(fill = NA, col = COL["Mesothelioma"], lwd = 1.8 * lw))
    org(lg[,1], lg[,2], "Lung", f = 5) }
  ln(c(-195, -70), c(800, 705), dk("Lung", 3)); ln(c(70, 196), c(705, 820), dk("Lung", 3))
  ln(c(0, -42, -78), c(600, 640, 690), "#9C8570", 0.8); ln(c(0, 42, 78), c(600, 640, 690), "#9C8570", 0.8)
  # breast contour, liver, pancreas
  b <- seq(0, pi, len = 40); bp <- list(x = mx(150 + 80 * cos(b)), y = my(862 + 70 * sin(b)))
  grid.polygon(bp$x, bp$y, default.units = "native", gp = gpar(fill = adjustcolor(COL["Breast"], 0.7), col = dk("Breast", 3), lwd = LW))
  org(c(-218,-120,40,62,-28,-150,-212), c(942,930,936,966,1020,1042,1000), "Liver", f = 5)
  org(c(-20,40,130,178,168,90,20,-26), c(1050,1040,1040,1050,1076,1078,1086,1078), "Pancreas", f = 5)
  # colon with haustra
  cl <- P(c(-150,-166,-160,-118,0,118,166,172,150,110), c(1400,1280,1142,1102,1112,1102,1142,1280,1380,1392), open = TRUE)
  grid.lines(cl$x, cl$y, default.units = "native", gp = gpar(col = dk("Colon", 2), lwd = 5.2 * lw, lineend = "round"))
  grid.lines(cl$x, cl$y, default.units = "native", gp = gpar(col = lt("Colon", 5), lwd = 3.8 * lw, lineend = "round"))
  for (i in seq(5, length(cl$x) - 5, by = 8)) { dx <- cl$x[i + 1] - cl$x[i - 1]; dy <- cl$y[i + 1] - cl$y[i - 1]; n <- sqrt(dx^2 + dy^2)
    grid.lines(cl$x[i] + c(-1, 1) * 4.5 * -dy / n, cl$y[i] + c(-1, 1) * 4.5 * dx / n, default.units = "native", gp = gpar(col = dk("Colon", 2), lwd = LW)) }
  # bladder and prostate
  a <- seq(0, 2 * pi, len = 60)
  grid.polygon(mx(50 * cos(a)), my(1405 + 50 * sin(a)), default.units = "native", gp = gpar(fill = if (flat) "#F4F1EE" else radialGradient(c("#FFFFFF", "#E2DCD5")), col = "#B79A7C", lwd = LW))
  grid.polygon(mx(34 * cos(a)), my(1462 + 26 * sin(a)), default.units = "native", gp = gpar(fill = shade("Prostate", 5), col = dk("Prostate"), lwd = LW))
  popViewport()
  nat <- data.frame(type = c("Glioblastoma","Mesothelioma","Liver","Colon","Lung","Breast","Pancreas","Prostate"),
                    nx = c(-60,-225,-140,-162,120,200,150,25), ny = c(170,760,985,1230,720,895,1058,1462), side = c(-1,-1,-1,-1,1,1,1,1))
  nat$x <- x + mx(nat$nx) / W * w; nat$y <- y + (H - my(nat$ny)) / H * h
  nat
}

NEU <- "#4D4D4D"; FILL <- "#F5F5F5"; STEP <- "#3E5468"
draw_figure1 <- function() {
  H <- 8.6
  par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 7.2), c(0, H), xaxs = "i", yaxs = "i")
  lh <- 0.158
  A <- function(y) y - 0.9      # panel a, designed on a 9.5-in page
  tl <- function(x, ytop, L, font = 1) for (i in seq_along(L)) text(x, ytop - (i - 1) * lh, L[i], adj = c(0, 1), font = if (length(font) > 1) font[i] else font)
  bx <- function(x0, y0, x1, y1, fill = "white", border = NEU) rect(x0, y0, x1, y1, col = fill, border = border, lwd = LW)
  ar <- function(x0, y0, x1, y1, col = NEU, lty = 1) arrows(x0, y0, x1, y1, length = 0.06, angle = 25, lwd = LW, col = col, lty = lty)
  ## ---------------- a: participants and samples ----------------
  text(0.02, A(9.4), "a", font = 2, adj = c(0, 0.5)); text(0.22, A(9.4), "Participants and samples", adj = c(0, 0.5))
  an <- draw_body(0.95, A(5.0), 4.2)
  nt <- table(d$CANCER[d$y == 1])
  sp <- function(v, gap = 0.36) { o <- order(-v); z <- v[o]; for (i in 2:length(z)) z[i] <- min(z[i], z[i - 1] - gap); v[o] <- z; v }
  an$ly <- NA; for (s in c(-1, 1)) { k <- an$side == s; an$ly[k] <- sp(an$y[k] + 0.08) }
  for (i in seq_len(nrow(an))) { t <- an$type[i]; lx <- if (an$side[i] < 0) 0.88 else 2.72
    segments(lx - 0.03 * an$side[i], an$ly[i] - 0.075, an$x[i], an$y[i], col = "grey30", lwd = LW)
    points(an$x[i], an$y[i], pch = 16, cex = 0.35)
    text(lx, an$ly[i], t, adj = c(if (an$side[i] < 0) 1 else 0, 0.5))
    text(lx, an$ly[i] - lh, fmtn(nt[t]), adj = c(if (an$side[i] < 0) 1 else 0, 0.5)) }
  # flow
  X0 <- 3.38; XC <- 4.5
  bx(X0, A(8.85), 5.62, A(9.32)); text(XC, A(9.16), "Samples received from"); text(XC, A(9.0), sprintf("6 cohorts, n = %s", fmtn(nrow(d) + 3)))
  ar(XC, A(8.85), XC, A(8.32)); segments(XC, A(8.62), 5.86, A(8.62), col = NEU, lwd = LW); ar(5.8, A(8.62), 5.88, A(8.62))
  bx(5.88, A(8.36), 7.15, A(8.9)); tl(5.95, A(8.83), c("Excluded, n = 3", "no case or control", "designation"))
  bx(X0, A(7.76), 5.62, A(8.32), fill = FILL)
  text(XC, A(8.18), sprintf("Analyzed: %s samples", fmtn(nrow(d)))); text(XC, A(8.03), sprintf("from %s individuals", fmtn(length(unique(d$gid)))))
  text(XC, A(7.88), sprintf("%s urine, %s plasma", fmtn(sum(d$Matrix == "Urine")), fmtn(sum(d$Matrix == "Plasma"))))
  segments(XC, A(7.76), XC, A(7.64), col = NEU, lwd = LW); segments(XC, A(7.64), 6.42, A(7.64), col = NEU, lwd = LW)
  ar(XC, A(7.64), XC, A(7.5)); ar(6.42, A(7.64), 6.42, A(7.5))
  # cases: source cohorts only (case counts are on the body)
  cohS <- c(NCIMD = "NCI-MD", SCC = "SCCS", Colorado = "Colorado", Camphausen = "NCI neuro-oncology", `Natural History` = "NCI mesothelioma", `Invidumed Germany` = "commercial biobank")
  cs <- sort(nt, decreasing = TRUE)
  src <- sapply(names(cs), function(t) { x <- d[d$y == 1 & d$CANCER == t, ]; k <- table(x$Cohort); k <- k[order(-k)]
    paste(sapply(names(k), function(co) { m <- unique(x$Matrix[x$Cohort == co])
      paste0(cohS[co], if (length(m) > 1) " (urine, plasma)" else if (m == "Plasma") " (plasma)" else "") }), collapse = ", ") })
  yc <- A(7.5) - 0.12 - (length(cs) + 1) * lh
  bx(X0, yc, 5.75, A(7.5)); text(X0 + 0.06, A(7.45), sprintf("Cancer cases, n = %s", fmtn(sum(d$y == 1))), adj = c(0, 1), font = 2)
  co_only <- c("Mesothelioma", "Glioblastoma", "Pancreas")   # cohorts that enrolled no controls
  for (i in seq_along(cs)) { yy <- A(7.45) - i * lh
    text(X0 + 0.06, yy, paste0(names(cs)[i], if (names(cs)[i] %in% co_only) "\u2020" else ""), adj = c(0, 1)); text(X0 + 0.97, yy, src[i], adj = c(0, 1)) }
  x <- d[d$y == 0, ]; kc <- sort(table(x$Cohort), decreasing = TRUE)
  cl <- unlist(lapply(names(kc), function(co) { u <- sum(x$Cohort == co & x$Matrix == "Urine"); p <- sum(x$Cohort == co & x$Matrix == "Plasma")
    if (u && p) c(sprintf("%s %s", cohS[co], fmtn(kc[co])), sprintf("   urine %s", fmtn(u)), sprintf("   plasma %s", fmtn(p))) else sprintf("%s %s (%s)", cohS[co], fmtn(kc[co]), if (u) "urine" else "plasma") }))
  Lc <- c(sprintf("Controls, n = %s", fmtn(nrow(x))), cl); yb <- A(7.5) - 0.12 - length(Lc) * lh
  bx(5.81, yb, 7.15, A(7.5)); tl(5.87, A(7.45), Lc, font = c(2, rep(1, length(Lc) - 1)))
  # cohorts without their own controls: how they were compared (shared-control design; Methods)
  Lo <- c("\u2020 Case-only cohorts",
          "No controls in own cohort; compared with urine controls",
          "pooled from the other cohorts (same assay; shared-control",
          "design). Separation held against each control group",
          "(AUC 0.983\u20131.000) and 3:1 matched controls",
          "(AUC 0.992\u20130.999; Extended Data Table 2).")
  yt <- min(yc, yb) - 0.14
  ar(6.48, yb, 6.48, yt, col = ORANGE, lty = 2)   # pooled controls reused for the case-only cohorts
  bx(X0, yt - 0.12 - length(Lo) * lh, 7.15, yt, fill = "#FDF0E6", border = ORANGE)
  tl(X0 + 0.07, yt - 0.06, Lo, font = c(2, rep(1, length(Lo) - 1)))
  ## ---------------- b: measurement and analysis ----------------
  B <- function(y) y - 1.33
  text(0.02, B(4.98), "b", font = 2, adj = c(0, 0.5)); text(0.22, B(4.98), "Measurement and analysis", adj = c(0, 0.5))
  BX <- function(x0, y0, x1, y1, hc, lab) { rect(x0, B(y0), x1, B(y1), col = adjustcolor(hc, 0.06), border = hc, lwd = LW)
    rect(x0, B(y1 - 0.27), x1, B(y1), col = hc, border = hc, lwd = LW); text(x0 + 0.07, B(y1 - 0.135), lab, adj = c(0, 0.5), col = "white", font = 2) }
  tb <- function(x, ytop, L) for (i in seq_along(L)) text(x, B(ytop - (i - 1) * 0.155), L[i], adj = c(0, 1))
  cup <- function(x, y) { rect(x, B(y), x + 0.2, B(y + 0.32), col = "#F8EFA6", border = "grey40", lwd = LW); rect(x - 0.02, B(y + 0.32), x + 0.22, B(y + 0.38), col = "grey75", border = "grey40", lwd = LW) }
  tube <- function(x, y) { rect(x, B(y), x + 0.12, B(y + 0.32), col = "#C0392B", border = "grey40", lwd = LW); rect(x - 0.01, B(y + 0.32), x + 0.13, B(y + 0.4), col = "#5B7DB1", border = "grey40", lwd = LW) }
  arb <- function(x0, y0, x1, y1) ar(x0, B(y0), x1, B(y1))
  xs <- c(0.07, 1.88, 3.69, 5.50); w <- 1.62; t1 <- 3.93
  for (i in 1:4) BX(xs[i], 3.4, xs[i] + w, 4.78, STEP, c("1  Collect", "2  Measure", "3  Filter and QC", "4  Standardize")[i])
  for (i in 1:3) arb(xs[i] + w, 4.1, xs[i + 1], 4.1)
  cup(xs[1] + 0.12, 4.04); text(xs[1] + 0.4, B(4.32), "Urine", adj = c(0, 0.5)); text(xs[1] + 0.4, B(4.17), fmtn(sum(d$Matrix == "Urine")), adj = c(0, 0.5))
  tube(xs[1] + 0.95, 4.04); text(xs[1] + 1.15, B(4.32), "Plasma", adj = c(0, 0.5)); text(xs[1] + 1.15, B(4.17), fmtn(sum(d$Matrix == "Plasma")), adj = c(0, 0.5))
  tb(xs[1] + 0.07, t1, c("6 cohorts, 11 studies", "8 cancer types"))
  xx <- seq(0, 1, len = 200); yy <- 0.36 * exp(-((xx - 0.2) / 0.03)^2) + 0.22 * exp(-((xx - 0.45) / 0.025)^2) + 0.3 * exp(-((xx - 0.7) / 0.03)^2) + 0.16 * exp(-((xx - 0.88) / 0.02)^2)
  lines(xs[2] + 0.2 + xx * 1.22, B(4.04 + yy), col = STEP, lwd = 1.2); segments(xs[2] + 0.2, B(4.04), xs[2] + 1.42, B(4.04), col = "grey40", lwd = LW)
  tb(xs[2] + 0.07, t1, c("Targeted UPLC-MS/MS", "CR, NANA, CS, CPG", "Labeled internal standards"))
  fx <- xs[3] + 0.81; polygon(fx + c(-0.28, 0.28, 0.05, 0.05, -0.05, -0.05), B(c(4.45, 4.45, 4.22, 4.04, 4.04, 4.22)), col = adjustcolor(STEP, 0.2), border = STEP, lwd = LW)
  tb(xs[3] + 0.07, t1, c("Label check", "Invalid values removed", "No imputation"))
  bx_ <- seq(-3, 3, len = 100); lines(xs[4] + 0.81 + bx_ * 0.22, B(4.04 + 0.4 * exp(-bx_^2 / 2)), col = STEP, lwd = 1.2)
  tb(xs[4] + 0.07, t1, c("Z-score vs controls", "Combined score = mean", "of measured Z-scores"))
  segments(6.31, B(3.4), 6.31, B(3.26), col = NEU, lwd = LW); segments(0.92, B(3.26), 6.31, B(3.26), col = NEU, lwd = LW)
  arb(0.92, 3.26, 0.92, 3.12); arb(2.78, 3.26, 2.78, 3.12)
  t2 <- 2.48
  BX(0.07, 1.72, 1.77, 3.12, CASE, "5a  Supervised"); BX(1.93, 1.72, 3.63, 3.12, GREEN, "5b  Unsupervised")
  BX(3.85, 1.72, 5.48, 3.12, STEP, "6  Validate"); BX(5.68, 1.72, 7.12, 3.12, STEP, "7  Report")
  nx <- 0.92; segments(nx, B(2.78), nx + c(-0.3, 0.3), B(2.66), col = CASE, lwd = LW)
  segments(nx + rep(c(-0.3, 0.3), each = 2), B(2.66), nx + c(-0.42, -0.18, 0.18, 0.42), B(2.56), col = CASE, lwd = LW)
  points(c(nx, nx - 0.3, nx + 0.3, nx - 0.42, nx - 0.18, nx + 0.18, nx + 0.42), B(c(2.78, 2.66, 2.66, 2.56, 2.56, 2.56, 2.56)), pch = 21, bg = CASE, col = CASE, cex = 0.6)
  gx <- seq(-3, 3, len = 100); lines(2.48 + gx * 0.12, B(2.55 + 0.27 * exp(-gx^2 / 2)), col = "grey45", lwd = 1.1); lines(3.08 + gx * 0.12, B(2.55 + 0.23 * exp(-gx^2 / 2)), col = GREEN, lwd = 1.2)
  segments(4.5, B(2.66), 4.62, B(2.55), col = STEP, lwd = 2); segments(4.62, B(2.55), 4.86, B(2.8), col = STEP, lwd = 2)
  ox <- 6.18; segments(ox, B(2.53), ox + 0.36, B(2.53), lwd = LW); segments(ox, B(2.53), ox, B(2.83), lwd = LW); segments(ox, B(2.53), ox + 0.36, B(2.83), lty = 3, col = "grey50", lwd = LW)
  rx <- seq(0, 1, len = 50); lines(ox + rx * 0.36, B(2.53 + 0.3 * (1 - (1 - rx)^4)), col = STEP, lwd = 1.4)
  tb(0.14, t2, c("Random forest", "5-fold CV, grouped", "by individual"))
  tb(2.0, t2, c("Gaussian mixture", "No case labels used"))
  tb(3.92, t2, c("Same-cohort controls", "Leave-one-study-out", "Matched controls"))
  tb(5.75, t2, c("AUC, sensitivity", "Early stage, PPV", "Survival"))
  segments(c(0.92, 2.78), B(1.72), c(0.92, 2.78), B(1.45), col = NEU, lwd = LW); segments(0.92, B(1.45), 4.665, B(1.45), col = NEU, lwd = LW); arb(4.665, 1.45, 4.665, 1.72)
  arb(5.48, 2.4, 5.68, 2.4)
}

save_fig("Figure1", 7.2, 8.6, draw_figure1)

# Extended Data Fig. 4: leave-one-study-out validation --------------------------
short <- function(s) { p <- strsplit(s, " \\| ")[[1]]
  coh <- c(NCIMD = "NCI-MD", SCC = "SCCS", Colorado = "Colorado", Camphausen = "NCI neuro-onc.", `Natural History` = "NCI nat. hist.", `Invidumed Germany` = "Biobank")[p[2]]
  paste0(p[1], ", ", coh, if (p[3] == "Plasma") ", plasma" else "") }
save_fig("ExtendedDataFig4", 7.2, 8.4, function() {
  layout(matrix(1:3), heights = c(0.62, 1, 1.25)); par(cex = 1)
  # a: schematic of leave-one-study-out validation
  par(mar = c(0.5, 2.5, 2.2, 1)); plot.new(); plot.window(xlim = c(0, 100), ylim = c(0, 34), xaxs = "i", yaxs = "i")
  rows <- c(1, 2, 3, NA, 11); ry <- c(25, 20, 15, 10.5, 6)
  text(10, 29.5, "Round", adj = c(0.5, 0.5)); text(32, 29.5, "Studies (11)", adj = c(0.5, 0.5))
  for (r in seq_along(rows)) { if (is.na(rows[r])) { text(32, ry[r], "\u22ee"); next }
    text(10, ry[r], rows[r])
    for (k in 1:11) rect(15 + (k - 1) * 3.2, ry[r] - 1.6, 15 + (k - 1) * 3.2 + 2.8, ry[r] + 1.6,
                         col = if (k == rows[r]) ORANGE else "#D9D9D9", border = NA) }
  rect(15, 0.6, 17.8, 3, col = "#D9D9D9", border = NA); text(19, 1.8, "Training studies", adj = c(0, 0.5))
  rect(40, 0.6, 42.8, 3, col = ORANGE, border = NA); text(44, 1.8, "Held-out study", adj = c(0, 0.5))
  arrows(53, 15, 57, 15, length = 0.06, lwd = LW, col = "#4D4D4D")
  rect(58, 3.5, 99, 27, col = "#F2F2F2", border = "#7F7F7F", lwd = LW)
  text(60, 15.25, paste0("Using training studies only:\n",
       "  1. Z-scores standardized\n  2. Both models fitted\n  3. Threshold set at 95% specificity\n",
       "Then the held-out study is scored once.\nRepeated for all 11 studies; results pooled."), adj = c(0, 0.5))
  letter("a"); title_l("Leave-one-study-out validation")
  # a: AUC in held-out studies with own controls
  w <- loso_tab[!is.na(loso_tab$AUC_comb), ]; w <- w[order(-w$AUC_comb), ]; yy <- nrow(w):1
  par(mar = c(3.5, 15, 2.2, 8))
  plot0(NA, xlim = c(0.3, 1.02), ylim = c(0.4, nrow(w) + 0.6), yaxt = "n", xlab = "AUC in held-out study (95% CI)", ylab = "")
  abline(v = 0.5, lty = 2, col = GREY)
  for (i in seq_len(nrow(w))) { ci_h(w$AUC_comb[i], w$AUC_comb_lo[i], w$AUC_comb_hi[i], yy[i] + 0.15, GREEN); points(w$AUC_comb[i], yy[i] + 0.15, pch = 16, col = GREEN)
    ci_h(w$AUC_rf[i], w$AUC_rf_lo[i], w$AUC_rf_hi[i], yy[i] - 0.15, CASE); points(w$AUC_rf[i], yy[i] - 0.15, pch = 15, col = CASE) }
  axis(2, at = yy, labels = paste0(sapply(w$study, short), " (", w$cases, "/", w$controls, ")"), tick = FALSE)
  mtext(sprintf("%.3f / %.3f", w$AUC_comb, w$AUC_rf), side = 4, at = yy, line = 0.6, adj = 0, las = 1)
  mtext("Score / forest", side = 4, at = nrow(w) + 0.55, line = 0.6, adj = 0, las = 1)
  legend(0.6, nrow(w) + 0.7, c("Combined score", "Supervised forest"), pch = c(16, 15), col = c(GREEN, CASE), bty = "n", cex = 1)
  letter("b"); title_l("Held-out studies with own controls")
  # b: sensitivity of the combined score in every held-out study
  w <- loso_tab[!is.na(loso_tab$sens_comb), ]; w <- w[order(-w$sens_comb), ]; yy <- nrow(w):1
  par(mar = c(3.5, 15, 2.2, 9))
  plot0(NA, xlim = c(0, 100), ylim = c(0.4, nrow(w) + 0.6), yaxt = "n", xlab = "Cancers detected in held-out study (%)", ylab = "")
  mtext(sprintf("%.1f (%.1f\u2013%.1f)", w$sens_comb, w$sens_comb_lo, w$sens_comb_hi), side = 4, at = yy, line = 0.6, adj = 0, las = 1)
  mtext("% (95% CI)", side = 4, at = nrow(w) + 0.6, line = 0.6, adj = 0, las = 1)
  for (i in seq_len(nrow(w))) { tt <- strsplit(w$study[i], " \\| ")[[1]][1]
    ci_h(w$sens_comb[i], w$sens_comb_lo[i], w$sens_comb_hi[i], yy[i], COL[tt]); points(w$sens_comb[i], yy[i], pch = 21, bg = COL[tt], col = "black") }
  axis(2, at = yy, labels = paste0(sapply(w$study, short), " (", w$cases, ")"), tick = FALSE)
  letter("c"); title_l("Detection in each held-out study, combined score")
})

# Extended Data Fig. 5: detection and specificity by subgroup -------------------
draw_edfig5 <- function(s) {
  s <- s[!(s$variable == "Race" & s$group == "Other"), ]
  s$lab <- paste0(s$group, " (", fmtn(s$cases), "/", fmtn(s$controls), ")")
  gap <- c(0, cumsum(s$variable[-1] != s$variable[-nrow(s)]))
  pos <- seq_len(nrow(s)) + 1.2 * gap; yy <- max(pos) - pos + 1
  ci <- function(e, l, h) sprintf("%.1f (%.1f\u2013%.1f)", e, l, h)
  layout(matrix(1:2, 1), widths = c(1.3, 1)); par(cex = 1, mgp = c(1.8, 0.4, 0), tcl = -0.25, las = 1)
  par(mar = c(3, 10.5, 2, 8.5))
  plot0(NA, xlim = c(50, 100), ylim = c(0.4, max(yy) + 1.1), yaxt = "n", xlab = "Cancers detected (%)", ylab = "", bty = "l")
  abline(v = 80.5, lty = 2, col = "grey55", lwd = LW)
  for (i in seq_len(nrow(s))) { segments(s$sens_lo[i], yy[i], s$sens_hi[i], yy[i], lwd = LW); points(s$sens[i], yy[i], pch = 16, cex = 0.8) }
  mtext(ci(s$sens, s$sens_lo, s$sens_hi), side = 4, at = yy, line = 0.5, adj = 0, cex = 1)
  mtext("% (95% CI)", side = 4, at = max(yy) + 0.9, line = 0.5, adj = 0, cex = 1)
  axis(2, at = yy, labels = s$lab, tick = FALSE)
  hd <- tapply(yy, s$variable, max); mtext(names(hd), side = 2, at = hd + 0.8, line = 10, adj = 0, font = 2, cex = 1)
  letter("a"); mtext("Sensitivity", side = 3, line = 0.6, adj = 0, cex = 1)
  par(mar = c(3, 1.2, 2, 8.5))
  plot0(NA, xlim = c(80, 100), ylim = c(0.4, max(yy) + 1.1), yaxt = "n", xlab = "Controls below threshold (%)", ylab = "", bty = "l")
  abline(v = 95, lty = 2, col = "grey55", lwd = LW)
  ok <- s$controls >= 20
  for (i in which(ok)) { segments(max(80, s$spec_lo[i]), yy[i], s$spec_hi[i], yy[i], lwd = LW, col = "grey35"); points(s$spec[i], yy[i], pch = 16, cex = 0.8, col = "grey35") }
  mtext(ci(s$spec[ok], s$spec_lo[ok], s$spec_hi[ok]), side = 4, at = yy[ok], line = 0.5, adj = 0, cex = 1)
  mtext("% (95% CI)", side = 4, at = max(yy) + 0.9, line = 0.5, adj = 0, cex = 1)
  letter("b"); mtext("Specificity", side = 3, line = 0.6, adj = 0, cex = 1)
}
save_fig("ExtendedDataFig5", 7.5, 4.6, function() draw_edfig5(sub_tab))

# Extended Data Fig. 2: detection by stage within cancer type -------------------
save_fig("ExtendedDataFig2", 7.2, 3.4, function() {
  layout(matrix(1:4, 1), widths = c(1.25, 1, 1, 0.8)); par(cex = 1)
  for (t in c("Lung", "Prostate", "Colon", "Breast")) {
    s <- stg_tab[stg_tab$cancer == t, ]; par(mar = c(3.5, if (t == "Lung") 4.2 else 1.6, 2.4, 0.5))
    bp <- barplot(s$sens, names.arg = s$stage, ylim = c(0, 108), col = COL[t], border = "#333333", yaxt = "n", xlab = "Stage")
    segments(min(bp) - 0.6, 0, max(bp) + 0.6, 0, lwd = LW)   # baseline at 0%
    arrows(bp, s$lo, bp, s$hi, angle = 90, code = 3, length = 0.03, lwd = LW)
    text(bp, 104, s$cases, cex = 1)
    if (t == "Lung") { axis(2, at = seq(0, 100, 20)); mtext("Cancers detected (%)", side = 2, line = 2.4, las = 0) }
    title_l(t)
    if (t == "Lung") letter("a") else if (t == "Prostate") letter("b") else if (t == "Colon") letter("c") else letter("d")
  }
})

# ---- 13e. Case-only cancers vs pooled urine controls (Extended Data Table 2) -----
# Mesothelioma, glioblastoma and pancreatic cancer have no own-cohort controls. Each is
# compared (i) with each urine control group separately and (ii) with controls matched
# 3:1 on sex, race (smoking for mesothelioma, race not recorded) and age within 5 years.
u <- d[d$Matrix == "Urine", ]; u$agen <- suppressWarnings(as.numeric(u$AGE))
u$s2 <- rowMeans(u[, c("CR_z", "NANA_z")], na.rm = TRUE)            # CR and NANA: measured in all urine samples
u$s3 <- rowMeans(u[, c("CR_z", "NANA_z", "CS_z")])                   # with CS (mesothelioma signal)
u$csrc <- ifelse(u$y == 0, paste(u$CANCER, u$Cohort), NA)
dl <- function(ca, co) { r <- roc(c(rep(1, length(ca)), rep(0, length(co))), c(ca, co), quiet = TRUE, direction = "<")
  a <- as.numeric(ci.auc(r, method = "delong")); c(a[2], a[1], min(a[3], 1)) }
co_only <- function(t, sc, keys) {
  ca_all <- u[[sc]][u$y == 1 & u$CANCER == t & !is.na(u[[sc]])]
  srcs <- unique(na.omit(u$csrc[!is.na(u[[sc]])]))
  per <- sapply(srcs, function(z) dl(ca_all, u[[sc]][u$csrc %in% z & !is.na(u[[sc]])])[1])
  pooled <- dl(ca_all, u[[sc]][u$y == 0 & !is.na(u[[sc]])])
  ci <- which(u$y == 1 & u$CANCER == t & !is.na(u[[sc]]) & !is.na(u$agen) & complete.cases(u[, keys, drop = FALSE]))
  pool <- which(u$y == 0 & !is.na(u[[sc]]) & !is.na(u$agen) & complete.cases(u[, keys, drop = FALSE]))
  used <- integer(0); mt <- integer(0); mc <- integer(0); set.seed(2026)
  for (i in ci[sample(length(ci))]) {
    ok <- setdiff(pool[apply(u[pool, keys, drop = FALSE], 1, function(r) all(r == u[i, keys]))], used)
    ok <- ok[abs(u$agen[ok] - u$agen[i]) <= 5]; if (length(ok) < 3) next
    k <- ok[order(abs(u$agen[ok] - u$agen[i]))][1:3]; used <- c(used, k); mt <- c(mt, k); mc <- c(mc, i) }
  m <- dl(u[[sc]][mc], u[[sc]][mt])
  data.frame(cancer = t, analytes = if (sc == "s2") "CR, NANA" else "CR, NANA, CS", cases = length(ca_all),
             pooled_controls = sum(u$y == 0 & !is.na(u[[sc]])), AUC_pooled = pooled[1], AUC_pooled_lo = pooled[2], AUC_pooled_hi = pooled[3],
             n_control_groups = length(per), AUC_min_group = min(per), AUC_max_group = max(per),
             matched_on = paste(c("age", "sex", if ("RACECAT" %in% keys) "race" else "smoking"), collapse = ", "),
             cases_available = length(ci), cases_matched = length(mc), controls_matched = length(mt),
             age_cases = median(u$agen[mc]), age_controls = median(u$agen[mt]),
             AUC_matched = m[1], AUC_matched_lo = m[2], AUC_matched_hi = m[3], P_matched = wilcox.test(u[[sc]][mc], u[[sc]][mt])$p.value) }
oc_tab <- rbind(co_only("Mesothelioma", "s3", c("SEXCAT", "SMOKINGCAT2")), co_only("Glioblastoma", "s2", c("SEXCAT", "RACECAT")),
                co_only("Pancreas", "s2", c("SEXCAT", "RACECAT")))
cat("\n== Case-only cancers vs pooled and matched controls ==\n"); print(oc_tab)
wcsv(oc_tab, "ExtendedDataTable2_case_only_vs_pooled_and_matched_controls")

# ---- Table 2 and Figure 3 (need the held-out results of section 13) --------
wn <- function(k, n) wilson(k, n)
thr_s <- best$threshold[1]
ws <- rbind(sens = wn(sum(d$rf[d$y == 1] > thr_s), sum(d$y == 1)), spec = wn(sum(d$rf[d$y == 0] <= thr_s), sum(d$y == 0)))
wu <- rbind(sens = wn(sum(gp[d$y == 1]), sum(d$y == 1)), spec = wn(sum(!gp[d$y == 0]), sum(d$y == 0)))
ho <- loso_pool[match(c("Supervised random forest", "Unsupervised model"), loso_pool$score), ]
f3c <- function(v) sprintf("%.3f (%.3f–%.3f)", v[1], v[2], v[3]); f1c <- function(v) sprintf("%.1f%% (%.1f–%.1f)", v[1], v[2], v[3])
tab2 <- data.frame(measure = c("Within the study set", "AUC (95% CI)", "Sensitivity (95% CI)", "Specificity (95% CI)",
                               "Held-out studies", "AUC (95% CI)", "Sensitivity (95% CI)", "Specificity (95% CI)",
                               "Positive predictive value", "At 0.5% prevalence", "At 2% prevalence", "At 7% prevalence"),
  supervised = c("", f3c(auc_s), f1c(ws["sens", ]), f1c(ws["spec", ]), "",
                 f3c(unlist(ho[1, c("AUC", "AUC_lo", "AUC_hi")])), f1c(unlist(ho[1, c("sens", "sens_lo", "sens_hi")])), f1c(unlist(ho[1, c("spec", "spec_lo", "spec_hi")])),
                 "", paste0(ppv(se_s, sp_s, c(.005, .02, .07)), "%")),
  unsupervised = c("", f3c(auc_u), f1c(wu["sens", ]), f1c(wu["spec", ]), "",
                 f3c(unlist(ho[2, c("AUC", "AUC_lo", "AUC_hi")])), f1c(unlist(ho[2, c("sens", "sens_lo", "sens_hi")])), f1c(unlist(ho[2, c("spec", "spec_lo", "spec_hi")])),
                 "", paste0(ppv(se_u, sp_u, c(.005, .02, .07)), "%")))
cat("\n== Table 2 ==\n"); print(tab2)
wcsv(tab2, "Table2_supervised_vs_unsupervised")

# ---- Figure 3 ----------------------------------------------------------------
save_fig("Figure3", 7.2, 7.6, function() {
  layout(matrix(c(1, 1, 2, 3), 2, byrow = TRUE), heights = c(1, 0.62), widths = c(1.1, 1)); par(cex = 1)
  sa <- sens_tab[sens_tab$cancer != "All cancers", ]; sa <- sa[order(-sa$sens), ]
  sa <- rbind(sens_tab[sens_tab$cancer == "All cancers", ], sa); yy <- c(nrow(sa) + 0.5, (nrow(sa) - 1):1)
  par(mar = c(3.5, 8, 2, 3.5))
  plot0(NA, xlim = c(0, 100), ylim = c(0.4, nrow(sa) + 1), yaxt = "n", xlab = "Cancers detected at 95% specificity (%)", ylab = "", bty = "n", xaxs = "i")
  for (i in seq_len(nrow(sa))) {
    cl <- if (sa$cancer[i] == "All cancers") "#333333" else COL[sa$cancer[i]]
    rect(0, yy[i] - 0.36, sa$sens[i], yy[i] + 0.36, col = cl, border = "#333333", lwd = LW)
    rect(sa$sens[i], yy[i] - 0.36, 100, yy[i] + 0.36, col = "#E6E6E6", border = "#BDBDBD", lwd = LW)
    arrows(sa$lo[i], yy[i], sa$hi[i], yy[i], angle = 90, code = 3, length = 0.03, lwd = LW, col = "#333333")
    dark <- sa$cancer[i] %in% c("All cancers", "Lung", "Liver", "Prostate", "Pancreas")
    text(2.5, yy[i], paste(fmtn(sa$detected[i]), "of", fmtn(sa$n[i])), adj = 0, col = ifelse(dark, "white", "black"))
    text(102, yy[i], paste0(floor(sa$sens[i] + 0.5), "%"), adj = 0, xpd = TRUE, font = ifelse(i == 1, 2, 1)) }
  axis(2, at = yy, labels = sa$cancer, tick = FALSE, font = 1)
  letter("a"); title_l("Cancers detected (color) and missed (gray), with 95% CI")
  # b: specificity in the training studies and in a study held out
  par(mar = c(3.5, 8.2, 2.5, 0.8))
  sp <- rbind(ws["spec", ], wu["spec", ]); sh <- rbind(unlist(ho[1, c("spec", "spec_lo", "spec_hi")]), unlist(ho[2, c("spec", "spec_lo", "spec_hi")]))
  au <- rbind(c(auc_s[1], ho$AUC[1]), c(auc_u[1], ho$AUC[2])); cl <- c(CASE, GREEN)
  plot0(NA, xlim = c(60, 100), ylim = c(0.35, 3.25), yaxt = "n", xlab = "Specificity (%, 95% CI)", ylab = "")
  abline(v = 95, lty = 2, col = GREY)
  for (i in 1:2) { y <- 3 - i
    arrows(sp[i, 1] - 0.6, y, sh[i, 1] + 0.8, y, length = 0.07, col = cl[i], lwd = 1.2)
    ci_h(sp[i, 1], sp[i, 2], sp[i, 3], y, cl[i]); ci_h(sh[i, 1], sh[i, 2], sh[i, 3], y, cl[i])
    points(sp[i, 1], y, pch = 16, col = cl[i], cex = 1.3); points(sh[i, 1], y, pch = 21, bg = "white", col = cl[i], cex = 1.3)
    text(sh[i, 1], y - 0.32, sprintf("%.1f%%", sh[i, 1]), col = cl[i]); text(sp[i, 1] - 0.4, y + 0.32, sprintf("%.1f%%", sp[i, 1]), col = cl[i], adj = c(1, 0.5)) }
  axis(2, at = 2:1, labels = c(sprintf("Supervised\nrandom forest\nAUC %.3f\u2192%.3f", au[1, 1], au[1, 2]),
                              sprintf("Unsupervised\nGaussian mixture\nAUC %.3f\u2192%.3f", au[2, 1], au[2, 2])), tick = FALSE)
  legend("topleft", c("Training studies", "New study (held out)"), pch = c(16, 21), col = "black", pt.bg = "white", bty = "n")
  letter("b"); title_l("Specificity in a new study")
  # c: positive predictive value by setting
  par(mar = c(3.5, 3.8, 2.5, 1)); pv_curve()
  letter("c"); title_l("Predictive value by setting")
})

# ---- 15. Extended Data Tables 1-4 as SVG and PDF (Arial, 9.5 pt) ------------
# (edt2 is kept as a record of Extended Data Fig. 3a; it is not drawn as a table)
coh_name <- c(NCIMD = "NCI-Maryland", SCC = "Southern Community Cohort Study", Colorado = "University of Colorado",
              Camphausen = "NCI neuro-oncology", `Natural History` = "NCI natural history study", `Invidumed Germany` = "Commercial biobank")
f2 <- function(x) ifelse(is.na(x), "n.m.", sub("^-", "−", sprintf("%+.2f", x)))
ci3 <- function(a, l, h) sprintf("%.3f (%.3f–%.3f)", a, l, h)
ci2 <- function(a, l, h) sprintf("%.2f (%.2f–%.2f)", a, l, h)
ci1p <- function(a, l, h) sprintf("%.1f%% (%.1f–%.1f)", a, l, h)

# Extended Data Table 1: by cancer type
s1 <- sens_tab[match(tab1$cancer, sens_tab$cancer), ]
edt1 <- rbind(c("Cancer type", "Samples", "Combined Z-score difference (95% CI)", "AUC (95% CI)", "Sensitivity at 95% specificity (95% CI)", "CR", "NANA", "CS", "CPG"),
  cbind(tab1$cancer, fmtn(tab1$n), ci2(tab1$dZ, tab1$dZ_lo, tab1$dZ_hi), ci3(tab1$AUC, tab1$AUC_lo, tab1$AUC_hi),
        ci1p(s1$sens, s1$lo, s1$hi), f2(tab1$CR), f2(tab1$NANA), f2(tab1$CS), f2(tab1$CPG)))
# Same-cohort comparisons (values shown in Extended Data Fig. 3a)
lab2 <- c("Lung, NCI-Maryland, urine", "Lung, University of Colorado, urine", "Prostate, NCI-Maryland, urine", "Liver, NCI-Maryland, urine",
          "Prostate, NCI-Maryland, plasma", "Liver, SCCS, urine", "Colon, SCCS, urine^{a}", "Breast, NCI-Maryland, plasma^{b}")
edt2 <- rbind(c("Comparison", "Analytes", "Cases / controls", "AUC, combined score (95% CI)"),
  cbind(lab2, within_tab$analytes, paste(within_tab$cases, "/", within_tab$controls), ci3(within_tab$AUC, within_tab$lo, within_tab$hi)))
# Extended Data Table 3: demographic factors and the combined score
covn <- function(x) { x <- gsub("AGE", "age", x); x <- gsub("smk", "smoking", x); gsub("Matrix", "sample type", x) }
edt3 <- rbind(c("Cancer type", "Cases / controls", "Covariates", "Demographics only", "Combined score only", "Demographics and score"),
  cbind(adj_tab$cancer, paste(fmtn(adj_tab$cases), "/", fmtn(adj_tab$controls)), covn(adj_tab$covariates),
        ci3(adj_tab$AUC_demo, adj_tab$AUC_demo_lo, adj_tab$AUC_demo_hi), ci3(adj_tab$AUC_score, adj_tab$AUC_score_lo, adj_tab$AUC_score_hi),
        ci3(adj_tab$AUC_both, adj_tab$AUC_both_lo, adj_tab$AUC_both_hi)))
# Supplementary Table 1: analyte coverage
pr <- do.call(rbind, strsplit(cov_tab$stratum, " \\| "))
cs4 <- as.character(cov_tab$CS); cs4[pr[, 1] == "Liver" & pr[, 2] == "NCIMD"] <- paste0(cs4[pr[, 1] == "Liver" & pr[, 2] == "NCIMD"], "^{a}")
edt4 <- rbind(c("Cancer type", "Cohort", "Sample type", "Cases", "Controls", "CR (%)", "NANA (%)", "CS (%)", "CPG (%)"),
  cbind(pr[, 1], coh_name[pr[, 2]], pr[, 3], cov_tab$cases, cov_tab$controls, cov_tab$CR, cov_tab$NANA, cs4, cov_tab$CPG))

# Tables in three-line style: bold title, rules above and below the header and at the bottom, no grid, note below.
# A cell may carry a raised footnote letter written as text^{a}.
tab3 <- function(m, widths, title, note, draw = TRUE) {
  pad <- 0.05; lh <- strheight("Ag\nAg", "inches") - strheight("Ag", "inches"); W <- sum(widths)
  wrap1 <- function(t, w, font) { if (grepl("\\^\\{", t)) return(t); wd <- strsplit(t, " ")[[1]]; out <- character(0); ln <- ""
    for (x in wd) { tr <- if (ln == "") x else paste(ln, x)
      if (strwidth(tr, "inches", font = font) > w - 2 * pad && ln != "") { out <- c(out, ln); ln <- x } else ln <- tr }
    c(out, ln) }
  cells <- lapply(seq_len(nrow(m)), function(i) lapply(seq_len(ncol(m)), function(j) wrap1(m[i, j], widths[j], if (i == 1) 2 else 1)))
  nl <- sapply(cells, function(r) max(sapply(r, length)))
  tw <- wrap1(title, W, 2); nw <- unlist(lapply(note, function(x) wrap1(x, W, 1)))
  H <- length(tw) * lh + 0.12 + sum(nl * lh + 2 * pad) + 0.1 + length(nw) * lh + 0.04
  if (!draw) return(H)
  plot.window(c(0, W), c(0, H), xaxs = "i", yaxs = "i"); xs <- c(0, cumsum(widths)); y <- H - 0.01
  for (k in seq_along(tw)) text(0, y - (k - 1) * lh, tw[k], adj = c(0, 1), font = 2)
  y <- y - length(tw) * lh - 0.1; segments(0, y, W, y, lwd = LW)
  for (i in seq_along(cells)) {
    for (j in seq_along(widths)) for (k in seq_along(cells[[i]][[j]])) { t <- cells[[i]][[j]][k]; x0 <- xs[j] + pad; y0 <- y - pad - (k - 1) * lh
      if (grepl("\\^\\{", t)) { b <- sub("\\^\\{.*", "", t); sp <- sub(".*\\^\\{([^}]*)\\}.*", "\\1", t)
        text(x0, y0, b, adj = c(0, 1)); text(x0 + strwidth(b), y0 + 0.35 * strheight("A"), sp, adj = c(0, 1)) }
      else text(x0, y0, t, adj = c(0, 1), font = if (i == 1) 2 else 1) }
    y <- y - (nl[i] * lh + 2 * pad); if (i == 1) segments(0, y, W, y, lwd = LW) }
  segments(0, y, W, y, lwd = LW); y <- y - 0.08
  for (k in seq_along(nw)) { t <- nw[k]
    if (grepl("\\^\\{", t)) { b <- sub("\\^\\{.*", "", t); sp <- sub(".*\\^\\{([^}]*)\\}(.*)", "\\1", t); rest <- sub(".*\\^\\{[^}]*\\}", "", t)
      text(0, y, b, adj = c(0, 1)); text(strwidth(b), y + 0.35 * strheight("A"), sp, adj = c(0, 1)); text(strwidth(b) + strwidth(sp), y, rest, adj = c(0, 1)) }
    else text(0, y, t, adj = c(0, 1)); y <- y - lh } }
save_table <- function(name, m, widths, title, note) {
  cairo_pdf(tempfile(fileext = ".pdf"), width = sum(widths), height = 10, pointsize = 9.5, family = "Arial")
  par(mar = c(0, 0, 0, 0), cex = 1); plot.new(); H <- tab3(m, widths, title, note, draw = FALSE); dev.off()
  save_fig(name, sum(widths), H, function() { par(mar = c(0, 0, 0, 0), cex = 1); plot.new(); tab3(m, widths, title, note) }) }
ED_TITLE <- c("Extended Data Table 1 | Combined and analyte Z-scores, AUC and sensitivity by cancer type", "Extended Data Table 2 | Case-only cancer types compared with pooled and matched urine controls", "Extended Data Table 3 | Demographic factors and the combined score")
ED_NOTE <- c("Z-scores are relative to the mean and s.d. of controls of the same sample type (urine n = 1,613, plasma n = 57). The combined Z-score difference is the mean combined Z-score of cases minus that of controls with a 95% bootstrap CI. AUC is for cases versus controls of the same sample type with a 95% bootstrap CI. Sensitivity is at 95% specificity with a Wilson 95% CI. Analyte columns give mean Z-scores among cases. All differences P < 0.0001 (two-sided Wilcoxon rank-sum test). n.m., measured in fewer than half of the cases.",
  "Cases from the three cohorts that enrolled no controls were compared with all urine controls pooled from the other cohorts, with each urine control group separately and with controls matched 3:1 on age (within 5 years), sex and race. The range covers the NCI-Maryland lung, prostate and liver studies, the University of Colorado and the Southern Community Cohort Study. For mesothelioma, for which race was not recorded, controls were matched on age, sex and smoking status, and control groups without CS were omitted. The score is the mean of all-sample Z-scores of CR and NANA (glioblastoma and pancreatic cancer) or of CR, NANA and CS (mesothelioma). AUC 95% CIs by the DeLong method. All comparisons with matched controls P < 0.0001 (two-sided Wilcoxon rank-sum test).",
  "Cross-validated AUC (five-fold, 95% bootstrap CI) of logistic regression models with demographic covariates alone and with demographic covariates and the all-sample combined score, and AUC of the combined score alone, for each cancer type versus controls of the same sample type, in samples with complete covariates. Covariates recorded in fewer than 80% of cases or without variation were omitted. Sex was omitted for breast cancer because all comparison controls were male. AUCs of the score alone differ slightly from Extended Data Table 1, which uses the control-referenced combined Z-score in all samples. BMI, body-mass index.")
save_table("ExtendedDataTable1", edt1, c(0.95, 0.6, 1.15, 1.3, 1.35, 0.45, 0.5, 0.45, 0.45), ED_TITLE[1], ED_NOTE[1])
save_table("ExtendedDataTable3", edt3, c(0.9, 0.85, 1.4, 1.35, 1.35, 1.35), ED_TITLE[3], ED_NOTE[3])
# Extended Data Table 2: case-only cancers vs pooled and matched urine controls
edt5 <- rbind(c("Cancer type", "Cases / pooled controls", "AUC vs pooled controls (95% CI)", "AUC range vs each control group",
                "Matched on", "Cases matched / available", "Median age, cases / controls", "AUC vs matched controls (95% CI)"),
  cbind(oc_tab$cancer, paste(fmtn(oc_tab$cases), "/", fmtn(oc_tab$pooled_controls)),
        ci3(oc_tab$AUC_pooled, oc_tab$AUC_pooled_lo, oc_tab$AUC_pooled_hi),
        sprintf("%.3f\u2013%.3f (%d groups)", oc_tab$AUC_min_group, oc_tab$AUC_max_group, oc_tab$n_control_groups),
        oc_tab$matched_on, paste(oc_tab$cases_matched, "/", oc_tab$cases_available), sprintf("%.0f / %.0f", oc_tab$age_cases, oc_tab$age_controls),
        ci3(oc_tab$AUC_matched, oc_tab$AUC_matched_lo, oc_tab$AUC_matched_hi)))
save_table("ExtendedDataTable2", edt5, c(0.95, 0.8, 1.05, 1.05, 0.75, 0.75, 0.75, 1.05), ED_TITLE[2], ED_NOTE[2])

# Supplementary Information (one PDF): title page and Supplementary Table 1 (analyte coverage)
ST1_TITLE <- "Supplementary Table 1 | Analyte coverage by cancer type, cohort and sample type"
ST1_NOTE <- c("Percentages are the proportion of samples in each stratum in which the analyte was measured.", "^{a}CS values in this stratum were recorded as integer codes rather than concentrations and were excluded.")
st1_w <- c(0.95, 1.75, 0.65, 0.55, 0.7, 0.6, 0.65, 0.6, 0.65)
si <- file.path(out_dir, "figures", "Supplementary_Information.pdf")
cairo_pdf(si, width = 8.5, height = 11, pointsize = 9.5, family = "Arial", onefile = TRUE)
par(mar = c(0, 0, 0, 0), cex = 1); plot.new(); plot.window(c(0, 8.5), c(0, 11), xaxs = "i", yaxs = "i")
text(0.75, 10.2, "Supplementary Information", adj = c(0, 1), font = 2, cex = 1.6)
text(0.75, 9.7, "A urine and plasma metabolite panel enables multi-cancer detection", adj = c(0, 1), font = 2)
text(0.75, 9.5, "with supervised and unsupervised learning", adj = c(0, 1), font = 2)
text(0.75, 8.7, "Contents", adj = c(0, 1), font = 2)
text(0.75, 8.45, "Supplementary Table 1 | Analyte coverage by cancer type, cohort and sample type (page 2)", adj = c(0, 1))
text(0.75, 8.25, "Supplementary Software 1 | R script that reproduces all analyses, tables and figures (separate .zip file)", adj = c(0, 1))
plot.new()
H1 <- tab3(edt4, st1_w, ST1_TITLE, ST1_NOTE, draw = FALSE)
par(fig = c(0.7 / 8.5, (0.7 + sum(st1_w)) / 8.5, (11 - 0.75 - H1) / 11, (11 - 0.75) / 11), new = TRUE); plot.new(); tab3(edt4, st1_w, ST1_TITLE, ST1_NOTE)
dev.off()

# Extended Data tables as JSON (for editable Word copies; not needed for the analysis)
if (requireNamespace("jsonlite", quietly = TRUE))
  jsonlite::write_json(list(t1 = edt1, t2 = edt5, t3 = edt3, s1 = edt4), file.path(out_dir, "tables", "ExtendedDataTables.json"))
cat("\nAll tables and figures written to", out_dir, "\n")
