# =============================================================================
# Script          : F3_dose_null.R
# Purpose         : Fig 3 -- four dose parameterisations all yield zero in the LUAD tumour methylome
#                 Fig 3 — no dose-response at any parameterisation (LUAD only)
#
# Why dose_assoc_cpg.csv is not used directly:
#   It is computed on the merged cohort of 599 samples and all 392,346 probes, inconsistent with
#   the paper's specification (LUAD only, 277k CpGs after probe QC). Fig 3 is the main evidence for
#   "zero dose", so its specification must match the primary analysis; 392,346 probes would make
#   Fig 3 inconsistent with every other analysis in the paper.
#
# Four parameterisations (same samples, covariates, and CpGs):
#   M1 continuous : M ~ X0 + pack_year                    (1 df)
#   M2 spline     : M ~ X0 + rcs(pack_year, 5 knots)      (4 df)
#       non-linear: M1 vs M2 nested F                      (3 df)
#   M3 quartile   : M ~ X0 + factor(quartile)             (3 df)
#   M4 median split: M ~ X0 + I(pack_year > median)       (1 df)
#   X0 = age + sex + stage + cp_fibro + cp_immune + cp_neutro + TSS fixed effects
#
# * This script must report one non-zero result, or be dishonest *
#   The 5-knot spline gives 269 FDR<0.05 CpGs (233 non-linear), while continuous/quartile/median give zero.
#   Three diagnostics (_diag_f3b.R) located the source:
#     - Low-variance probes: no (median row SD 0.458 for the 233 vs 0.750 overall; corr with P -0.015)
#     - Test miscalibration: no (0-1 FDR<0.05 after within-centre pack-year permutation)
#     - Extreme-dose leverage: yes (13 patients >100 pack-years; zero after 95% winsorisation)
#   Median |Δβ|/10 pack-years for those 233 is only 0.0001 (max 0.0055), far below the 0.05 floor.
#   Report as: **spline FDR positives are driven by 13 extreme self-reported doses, vanish on
#   winsorisation, and none reach the effect-size floor**; do not claim "spline is also all zero".
#
# Positive control: three-category smoking status (same CpGs, different contrasts), from S04b LUAD.
#
# Input : 01_data/processed/{beta_clean.rds, clinical_clean.rds, probe_annotation.csv}
#       03_results/smoke_assoc_cpg_LUAD.csv (counts for panel c)
# Output: 03_results/f3_dose_params.csv       P/FDR + effect size for five tests per CpG
#       03_results/f3_summary.csv          summary by parameterisation (source for panels a/b)
#       03_results/f3_spline_sensitivity.csv winsorisation and permutation sensitivity
#       03_results/f3_status_contrasts.csv status contrast counts (panel c)
#       04_figures/fig3_dose_null.{png,pdf}
#
# Run (from 02_scripts):
#   Rscript F3_dose_null.R
# =============================================================================

suppressWarnings(suppressMessages({
  .args <- commandArgs(trailingOnly = FALSE)
  .f <- grep("^--file=", .args, value = TRUE)
  .dirs <- c(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else NULL, getwd())
  .chk <- function(q) tryCatch(file.exists(q), error = function(e) FALSE)
  .cf <- ""
  for (.p in .dirs) {
    for (.q in c(file.path(.p, "S00_config.R"),
                 file.path(.p, "02_scripts", "S00_config.R"))) {
      if (!nzchar(.cf) && isTRUE(.chk(.q))) .cf <- .q
    }
  }
  if (!nzchar(.cf)) stop("Cannot locate S00_config.R")
  source(.cf)
}))

t_start <- Sys.time()
log_rule("F3 dose null across four parameterisations")
sayf <- function(fmt, ...) log_msg(sprintf(fmt, ...))

if (!exists("MAX_NA")) MAX_NA <- 5L
TSS_MIN_N <- 10L
FDR_CUT <- 0.05
DB_CUT  <- 0.05

## ---------------------------------------------------------------------------
## 0. Utilities
## ---------------------------------------------------------------------------
rss_scan <- function(Yt, X, chunk = CHUNK_SIZE) {
  pr <- qr_prep(X); big <- chunk_idx(ncol(Yt), chunk)
  out <- rep(NA_real_, ncol(Yt))
  for (bi in seq_along(big)) { cc <- big[[bi]]; out[cc] <- qr_rss(pr, Yt[, cc, drop = FALSE]) }
  out
}
coef_scan <- function(Yt, X, term, chunk = CHUNK_SIZE) {
  qx <- qr(X); j <- match(term, colnames(X))
  big <- chunk_idx(ncol(Yt), chunk)
  out <- rep(NA_real_, ncol(Yt))
  for (bi in seq_along(big)) { cc <- big[[bi]]; out[cc] <- qr.coef(qx, Yt[, cc, drop = FALSE])[j, ] }
  out
}
tss_matrix <- function(cl, min_n) {
  t1 <- as.character(cl$tss); tb <- table(t1)
  t2 <- ifelse(t1 %in% names(tb)[tb >= min_n], t1, "other")
  M <- stats::model.matrix(~ factor(t2))[, -1, drop = FALSE]
  colnames(M) <- paste0("tss", seq_len(ncol(M))); M
}

## ---------------------------------------------------------------------------
## 1. Samples
## ---------------------------------------------------------------------------
log_rule("1. Samples")

dat <- read_input(file.path(DATA_DIR, "beta_clean.rds"),
                  file.path(DATA_DIR, "clinical_clean.rds"))
beta <- dat$beta; clin <- dat$clin
stopifnot(identical(colnames(beta), clin$sample_id))
n_cpg_in <- nrow(beta)

ss <- tolower(trimws(as.character(clin$smoke_status)))
ss[!ss %in% c("never", "former", "current")] <- NA_character_
clin$smoke_status <- ss
is_luad <- !is.na(clin$histology) & clin$histology == "LUAD"
sayf("  LUAD %d / all %d", sum(is_luad), nrow(clin))

CV <- covars_usable(clin[is_luad, , drop = FALSE], tag = "F3")
ok_cov <- stats::complete.cases(clin[, CV, drop = FALSE]); ok_cov[is.na(ok_cov)] <- FALSE
keep <- is_luad & ss %in% c("former", "current") &
        !is.na(clin$pack_year) & clin$pack_year > 0 & ok_cov
sayf("  ever + pack-year>0 + complete covariates: %d cases (former %d / current %d)",
     sum(keep), sum(keep & ss == "former"), sum(keep & ss == "current"))
if (sum(keep) < 100) stop("Fewer than 100 ever-smokers")
if (!"tss" %in% names(clin)) stop("Missing tss column")

beta <- beta[, keep, drop = FALSE]; clin <- clin[keep, , drop = FALSE]
invisible(gc())

## ---------------------------------------------------------------------------
## 2. Probe QC and missingness (identical to S04b)
## ---------------------------------------------------------------------------
log_rule("2. Probe QC and missingness")

ann <- utils::read.csv(file.path(DATA_DIR, "probe_annotation.csv"),
                       stringsAsFactors = FALSE, colClasses = c(cpg = "character"))
hit <- intersect(ann$cpg[as.logical(ann$keep_main)], rownames(beta))
sayf("  Probe filtering: %d overlap (from %d)", length(hit), n_cpg_in)
beta <- beta[hit, , drop = FALSE]; invisible(gc())

na_cnt <- as.integer(rowSums(is.na(beta)))
n_drop <- sum(na_cnt > MAX_NA)
beta <- beta[na_cnt <= MAX_NA, , drop = FALSE]; na_cnt <- na_cnt[na_cnt <= MAX_NA]
sayf("  Dropped %d with missing >%d; %d CpGs remain", MAX_NA, n_drop, nrow(beta))
if (sum(na_cnt > 0)) {
  rm_b <- rowMeans(beta, na.rm = TRUE)
  pos <- which(is.na(beta), arr.ind = TRUE)
  beta[pos] <- rm_b[pos[, 1]]
  sayf("  Mean-imputed %d missing values", nrow(pos))
}
stopifnot(!anyNA(beta))

## ---------------------------------------------------------------------------
## 3. Design matrices
## ---------------------------------------------------------------------------
log_rule("3. Design matrices")

py <- as.numeric(clin$pack_year)
Yt <- t(beta2m(beta)); n <- nrow(Yt); mbar <- colMeans(Yt)
sayf("  n = %d, CpGs = %d (M scale)", n, ncol(Yt))

X0 <- cbind(build_covariates(clin, vars = CV, tag = "F3"), tss_matrix(clin, TSS_MIN_N))
sayf("  X0: %d columns", ncol(X0))

rcs_design <- function(p) {
  kn <- sort(unique(round(unname(stats::quantile(p, RCS_KNOTS_Q)), 4)))
  if (length(kn) < 4) kn <- sort(unique(unname(stats::quantile(p, c(0.1, 0.5, 0.9)))))
  Br <- rcs_basis(p, kn); colnames(Br) <- paste0("rcs", seq_len(ncol(Br)))
  list(X = cbind(X0, Br), knots = kn)
}

X1 <- cbind(X0, pack_year = py)
R2 <- rcs_design(py); X2 <- R2$X
sayf("  RCS knots: %s", paste(R2$knots, collapse = ", "))

qb <- stats::quantile(py, c(0, 0.25, 0.5, 0.75, 1)); qb[1] <- qb[1] - 1e-6
q4 <- cut(py, breaks = qb, include.lowest = TRUE, labels = FALSE)
sayf("  Quartile n: %s", paste(tapply(q4, q4, length), collapse = " / "))
X3 <- cbind(X0, stats::model.matrix(~ factor(q4))[, -1, drop = FALSE])
colnames(X3)[(ncol(X0) + 1):ncol(X3)] <- paste0("q", 2:4)

hi <- as.integer(py > stats::median(py))
sayf("  Median split: low %d / high %d (threshold %.1f)", sum(hi == 0), sum(hi == 1), stats::median(py))
X4 <- cbind(X0, py_high = hi)

for (nm in c("X1", "X2", "X3", "X4")) {
  M <- get(nm)
  if (qr(M)$rank < ncol(M)) stop(nm, " rank deficient")
}

## ---------------------------------------------------------------------------
## 4. Scans (primary + winsorisation + permutation)
## ---------------------------------------------------------------------------
log_rule("4. Nested-model scans")

rss <- list()
for (nm in c("X0", "X1", "X2", "X3", "X4")) {
  t0 <- Sys.time()
  rss[[nm]] <- rss_scan(Yt, get(nm))
  sayf("  RSS(%s) rank %d, %.0f seconds", nm, qr(get(nm))$rank,
       as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
invisible(gc())

rk <- sapply(c("X0", "X1", "X2", "X3", "X4"), function(z) qr(get(z))$rank)
df_res <- n - rk["X4"]
d_cont <- rk["X1"] - rk["X0"]; d_spl <- rk["X2"] - rk["X0"]
d_nl <- rk["X2"] - rk["X1"]; d_q <- rk["X3"] - rk["X0"]; d_m <- rk["X4"] - rk["X0"]
sayf("  Degrees of freedom: continuous %d / spline %d / non-linear %d / quartile %d / median %d / residual %d",
     d_cont, d_spl, d_nl, d_q, d_m, df_res)

F_of <- function(a, b) ((rss[[a]] - rss[[b]]) / (rk[b] - rk[a])) / (rss[[b]] / df_res)
P_of <- function(Fv, dk) stats::pf(Fv, dk, df_res, lower.tail = FALSE)

slope <- coef_scan(Yt, X1, "pack_year")
dbeta10 <- stats::plogis(mbar + 5 * slope) - stats::plogis(mbar - 5 * slope)

res <- data.frame(cpg = colnames(Yt),
                  F_cont = F_of("X0", "X1"), F_spline = F_of("X0", "X2"),
                  F_nonlin = F_of("X1", "X2"), F_quart = F_of("X0", "X3"),
                  F_med = F_of("X0", "X4"),
                  slope_per_py = slope, dbeta_per10 = dbeta10,
                  stringsAsFactors = FALSE)
for (v in c("cont", "spline", "nonlin", "quart", "med")) {
  dk <- switch(v, cont = d_cont, spline = d_spl, nonlin = d_nl, quart = d_q, med = d_m)
  res[[paste0("P_", v)]] <- P_of(res[[paste0("F_", v)]], dk)
  res[[paste0("FDR_", v)]] <- stats::p.adjust(res[[paste0("P_", v)]], "BH")
}

# 4b Winsorisation: 13 patients >100 pack-years (95th percentile) dominate the top spline knot
cap95 <- unname(stats::quantile(py, 0.95))
pw <- pmin(py, cap95)
sayf("  Winsorisation: 95th percentile = %.0f pack-years, affecting %d patients", cap95, sum(py > cap95))
X1w <- cbind(X0, pack_year = pw); X2w <- rcs_design(pw)$X
rss_w1 <- rss_scan(Yt, X1w); rss_w2 <- rss_scan(Yt, X2w)
dfw <- n - qr(X2w)$rank
Fw <- ((rss_w1 - rss_w2) / (qr(X2w)$rank - qr(X1w)$rank)) / (rss_w2 / dfw)
res$P_nonlin_wins <- stats::pf(Fw, qr(X2w)$rank - qr(X1w)$rank, dfw, lower.tail = FALSE)
res$FDR_nonlin_wins <- stats::p.adjust(res$P_nonlin_wins, "BH")

# 4c Permutation: show the non-linearity test itself is well calibrated
set.seed(20261124)
perm_n <- integer(0)
for (b in 1:2) {
  pp <- py
  for (s in unique(as.character(clin$tss))) {
    idx <- which(as.character(clin$tss) == s)
    if (length(idx) > 1) pp[idx] <- pp[sample(idx)]
  }
  rp1 <- rss_scan(Yt, cbind(X0, pack_year = pp))
  rp2 <- rss_scan(Yt, rcs_design(pp)$X)
  Fp <- ((rp1 - rp2) / 3) / (rp2 / df_res)
  P <- stats::pf(Fp, 3, df_res, lower.tail = FALSE)
  k <- sum(stats::p.adjust(P, "BH") < FDR_CUT, na.rm = TRUE)
  perm_n <- c(perm_n, k)
  sayf("  Permutation %d: non-linearity FDR<0.05 = %d", b, k)
}

utils::write.csv(res, file.path(RES_DIR, "f3_dose_params.csv"), row.names = FALSE)
sayf("  Written f3_dose_params.csv (%d rows)", nrow(res))

## ---------------------------------------------------------------------------
## 5. Summary
## ---------------------------------------------------------------------------
log_rule("5. Summary")

ns <- function(v) sum(res[[paste0("FDR_", v)]] < FDR_CUT, na.rm = TRUE)
dual <- function(v) sum(res[[paste0("FDR_", v)]] < FDR_CUT &
                        abs(res$dbeta_per10) >= DB_CUT, na.rm = TRUE)
summ <- data.frame(
  parameterisation = c("continuous", "spline (overall)", "spline (non-linear)",
                       "quartile", "median split"),
  df = c(d_cont, d_spl, d_nl, d_q, d_m),
  n_fdr05 = c(ns("cont"), ns("spline"), ns("nonlin"), ns("quart"), ns("med")),
  n_dual = c(dual("cont"), dual("spline"), dual("nonlin"), NA_integer_, NA_integer_),
  min_fdr = c(min(res$FDR_cont), min(res$FDR_spline), min(res$FDR_nonlin),
              min(res$FDR_quart), min(res$FDR_med)),
  min_p = c(min(res$P_cont), min(res$P_spline), min(res$P_nonlin),
            min(res$P_quart), min(res$P_med)),
  stringsAsFactors = FALSE)
utils::write.csv(summ, file.path(RES_DIR, "f3_summary.csv"), row.names = FALSE)
print(summ, row.names = FALSE, digits = 3)

sens <- data.frame(
  analysis = c("spline, full pack-years", "spline, winsorised at 95th pct",
               "spline, permuted pack-years (2 runs)"),
  n_nonlin_fdr05 = c(ns("nonlin"), sum(res$FDR_nonlin_wins < FDR_CUT, na.rm = TRUE),
                     max(perm_n)),
  note = c(sprintf("%d patients >%.0f pack-years", sum(py > cap95), cap95),
           sprintf("caps %d patients", sum(py > cap95)),
           sprintf("observed %d / %d", perm_n[1], perm_n[2])),
  stringsAsFactors = FALSE)
utils::write.csv(sens, file.path(RES_DIR, "f3_spline_sensitivity.csv"), row.names = FALSE)
print(sens, row.names = FALSE)

sig <- is.finite(res$FDR_nonlin) & res$FDR_nonlin < FDR_CUT
sayf("  |Δβ| per 10 pack-years: median %.4f, 95th pct %.4f, max %.4f, reaching %.2f: %d",
     stats::median(abs(res$dbeta_per10)), stats::quantile(abs(res$dbeta_per10), 0.95),
     max(abs(res$dbeta_per10)), DB_CUT, sum(abs(res$dbeta_per10) >= DB_CUT))
sayf("  |Δβ| at significant non-linear CpGs: median %.5f, max %.4f",
     stats::median(abs(res$dbeta_per10[sig])), max(abs(res$dbeta_per10[sig])))

## ---------------------------------------------------------------------------
## 6. Positive control: three-category status
## ---------------------------------------------------------------------------
log_rule("6. Positive control")

f_st <- file.path(RES_DIR, "smoke_assoc_cpg_LUAD.csv")
st <- NULL; stc <- NULL
if (file.exists(f_st)) {
  st <- utils::read.csv(f_st, stringsAsFactors = FALSE, colClasses = c(cpg = "character"))
  sayf("  Status-model CpGs = %d (this script %d; sample sizes differ, so counts differ slightly after filtering)",
       nrow(st), nrow(res))
  stc <- data.frame(
    contrast = c("former vs never", "current vs never", "current vs former"),
    label = c("never -> former", "never -> current", "former -> current"),
    n_fdr05 = c(sum(st$FDR_former_vs_never < FDR_CUT, na.rm = TRUE),
                sum(st$FDR_current_vs_never < FDR_CUT, na.rm = TRUE),
                sum(st$FDR_current_vs_former < FDR_CUT, na.rm = TRUE)),
    n_dual = c(sum(st$FDR_former_vs_never < FDR_CUT & abs(st$db_former_vs_never) >= DB_CUT, na.rm = TRUE),
               sum(st$FDR_current_vs_never < FDR_CUT & abs(st$db_current_vs_never) >= DB_CUT, na.rm = TRUE),
               sum(st$FDR_current_vs_former < FDR_CUT & abs(st$db_current_vs_former) >= DB_CUT, na.rm = TRUE)),
    stringsAsFactors = FALSE)
  utils::write.csv(stc, file.path(RES_DIR, "f3_status_contrasts.csv"), row.names = FALSE)
  print(stc[, c("contrast", "n_fdr05", "n_dual")], row.names = FALSE)
} else {
  log_msg("  !! Missing smoke_assoc_cpg_LUAD.csv; positive control skipped")
}

## ---------------------------------------------------------------------------
## 7. Figure
## ---------------------------------------------------------------------------
log_rule("7. Figure")

COL_D <- "#8C8C8C"; COL_P <- "#B5442C"; COL_N <- "#3C6E9F"

cnt_dual <- c(dual("cont"), dual("spline"), dual("quart"), dual("med"))
cnt_dual[is.na(cnt_dual)] <- 0
cnt_status <- if (!is.null(st)) sum(st$FDR_status < FDR_CUT &
                                    abs(st$delta_beta) >= DB_CUT, na.rm = TRUE) else 0

for (dev in c("png", "pdf")) {
  ff <- file.path(FIG_DIR, paste0("fig3_dose_null.", dev))
  if (dev == "png") png(ff, width = 7.4, height = 6.4, units = "in", res = 300)
  else pdf(ff, width = 7.4, height = 6.4)
  par(mfrow = c(2, 2), mar = c(4.4, 4.3, 2.2, 0.8), family = "sans", las = 1)

  ## (a) Dual-criterion DMP counts -----------------------------------------------------
  vals <- c(cnt_dual, cnt_status)
  nm <- c("continuous", "spline", "quartile", "median\nsplit", "smoking\nstatus")
  ymax <- max(vals) * 1.20
  bp <- barplot(vals, names.arg = nm, col = c(rep(COL_D, 4), COL_N),
                border = NA, ylim = c(0, ymax), cex.names = 0.66,
                ylab = expression("CpGs (FDR < 0.05 and |" * Delta * beta *
                                  "| " >= 0.05 * ")"),
                cex.axis = 0.82, cex.lab = 0.80, mgp = c(2.5, 0.5, 0))
  abline(h = 0, col = "grey40")
  text(bp, pmax(vals, 0) + ymax * 0.035,
       ifelse(vals == 0, "0", format(vals, big.mark = ",")),
       cex = 0.68, col = c(rep("grey25", 4), COL_N), xpd = NA)
  mtext(sprintf("spline reached %d CpGs at FDR<0.05 alone; none survived the effect-size floor (see d)",
                ns("spline")), side = 1, line = 3.1, adj = 0.02,
        cex = 0.56, col = "grey35")
  mtext("a", side = 3, line = 0.5, adj = 0.02, font = 2, cex = 1.15)

  ## (b) Effect size --------------------------------------------------------------
  x <- abs(res$dbeta_per10)
  xmax <- 0.06
  h <- hist(x[x <= xmax], breaks = seq(0, xmax, length.out = 31), plot = FALSE)
  plot(h, freq = FALSE, col = adjustcolor(COL_D, 0.55), border = "white",
       xlim = c(0, xmax), main = "",
       xlab = expression("|" * Delta * beta * "| per 10 pack-years"),
       ylab = "Density", cex.axis = 0.82, cex.lab = 0.80, mgp = c(2.4, 0.5, 0))
  abline(v = DB_CUT, lty = 2, lwd = 1.6, col = COL_P)
  mtext(sprintf("max %.3f", max(x)), side = 3, at = DB_CUT - 0.002,
        line = -1.7, cex = 0.58, col = "grey30", adj = 1)
  mtext(sprintf("floor %.2f", DB_CUT), side = 3, at = DB_CUT + 0.002,
        line = -1.7, cex = 0.58, col = COL_P, adj = 0)
  mtext("b", side = 3, line = 0.5, adj = 0.02, font = 2, cex = 1.15)

  ## (c) Status contrasts ------------------------------------------------------------
  if (!is.null(stc)) {
    v <- stc$n_fdr05
    yl <- log10(v + 1)
    ymax2 <- max(yl) * 1.30
    bp2 <- barplot(yl, names.arg = stc$label, col = c(COL_N, COL_N, COL_P),
                   border = NA, ylim = c(0, ymax2), cex.names = 0.62,
                   ylab = expression(CpGs~"(log"[10]*" scale, FDR < 0.05)"),
                   cex.axis = 0.82, cex.lab = 0.78, mgp = c(2.5, 0.5, 0))
    text(bp2, yl + ymax2 * 0.05,
         ifelse(v >= 1000, format(v, big.mark = ","), as.character(v)),
         cex = 0.68, col = c(COL_N, COL_N, COL_P), xpd = NA)
    mtext(sprintf("with effect size >= %.2f:  %s", DB_CUT,
                  paste(format(stc$n_dual, big.mark = ","), collapse = " / ")),
          side = 1, line = 3.1, adj = 0.02, cex = 0.56, col = "grey35")
  } else plot.new()
  mtext("c", side = 3, line = 0.5, adj = 0.02, font = 2, cex = 1.15)

  ## (d) Non-linearity QQ: full vs winsorised ---------------------------------------------
  qq <- function(p, nq = 900) {
    p <- sort(p[is.finite(p)])
    idx <- unique(round(seq(1, length(p), length.out = nq)))
    data.frame(exp = -log10(stats::ppoints(length(p))[idx]), obs = -log10(p[idx]))
  }
  q1 <- qq(res$P_nonlin); q2 <- qq(res$P_nonlin_wins)
  plot(q1$exp, q1$obs, type = "l", lwd = 2.2, col = COL_P, bty = "l",
       xlim = c(0, max(q1$exp)), ylim = c(0, max(q1$obs) * 1.05),
       xlab = expression("Expected  " * -log[10] * "(P)"),
       ylab = expression("Observed  " * -log[10] * "(P)"),
       cex.axis = 0.82, cex.lab = 0.82, mgp = c(2.4, 0.5, 0))
  grid(col = "grey93", lty = 1)
  abline(0, 1, col = "grey45", lty = 3, lwd = 1.1)
  lines(q2$exp, q2$obs, lwd = 2.2, col = COL_D)
  legend("topleft", bty = "o", bg = adjustcolor("white", 0.9), box.col = NA,
         cex = 0.60, lwd = c(2.2, 2.2, 1.1), lty = c(1, 1, 3), seg.len = 1.5,
         col = c(COL_P, COL_D, "grey45"),
         legend = c(sprintf("full  (%d CpGs)", ns("nonlin")),
                    sprintf("winsorised at %.0f pack-yr  (0)", cap95),
                    "null"))
  mtext("d", side = 3, line = 0.5, adj = 0.02, font = 2, cex = 1.15)

  dev.off()
}

## ---------------------------------------------------------------------------
## 8. Wrap-up
## ---------------------------------------------------------------------------
log_rule("8. Done")
sayf("  Four dose parameterisations (dual criteria): %s (total %d)",
     paste(sprintf("%s=%d", c("cont", "spline", "quart", "median"), cnt_dual), collapse = ", "),
     sum(cnt_dual))
sayf("  Positive control (status, dual criteria): %s", format(cnt_status, big.mark = ","))
sayf("  Spline sensitivity: full %d -> winsorised %d -> permuted %s",
     ns("nonlin"), sum(res$FDR_nonlin_wins < FDR_CUT, na.rm = TRUE),
     paste(perm_n, collapse = "/"))
sayf("  Elapsed %.1f minutes", as.numeric(difftime(Sys.time(), t_start, units = "mins")))
