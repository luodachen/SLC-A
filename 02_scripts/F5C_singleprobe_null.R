# =============================================================================
# F5C_singleprobe_null.R  ·  Fig 5C: dual view of effect size and significance for single-probe dose correlations
#
# Panel (d) shows lambda for successively adjusted models against a permutation
# null-distribution reference band. The unadjusted tumour-side lambda is inflated
# (1.95 vs 1.15 in adjacent normal), but that inflation is not a usable
# between-group metric and does not represent diffuse low-amplitude signal:
#   · adding cell composition (cp_epi + cp_immune)         lambda 1.95 -> 1.48
#   · further adding age / sex / cohort (LUAD vs LUSC)     lambda -> 1.00
#   · permuting pack-year within group (100 times, n=54)   random lambda 10-90% quantile 1.08-2.18,
#     observed 1.94 falls within it (empirical P = 0.16)
# Read together, the inflation falls inside the random interval and drops below 1
# once fully adjusted. Panel (c) (|r| distribution) is independent of this and is
# retained.
#
# Input: 03_results/paired_tissue_dose_cpg.csv
#       03_results/l2b_lambda_summary.csv
#       03_results/l2b_permutation_summary.csv
# Output: 04_figures/fig5c_singleprobe_null.{png,pdf}
#       03_results/fig5c_stats.csv
# =============================================================================

suppressWarnings(suppressMessages({
  ROOT <- normalizePath(if (file.exists("01_data/processed/beta_clean.rds")) "." else "..")
  RES  <- file.path(ROOT, "03_results")
  FIG  <- file.path(ROOT, "04_figures")
}))
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
log_msg <- function(...) cat(sprintf(...), "\n", sep = "")

log_msg("[1/4] Reading L2 probe-level results and L2b model scan")
d <- utils::read.csv(file.path(RES, "paired_tissue_dose_cpg.csv"), stringsAsFactors = FALSE)
ok <- is.finite(d$r_normal) & is.finite(d$r_tumour) &
      is.finite(d$P_normal) & is.finite(d$P_tumour)
d  <- d[ok, ]
n_pair <- 54L
r_crit <- { tf <- stats::qt(0.975, n_pair - 2); tf / sqrt(tf^2 + n_pair - 2) }
r_null <- 0.6745 / sqrt(n_pair - 1)
log_msg("      valid CpGs %d | paired n = %d", nrow(d), n_pair)

lam <- function(p) {
  p <- pmax(pmin(p, 1 - 1e-15), 1e-300)
  stats::median(stats::qchisq(1 - p, 1)) / stats::qchisq(0.5, 1)
}
LAM_N <- lam(d$P_normal); LAM_T <- lam(d$P_tumour)
an <- abs(d$r_normal); at <- abs(d$r_tumour)

ls <- utils::read.csv(file.path(RES, "l2b_lambda_summary.csv"), stringsAsFactors = FALSE)
ps <- utils::read.csv(file.path(RES, "l2b_permutation_summary.csv"), stringsAsFactors = FALSE)
log_msg("      L2b models %d; permutation n = %d", nrow(ls), ps$n_perm[1])

st <- data.frame(
  item = c("n_cpg", "n_pairs", "median_abs_r_normal", "median_abs_r_tumour",
           "median_diff", "null_median_abs_r", "critical_abs_r_p05",
           "lambda_normal_unadj", "lambda_tumour_unadj",
           "lambda_tumour_adjfull", "lambda_normal_adjfull",
           "lambda_perm_q10", "lambda_perm_q50", "lambda_perm_q90",
           "lambda_perm_empP",
           "frac_p05_normal", "frac_p05_tumour",
           "interaction_FDR05"),
  value = c(nrow(d), n_pair, stats::median(an), stats::median(at),
            stats::median(at) - stats::median(an), r_null, r_crit,
            LAM_N, LAM_T,
            ls$lambda[ls$model == "T3_all_demo"], ls$lambda[ls$model == "N1_demo"],
            ps$q10[ps$tissue == "tumour"], ps$q50[ps$tissue == "tumour"],
            ps$q90[ps$tissue == "tumour"], ps$emp_P[ps$tissue == "tumour"],
            mean(d$P_normal < 0.05), mean(d$P_tumour < 0.05),
            sum(d$FDR_delta < 0.05, na.rm = TRUE))
)
utils::write.csv(st, file.path(RES, "fig5c_stats.csv"), row.names = FALSE)
cat("\n--- Fig 5C statistics ---\n"); print(st, row.names = FALSE, digits = 3)

# ---- Plotting -----------------------------------------------------------------
COLN <- "#3C6E9F"; COLT <- "#B5442C"; XL <- 0.62

for (dev in c("png", "pdf")) {
  ff <- file.path(FIG, paste0("fig5c_singleprobe_null.", dev))
  if (dev == "png") png(ff, width = 7.1, height = 3.3, units = "in", res = 300)
  else pdf(ff, width = 7.1, height = 3.3)
  par(mfrow = c(1, 2), mar = c(4.9, 4.0, 2.0, 0.9), family = "sans", las = 1)

  ## (c) Effect size: |r| distribution -----------------------------------------------------
  hn <- hist(an[an <= XL], breaks = seq(0, XL, 0.01), plot = FALSE)
  ht <- hist(at[at <= XL], breaks = seq(0, XL, 0.01), plot = FALSE)
  ymax <- max(c(hn$density, ht$density)) * 1.34
  plot(NA, xlim = c(0, XL), ylim = c(0, ymax), bty = "l",
       xlab = "|r|  (probe-level dose correlation)",
       ylab = "Density", cex.axis = 0.88, cex.lab = 0.9, mgp = c(2.3, 0.5, 0))
  grid(col = "grey93", lty = 1)
  rect(hn$breaks[-length(hn$breaks)], 0, hn$breaks[-1], hn$density,
       col = adjustcolor(COLN, 0.26), border = NA)
  rect(ht$breaks[-length(ht$breaks)], 0, ht$breaks[-1], ht$density,
       col = adjustcolor(COLT, 0.26), border = NA)
  lines(stats::density(an[an <= XL], adjust = 1.4), col = COLN, lwd = 2)
  lines(stats::density(at[at <= XL], adjust = 1.4), col = COLT, lwd = 2)
  abline(v = r_null, lty = 3, lwd = 1.3, col = "grey35")
  abline(v = r_crit, lty = 2, lwd = 1.5, col = "grey10")
  legend("topright", bty = "o", bg = adjustcolor("white", 0.88), box.col = NA,
         cex = 0.64, lwd = c(2, 2, 1.3, 1.5), lty = c(1, 1, 3, 2),
         seg.len = 1.5, y.intersp = 1.02,
         col = c(COLN, COLT, "grey35", "grey10"),
         legend = c(sprintf("Adjacent normal  median |r| %.3f", stats::median(an)),
                    sprintf("Tumour  median |r| %.3f", stats::median(at)),
                    sprintf("null median %.3f", r_null),
                    sprintf("P = 0.05 threshold %.3f", r_crit)))
  mtext("c", side = 3, line = 0.4, adj = 0.02, font = 2, cex = 1.1)

  ## (d) lambda across adjustment layers + permutation null band ---------------------------------------
  order_t <- c("T0_unadj", "T2_epi_immune", "T3_all_demo")
  order_n <- c("N0_unadj", "N1_demo")
  lab_t <- c("unadj.", "+ comp.", "+ subtype, demo.")
  lt <- ls[match(order_t, ls$model), ]
  ln <- ls[match(order_n, ls$model), ]

  lo <- min(c(ls$lambda, ps$q10)) - 0.10
  hi <- max(c(ls$lambda, ps$q90)) + 0.12
  plot(NA, xlim = c(0.55, 3.78), ylim = c(lo, hi), bty = "l", xaxt = "n",
       xlab = "", ylab = expression("Genomic inflation factor  " * lambda),
       cex.axis = 0.88, cex.lab = 0.9, mgp = c(2.4, 0.5, 0))
  # Draw order: grid -> permutation null band -> lambda=1 reference line, to avoid the grid covering the band
  grid(nx = NA, ny = NULL, col = "grey93", lty = 1)
  rect(0.55, ps$q10[ps$tissue == "tumour"], 3.52, ps$q90[ps$tissue == "tumour"],
       col = adjustcolor("grey60", 0.20), border = NA)
  abline(h = 1, lty = 2, col = "grey30", lwd = 1.2)

  # Adjacent normal: drawn only at ticks 1 and 3 (the original had only unadjusted and fully adjusted)
  xn <- c(1, 3)
  lines(xn, ln$lambda, col = COLN, lwd = 2.0, lty = 1)
  points(xn, ln$lambda, pch = 21, bg = COLN, col = "white", cex = 1.5, lwd = 1.2)
  # Tumour: three ticks
  lines(1:3, lt$lambda, col = COLT, lwd = 2.2)
  points(1:3, lt$lambda, pch = 22, bg = COLT, col = "white", cex = 1.6, lwd = 1.2)

  # The tick at x=1 is too close to the y-axis and visually misaligned with the label; remove tick marks and keep only text labels
  axis(1, at = 1:3, labels = lab_t, cex.axis = 0.66, padj = 0.9,
       line = 0.3, tick = FALSE)

  text(1:3, lt$lambda, sprintf("%.2f", lt$lambda), pos = 3, cex = 0.66,
       col = COLT, xpd = NA, offset = 0.45)
  text(xn, ln$lambda, sprintf("%.2f", ln$lambda), pos = 4, cex = 0.66,
       col = COLN, xpd = NA, offset = 0.45)

  legend("topright", bty = "o", bg = adjustcolor("white", 0.9), box.col = NA,
         cex = 0.64, pch = c(22, 21), pt.bg = c(COLT, COLN), pt.cex = 1.3,
         col = c(COLT, COLN), lwd = 1.8, seg.len = 1.4, y.intersp = 1.15,
         legend = c("Tumour", "Adjacent normal"))
  mtext(sprintf("random pack-year (10-90%%): %.2f-%.2f, observed %.2f, P = %.2f",
                ps$q10[ps$tissue == "tumour"], ps$q90[ps$tissue == "tumour"],
                ps$observed[ps$tissue == "tumour"],
                ps$emp_P[ps$tissue == "tumour"]),
        side = 1, line = 3.35, cex = 0.60, col = "grey35")
  mtext("d", side = 3, line = 0.4, adj = 0.02, font = 2, cex = 1.1)
  dev.off()
}

log_msg("[4/4] Done: %s", file.path(FIG, "fig5c_singleprobe_null.png"))

cat("\n--- Interpretation points ---\n")
cat(sprintf("  Effect size: median |r| on both sides is far below the critical %.3f, so single-probe inference is not possible\n", r_crit))
cat(sprintf("  lambda: tumour unadjusted %.2f (within the random band %.2f-%.2f) -> fully adjusted %.2f\n",
            LAM_T, ps$q10[ps$tissue == "tumour"], ps$q90[ps$tissue == "tumour"],
            ls$lambda[ls$model == "T3_all_demo"]))
cat(sprintf("  lambda: adjacent normal unadjusted %.2f -> fully adjusted %.2f (below the permutation median %.2f)\n",
            LAM_N, ls$lambda[ls$model == "N1_demo"],
            ps$q50[ps$tissue == "normal"]))
cat("  → The unadjusted inflation can be explained by composition and subtype and is indistinguishable from random pack-year;\n")
cat("    after adjustment neither tissue has a detectable genome-wide dose structure; the tissue difference holds only at the prespecified panel level.\n")
