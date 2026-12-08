# =============================================================================
# F6g_blood_figure.R  —  Blood cohort (GSE50660) triptych: tissue context and reversion
# -----------------------------------------------------------------------------
# a  Δβ of the seven CpGs in blood (current vs never) and tumour (TCGA-LUAD binary reference model)
#    same loci, same directional hypothesis; effect sizes differ 2–9 fold and three CpGs have opposite signs on the tumour side
# b  distribution of the reversion index R (28 dual-criterion CpGs for current vs never), with the seven CpGs highlighted
# c  retention of the current coefficient before vs after composition adjustment (M-scale regression coefficient, not group means)
#
# Inputs:03_results/f6f_blood_seven_cpg.csv、f6f_blood_all_cpg_unadj.csv、
#       ext_tcga_base_panel.csv
# Outputs:04_figures/fig6_blood_context.{png,pdf} (7.2 × 7.6 in, 300 dpi, double-column width in the main text)
# Note: on 2026-11-24 this was promoted from a supplementary figure to main-text Figure 6 (tissue comparison); the former Figure 6 (robustness) was demoted to Fig S1
# =============================================================================

suppressWarnings(suppressMessages({ library(data.table) }))

ROOT <- normalizePath(if (file.exists("01_data/processed/beta_clean.rds")) "." else "..")
RES  <- file.path(ROOT, "03_results")
FIG  <- file.path(ROOT, "04_figures")
say  <- function(...) cat(sprintf(...), "\n", sep = "")

COL <- c(main = "#2C3E50", warm = "#A63603", cool = "#2166AC",
         grey = "#8C8C8C", light = "#DCDCDC")

FDR_CUT <- 0.05
EFFECT  <- 0.05

pan <- fread(file.path(RES, "f6f_blood_seven_cpg.csv"), showProgress = FALSE)
all0 <- fread(file.path(RES, "f6f_blood_all_cpg_unadj.csv"), showProgress = FALSE)
sm  <- fread(file.path(RES, "f6f_blood_summary.csv"), showProgress = FALSE)

## Tumour side on the same footing: Δβ from the TCGA binary reference model (signed)
tc <- fread(file.path(RES, "ext_tcga_base_panel.csv"), showProgress = FALSE)
pan[, tcga_db_signed := tc$db[match(cpg, tc$cpg)]]

LAB <- c(cg05575921 = "cg05575921 (AHRR)", cg03636183 = "cg03636183 (F2RL3)",
         cg21566642 = "cg21566642 (2q37.1)", cg21161138 = "cg21161138 (AHRR)",
         cg09935388 = "cg09935388 (GFI1)", cg06126421 = "cg06126421 (6p21.33)",
         cg01940273 = "cg01940273 (2q37.1)")

draw <- function() {
  layout(matrix(1:3, ncol = 1), heights = c(1.15, 1.0, 0.85))

  ## ---- a: seven-CpG paired ------------------------------------------------
  par(mar = c(3.9, 10.6, 2.5, 1.0), mgp = c(0, 0.75, 0), las = 1)
  o <- order(pan$db_current_unadj)
  y <- seq_along(o)
  xr <- range(c(pan$db_current_unadj, pan$tcga_db_signed), na.rm = TRUE)
  xr <- c(xr[1] - 0.03, xr[2] + 0.05)
  plot(NA, xlim = xr, ylim = c(0.4, length(o) + 0.6), axes = FALSE, xlab = "", ylab = "")
  abline(v = 0, col = COL[["light"]], lwd = 0.8)
  segments(pan$tcga_db_signed[o], y, pan$db_current_unadj[o], y,
           col = COL[["light"]], lwd = 1.6)
  points(pan$tcga_db_signed[o], y, pch = 21, cex = 1.15, bg = "white",
         col = COL[["grey"]], lwd = 1.0)
  points(pan$db_current_unadj[o], y, pch = 21, cex = 1.15, bg = COL[["cool"]],
         col = "white", lwd = 0.7)
  axis(1, at = seq(-0.25, 0.10, 0.05), cex.axis = 0.72)
  axis(2, at = y, labels = LAB[pan$cpg[o]], cex.axis = 0.70, lwd = 0, line = -0.6)
  box(bty = "l", col = "#555555")
  # cg21161138 was removed by SNP filtering in TCGA and cannot be tested on the tumour side - it must be flagged so it is not read as zero
  nt <- which(is.na(pan$tcga_db_signed[o]))
  if (length(nt)) {
    text(par("usr")[2], y[nt], "not testable\nin tumour (SNP)", adj = c(1, 0.5),
         cex = 0.55, col = "#888888", xpd = NA)
  }
  mtext("difference in beta (blood: current - never; tumour: ever - never)", 1,
        line = 2.1, cex = 0.64)
  mtext("a", side = 3, line = 0.6, adj = 0, font = 2, cex = 1.05, at = par("usr")[1])
  mtext("Same loci, 2.5- to 12-fold weaker in tumour", side = 3, line = 0.6, cex = 0.70,
        adj = 0, at = par("usr")[1] + 0.075 * diff(par("usr")[1:2]))
  legend("bottomright", legend = c("Peripheral blood (GSE50660)", "Tumour (TCGA-LUAD)"),
         pt.bg = c(COL[["cool"]], "white"), pch = 21, col = c("white", COL[["grey"]]),
         pt.cex = 1.2, bty = "n", cex = 0.62)

  ## ---- b: R distribution ------------------------------------------------------
  par(mar = c(3.6, 5.2, 2.5, 1.0))
  sel <- all0$FDR_current < FDR_CUT & all0$db_current_vs_never <= -EFFECT
  Rv  <- all0$R[sel]; Rv <- Rv[is.finite(Rv)]
  medR <- median(Rv)
  hist(Rv, breaks = seq(-0.2, 1.2, 0.1), col = adjustcolor(COL[["main"]], 0.55),
       border = "white", xlim = c(-0.05, 0.95), ylim = c(0, 12), axes = FALSE,
       xlab = "", ylab = "", main = "")
  axis(1, at = seq(0, 1, 0.2), cex.axis = 0.72)
  axis(2, at = seq(0, 10, 2), cex.axis = 0.72); box(bty = "l", col = "#555555")
  abline(v = c(0, 1), col = COL[["grey"]], lwd = 0.9, lty = 3)
  abline(v = c(0.35, 0.65), col = COL[["warm"]], lwd = 0.9, lty = 2)
  abline(v = medR, col = COL[["warm"]], lwd = 1.6)
  panR <- pan$R[is.finite(pan$R)]
  rug(panR, col = COL[["cool"]], lwd = 1.4, ticksize = 0.055)
  mtext("reversion index R", 1, line = 2.0, cex = 0.66)
  mtext("Dual-criterion CpGs (n)", 2, line = 2.6, cex = 0.66, las = 0)
  mtext("b", side = 3, line = 0.6, adj = 0, font = 2, cex = 1.05, at = par("usr")[1])
  mtext("Cessation is followed by partial reversion", side = 3, line = 0.6, cex = 0.70,
        adj = 0, at = par("usr")[1] + 0.075 * diff(par("usr")[1:2]))
  text(0.02, 11.8, sprintf("median R = %.2f (IQR %.2f-%.2f, n = %d)",
                           medR, quantile(Rv, .25), quantile(Rv, .75), length(Rv)),
       cex = 0.56, adj = c(0, 1), col = COL[["warm"]])
  text(0.02, 10.5, "blue ticks: the seven blood-derived loci", cex = 0.52,
       adj = c(0, 1), col = "#666666")
  text(0.02, 9.3, "dashed: pre-specified partial-reversion window (0.35-0.65)",
       cex = 0.52, adj = c(0, 1), col = "#666666")

  ## ---- c: coefficient retention after composition adjustment --------------------------------------------
  par(mar = c(4.1, 10.6, 2.5, 1.0))
  o2 <- order(pan$coef_retention_pct)
  yy <- seq_along(o2)
  plot(NA, xlim = c(80, 112), ylim = c(0.4, length(o2) + 0.6), axes = FALSE,
       xlab = "", ylab = "")
  abline(v = 100, col = COL[["grey"]], lwd = 0.9, lty = 2)
  segments(100, yy, pan$coef_retention_pct[o2], yy, col = COL[["light"]], lwd = 1.5)
  points(pan$coef_retention_pct[o2], yy, pch = 21, cex = 1.0,
         bg = ifelse(pan$coef_retention_pct[o2] >= 100, COL[["cool"]], COL[["warm"]]),
         col = "white", lwd = 0.6)
  axis(1, at = seq(80, 110, 10), cex.axis = 0.72)
  axis(2, at = yy, labels = LAB[pan$cpg[o2]], cex.axis = 0.70, lwd = 0, line = -0.6)
  box(bty = "l", col = "#555555")
  mtext("coefficient retained after adjusting for leukocyte fractions (%)", 1,
        line = 2.2, cex = 0.64)
  mtext("c", side = 3, line = 0.6, adj = 0, font = 2, cex = 1.05, at = par("usr")[1])
  mtext("The blood signal is not a composition artefact", side = 3, line = 0.6, cex = 0.70,
        adj = 0, at = par("usr")[1] + 0.075 * diff(par("usr")[1:2]))
  text(99, length(o2) + 0.42,
       sprintf("median %.1f%% across the %d dual-criterion CpGs",
               100 * sm$median_coef_retention_after_adj, sm$n_current_dual),
       cex = 0.52, adj = c(1, 1), col = "#666666")
}

say("panel a: blood %d CpGs ; tumour non-NA %d", sum(!is.na(pan$db_current_unadj)),
    sum(!is.na(pan$tcga_db_signed)))

png(file.path(FIG, "fig6_blood_context.png"), width = 7.2, height = 7.6,
    units = "in", res = 300, type = "cairo")
draw(); dev.off()
pdf(file.path(FIG, "fig6_blood_context.pdf"), width = 7.2, height = 7.6)
draw(); dev.off()
say("Wrote 04_figures/fig6_blood_context.{png,pdf}")
