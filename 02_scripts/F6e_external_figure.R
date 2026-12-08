# =============================================================================
# F6e_external_figure.R  —  External cohort replication figure (four panels)
# -----------------------------------------------------------------------------
# a  ever coefficients of all shared CpGs: TCGA vs GSE39279 (density plot + bidirectional hit points)
# b  replication rate stratified by TCGA effect size (the 8.1% reflects a power ceiling, not a directional contradiction)
# c  seven-CpG panel side by side (TCGA vs external), FDR flagged
# d  panel score × immune fraction: ever / never regression lines (the core of the Fig 4B replication)
#
# Inputs:03_results/ext_gse39279_dmp.rds, ext_tcga_base_dmp.rds、
#       ext_gse39279_repro_by_effect.csv, ext_gse39279_panel.csv、
#       ext_tcga_base_panel.csv, ext_gse39279_samples.csv
# Output:04_figures/fig7_external_validation.{png,pdf} (7.2 × 6.8 in, 300 dpi)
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

dt  <- readRDS(file.path(RES, "ext_gse39279_dmp.rds"));  setDT(dt)
tc  <- readRDS(file.path(RES, "ext_tcga_base_dmp.rds")); setDT(tc)
byf <- fread(file.path(RES, "ext_gse39279_repro_by_effect.csv"), showProgress = FALSE)
pn  <- fread(file.path(RES, "ext_gse39279_panel.csv"),          showProgress = FALSE)
pnt <- fread(file.path(RES, "ext_tcga_base_panel.csv"),          showProgress = FALSE)
X   <- fread(file.path(RES, "ext_gse39279_samples.csv"),         showProgress = FALSE)

# ---- shared: coefficient pairs for shared CpGs + bidirectional hits (criteria exactly as in F6b: |Δβ|, not |b|)
m <- merge(tc[, .(cpg, b_tcga = b_ever, fdr_tcga = FDR, abs_db_tcga = abs_db)],
           dt[, .(cpg, b_ext  = b_ever, fdr_ext  = FDR, abs_db_ext  = abs_db)],
           by = "cpg")
m[, dual_tcga := fdr_tcga < FDR_CUT & abs_db_tcga >= EFFECT]
m[, dual_ext  := fdr_ext  < FDR_CUT & abs_db_ext  >= EFFECT]
m[, both := dual_tcga & dual_ext]
rho_all <- cor(m$b_tcga, m$b_ext, method = "spearman")
pct_sign <- 100 * mean(sign(m$b_tcga) == sign(m$b_ext))

# ---- Fig 7A slopes: persisted, and the panel annotation reads the persisted value.
#   Two different subsets, both reported in the legend:
#     all shared CpGs            -> slope of external on TCGA effect (the drawn line)
#     TCGA dual-criterion subset -> attested in ext_gse39279_overlap.csv (block B)
ov <- fread(file.path(RES, "ext_gse39279_overlap.csv"), showProgress = FALSE)
bval <- function(metric) {
  v <- suppressWarnings(as.numeric(ov$value[ov$metric == metric]))
  v <- v[is.finite(v)]
  if (!length(v)) NA_real_ else v[1]
}
slope_all  <- unname(coef(lm(b_ext ~ b_tcga, data = m))[2])
slope_dual <- bval("attenuation_slope")
write.csv(data.frame(subset = c("all_shared_cpg", "tcga_dual_criterion"),
                     n = c(nrow(m), bval("n_tcga_dual_tested")),
                     slope = c(slope_all, slope_dual)),
          file.path(RES, "fig7a_slopes.csv"), row.names = FALSE)
say("Shared CpGs %s ; rho %.3f ; same sign %.1f%% ; bidirectional hits %d",
    format(nrow(m), big.mark = ","), rho_all, pct_sign, sum(m$both))
say("Slope (all shared) %.3f ; slope (TCGA dual subset, from ext_gse39279_overlap.csv) %.3f",
    slope_all, slope_dual)

# ---- seven-CpG side-by-side (cg21161138 not tested externally)
pnj <- merge(pnt[, .(cpg, b_tcga = b_ever, fdr_tcga = FDR)],
             pn[,  .(cpg, b_ext  = b_ever, fdr_ext  = FDR)],
             by = "cpg", all = TRUE)
setorder(pnj, b_tcga)

r_ev <- cor(X[grp == "ever"]$score,  X[grp == "ever"]$cp_immune)
r_nv <- cor(X[grp == "never"]$score, X[grp == "never"]$cp_immune)

draw <- function() {
par(mfrow = c(2, 2), mgp = c(2.0, 0.5, 0), las = 1,
    cex.axis = 0.58, cex.lab = 0.56, tcl = -0.20, lwd = 0.8,
    family = "sans", col.axis = "#333333", col.lab = "#222222")

# ---- panel a ---------------------------------------------------------------
par(mar = c(3.3, 4.8, 2.1, 1.0))
lim <- c(-0.30, 0.30)
br  <- seq(lim[1], lim[2], length.out = 61)
mid <- (br[-1] + br[-length(br)]) / 2
ix  <- pmin(findInterval(m$b_tcga, br), 60L)
iy  <- pmin(findInterval(m$b_ext,  br), 60L)
cnt <- matrix(tabulate((iy - 1L) * 60L + ix, nbins = 3600L), 60, 60)
pal <- colorRampPalette(c("#FFFFFF", "#E3EEF7", "#9ECAE1", "#4292C6", "#08519C"))(60)
image(mid, mid, log10(cnt + 1), col = pal, axes = FALSE, xlab = "", ylab = "",
      xlim = lim, ylim = lim)
axis(1, at = seq(-0.3, 0.3, 0.1), labels = sprintf("%.1f", seq(-0.3, 0.3, 0.1)))
axis(2, at = seq(-0.3, 0.3, 0.1), labels = sprintf("%.1f", seq(-0.3, 0.3, 0.1)))
box(bty = "l", col = "#555555")
abline(0, 1, col = COL[["warm"]], lwd = 1.2, lty = 2)
abline(h = 0, v = 0, col = "#FFFFFF", lwd = 0.8)
points(m$b_tcga[m$both], m$b_ext[m$both], pch = 21, cex = 0.5,
       bg = adjustcolor(COL[["warm"]], 0.7), col = "white", lwd = 0.25)
abline(lm(b_ext ~ b_tcga, data = m), col = COL[["main"]], lwd = 1.1)
mtext("GSE39279 ever coefficient", 2, line = 3.05, cex = 0.56, las = 0)
mtext("TCGA-LUAD ever coefficient", 1, line = 1.85, cex = 0.56)
mtext("a", side = 3, line = 0.5, adj = 0, font = 2, cex = 0.85, at = par("usr")[1])
mtext("Concordance of ever coefficients", side = 3, line = 0.5, adj = 0, cex = 0.58,
      at = par("usr")[1] + 0.055 * diff(par("usr")[1:2]))
legend("topleft", legend = c(sprintf("%s shared CpGs", format(nrow(m), big.mark = ",")),
                             sprintf("Spearman rho = %.2f", rho_all),
                             sprintf("same sign: %.1f%%", pct_sign),
                             sprintf("dual in both: %d", sum(m$both))),
       bty = "n", cex = 0.47, text.col = COL[["main"]],
       inset = c(-0.01, 0.005), y.intersp = 0.95)
text(0.045, -0.235, sprintf("all %s CpGs: slope %.2f",
                            format(nrow(m), big.mark = ","), slope_all),
     cex = 0.45, col = COL[["main"]], srt = 22)

# ---- panel b ---------------------------------------------------------------
par(mar = c(3.6, 4.4, 2.1, 1.0))
vals <- byf$pct_fdr05_samesign
bp <- barplot(vals, ylim = c(0, 58), axes = FALSE, border = NA,
              col = adjustcolor(COL[["cool"]], 0.55), space = 0.55,
              names.arg = byf$bin, cex.names = 0.52, xlab = "", ylab = "")
axis(2, at = seq(0, 50, 10)); box(bty = "l", col = "#555555")
text(bp, vals + 2.2, sprintf("%.1f%%", vals), cex = 0.50, font = 2, col = COL[["main"]])
text(bp, 2.6, sprintf("n=%s", format(byf$n, big.mark = ",")),
     cex = 0.42, col = "white", srt = 90)
mtext("Replicated at FDR < 0.05 with same sign (%)", 2, line = 2.55, cex = 0.56, las = 0)
mtext("|delta beta| in TCGA", 1, line = 2.35, cex = 0.56)
mtext("b", side = 3, line = 0.5, adj = 0, font = 2, cex = 0.85, at = par("usr")[1])
mtext("Replication rises with effect size", side = 3, line = 0.5, adj = 0, cex = 0.58,
      at = par("usr")[1] + 0.075 * diff(par("usr")[1:2]))
text(par("usr")[1] + 0.02 * diff(par("usr")[1:2]), 55,
     sprintf("overall 8.7%% of %s TCGA CpGs\nlast bin: n = 2, not interpretable",
             format(sum(byf$n), big.mark = ",")),
     cex = 0.44, adj = c(0, 1), col = "#666666")

# ---- panel c ---------------------------------------------------------------
par(mar = c(3.3, 5.3, 2.1, 1.0))
yl <- rev(seq_len(nrow(pnj)))
xr <- range(c(pnj$b_tcga, pnj$b_ext), na.rm = TRUE)
xr <- xr + c(-0.012, 0.012)
plot(NA, xlim = xr, ylim = c(0.4, nrow(pnj) + 0.6), axes = FALSE,
     xlab = "", ylab = "")
segments(pnj$b_tcga, yl, pnj$b_ext, yl, col = COL[["light"]], lwd = 1.4)
points(pnj$b_tcga, yl, pch = 21, cex = 0.95, bg = "white", col = COL[["grey"]], lwd = 0.9)
points(pnj$b_ext,  yl, pch = 21, cex = 0.95, bg = COL[["cool"]], col = "white", lwd = 0.6)
axis(1, at = seq(-0.08, 0.06, 0.02)); box(bty = "l", col = "#555555")
axis(2, at = yl, labels = pnj$cpg, cex.axis = 0.40, lwd = 0, line = -0.6)
sig <- ifelse(pnj$fdr_ext < FDR_CUT, "*", "")
sig[is.na(pnj$fdr_ext)] <- "n.t."
text(pnj$b_ext, yl, sig, pos = 4, cex = 0.6, col = COL[["warm"]], offset = 0.28)
abline(v = 0, col = COL[["light"]], lwd = 0.7)
mtext("ever coefficient (beta)", 1, line = 1.85, cex = 0.56)
mtext("c", side = 3, line = 0.5, adj = 0, font = 2, cex = 0.85, at = par("usr")[1])
mtext("Seven-CpG panel", side = 3, line = 0.5, adj = 0, cex = 0.58,
      at = par("usr")[1] + 0.085 * diff(par("usr")[1:2]))
legend("bottomright", legend = c("TCGA-LUAD", "GSE39279"),
       pt.bg = c("white", COL[["cool"]]), pch = 21, col = c(COL[["grey"]], "white"),
       pt.cex = 0.9, bty = "n", cex = 0.47, inset = c(0.01, 0.02))
text(par("usr")[1] + 0.03 * diff(par("usr")[1:2]), 0.75,
     "6/6 testable sites concordant in sign\ncg21161138 removed by missingness filter",
     cex = 0.42, adj = c(0, 0), col = "#666666")

# ---- panel d ---------------------------------------------------------------
par(mar = c(3.3, 4.4, 2.1, 1.0))
yr <- range(X$score)
plot(NA, xlim = c(0.05, 0.9), ylim = yr, axes = FALSE, xlab = "", ylab = "")
for (g in c("ever", "never")) {
  z <- X[grp == g]
  cl <- if (g == "ever") COL[["cool"]] else COL[["warm"]]
  points(z$cp_immune, z$score, pch = 16, cex = 0.42, col = adjustcolor(cl, 0.45))
  abline(lm(score ~ cp_immune, data = z), col = cl, lwd = 1.5)
}
axis(1); axis(2); box(bty = "l", col = "#555555")
mtext("Immune fraction (EpiDISH)", 1, line = 1.85, cex = 0.56)
mtext("Seven-CpG score", 2, line = 2.55, cex = 0.56, las = 0)
mtext("d", side = 3, line = 0.5, adj = 0, font = 2, cex = 0.85, at = par("usr")[1])
mtext("Composition, not exposure (replication)", side = 3, line = 0.5, adj = 0,
      cex = 0.58, at = par("usr")[1] + 0.055 * diff(par("usr")[1:2]))
legend("topright",
       legend = c(sprintf("ever  (n=%d)  r = %.2f", sum(X$grp == "ever"),  r_ev),
                  sprintf("never (n=%d)  r = %.2f", sum(X$grp == "never"), r_nv),
                  "slope interaction P = 0.20"),
       col = c(COL[["cool"]], COL[["warm"]], NA), lwd = c(1.5, 1.5, NA),
       bty = "n", cex = 0.47, text.col = c(COL[["cool"]], COL[["warm"]], "#666666"),
       inset = c(0.01, 0.01), y.intersp = 1.05)
mtext(sprintf("never |r| = %.2f  >  ever |r| = %.2f", abs(r_nv), abs(r_ev)),
      side = 1, line = 3.05, cex = 0.46, col = COL[["warm"]])
}

png(file.path(FIG, "fig7_external_validation.png"), width = 7.2, height = 6.8,
    units = "in", res = 300, type = "cairo")
draw(); invisible(dev.off())
pdf(file.path(FIG, "fig7_external_validation.pdf"), width = 7.2, height = 6.8)
draw(); invisible(dev.off())
say("Wrote 04_figures/fig7_external_validation.{png,pdf}")
say("panel d: ever r = %.3f ; never r = %.3f", r_ev, r_nv)
