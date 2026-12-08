# =============================================================================
# F_extra_missing_panels.R — the two single-panel figures that have their own script
#
# Fig 4C  Forest plot: per-10-pack-year change in each deconvolved cell fraction
#         (dose model within ever-smokers)
# Fig 5B  Attenuation ratio of the seven-CpG score: adjacent vs tumour, before and
#         after the panel-level purity sensitivity
#
# Output (300 dpi TIFF + PNG preview):
#   04_figures/fig4c_fraction_forest.tiff / .png
#   04_figures/fig5b_attenuation_ratio.tiff / .png
#
# Called by run_all.sh. It reads the outputs of S04c and S04d, so it can also be run
# on its own once that part of the pipeline has completed:
#   Rscript 02_scripts/F_extra_missing_panels.R
# =============================================================================

suppressWarnings(suppressMessages({
  ROOT <- normalizePath(if (file.exists("01_data/processed/clinical_clean.rds")) "." else "..")
  RES  <- file.path(ROOT, "03_results")
  FIG  <- file.path(ROOT, "04_figures")
}))
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

# Open device, draw, close — one file at a time so par() stays local to the device.
save_panel <- function(name, draw, w, h) {
  for (dev in c("tiff", "png")) {
    f <- file.path(FIG, paste0(name, ".", if (dev == "tiff") "tiff" else "png"))
    if (dev == "tiff") {
      grDevices::tiff(f, width = w, height = h, units = "in", res = 300,
                      compression = "lzw")
    } else {
      grDevices::png(f, width = w, height = h, units = "in", res = 300)
    }
    op <- par(mar = draw$mar, las = 1, mgp = c(2.4, 0.55, 0), cex = 1)
    draw$fun()
    par(op)
    grDevices::dev.off()
  }
}

# -----------------------------------------------------------------------------
# Fig 4C — forest plot of pack-year effects on ten deconvolved fractions
# Source: 03_results/immune_dose_summary.csv  (from _diag_immune_dose.R)
# Columns: response, beta, se, P, FDR, model == "dose"
# -----------------------------------------------------------------------------
fp <- file.path(RES, "immune_dose_summary.csv")
stopifnot(file.exists(fp))
s <- read.csv(fp, stringsAsFactors = FALSE)
d <- s[s$model == "dose", ]
stopifnot(nrow(d) >= 5)

lab <- c(
  cp_epi = "Epithelial", cp_fibro = "Fibroblast", cp_immune = "Immune (total)",
  cp_cd8t = "CD8 T", cp_cd4t = "CD4 T", cp_b_lymph = "B lymphocyte",
  cp_nk = "NK", cp_mono = "Monocyte", cp_neutro = "Neutrophil",
  cp_eosino = "Eosinophil"
)
ord <- intersect(names(lab), d$response)
d <- d[match(ord, d$response), ]
d$name <- ifelse(d$response %in% names(lab), lab[d$response], d$response)
d$est <- d$beta * 10
d$lo  <- (d$beta - 1.96 * d$se) * 10
d$hi  <- (d$beta + 1.96 * d$se) * 10
d$sig <- d$FDR < 0.05

draw4c <- list(mar = c(4.6, 6.0, 1.2, 1.2), fun = function() {
  plot(NA, xlim = range(c(d$lo, d$hi), na.rm = TRUE) * 1.15,
       ylim = c(0.5, nrow(d) + 0.5), bty = "l",
       xlab = "Change in cell fraction per 10 pack-years (95% CI)",
       ylab = "", yaxt = "n")
  axis(2, at = seq_len(nrow(d)), labels = d$name, las = 2, cex.axis = 0.78)
  abline(v = 0, lty = 2, col = "grey45")
  seg.col <- ifelse(d$sig, "#B2182B", "#4D4D4D")
  segments(d$lo, seq_len(nrow(d)), d$hi, seq_len(nrow(d)), col = seg.col, lwd = 1.6)
  points(d$est, seq_len(nrow(d)), pch = ifelse(d$sig, 19, 1), col = seg.col, cex = 1.15)
  legend("topright", bty = "n", cex = 0.72,
         legend = c("FDR < 0.05", "FDR >= 0.05"),
         col = c("#B2182B", "#4D4D4D"), pch = c(19, 1), lty = 1)
  mtext(sprintf("n = %d ever-smokers; none passes BH FDR < 0.05", d$n[1]),
        side = 1, line = 3.4, cex = 0.75, col = "grey35")
})
save_panel("fig4c_fraction_forest", draw4c, 7.2, 4.2)

# -----------------------------------------------------------------------------
# Fig 5B — attenuation ratio bar chart
# Source: 03_results/panel_purity_sensitivity.csv  (from S04d_panel_purity_sensitivity.R)
#   attenuation_ratio_primary     adjacent / tumour, no adjustment      (= 4.912, S04c L4b)
#   attenuation_ratio_composition adjacent / tumour, both sides adjusted for the
#                                 epithelial and immune fractions
#   attenuation_ratio_purity      kept in the CSV but NOT plotted: ABSOLUTE purity
#                                 exists for 81 of 605 tumours (all LUAD) and only
#                                 10 of the 54 matched pairs, so the ratio within that
#                                 subset (1.27) is not comparable with the primary.
# -----------------------------------------------------------------------------
sp <- file.path(RES, "s04c_summary.csv")
stopifnot(file.exists(sp))
sm <- read.csv(sp, stringsAsFactors = FALSE)
rat <- suppressWarnings(as.numeric(sm$value[sm$item == "L4b_panel_attenuation_ratio"]))
rat <- rat[is.finite(rat)]
primary <- if (length(rat)) rat[1] else NA_real_

pp <- file.path(RES, "panel_purity_sensitivity.csv")
stopifnot(file.exists(pp))
pm <- read.csv(pp, stringsAsFactors = FALSE)
pval <- function(k) {
  v <- suppressWarnings(as.numeric(pm$value[pm$item == k]))
  v <- v[is.finite(v)]
  if (!length(v)) NA_real_ else v[1]
}
# The two scripts must agree on the primary ratio before the sensitivity is drawn
stopifnot(isTRUE(all.equal(pval("attenuation_ratio_primary"), primary, tolerance = 1e-6)))
sens <- pval("attenuation_ratio_composition")
stopifnot(is.finite(sens))

draw5b <- list(mar = c(5.0, 4.8, 2.2, 0.8), fun = function() {
  op <- par(cex.axis = 0.80, cex.lab = 0.88)
  on.exit(par(op), add = TRUE)
  vals <- c(primary, sens)
  bp <- barplot(vals, ylim = c(0, max(vals) * 1.30), bty = "l",
                col = c("#2C5F8D", "grey78"), border = NA,
                ylab = "Attenuation ratio (adjacent / tumour)",
                names.arg = c("Primary\n(no adjustment)", "Composition-adjusted\n(both tissues)"),
                cex.names = 0.86, density = c(NA, 25), angle = 45)
  text(bp, vals + max(vals) * 0.04, sprintf("%.2fx", vals), cex = 0.92, font = 2)
  mtext("Seven-CpG score; ratio > 1 means a stronger dose signal in adjacent tissue",
        side = 1, line = 3.7, cex = 0.72, col = "grey35")
  mtext("Adjustment for epithelial and immune fraction leaves the gap unchanged",
        side = 3, line = 0.4, cex = 0.72, col = "grey35")
})
save_panel("fig5b_attenuation_ratio", draw5b, 5.8, 3.8)

say("Written: fig4c_fraction_forest.tiff/.png; fig5b_attenuation_ratio.tiff/.png")
