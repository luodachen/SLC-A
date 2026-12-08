# =============================================================================
# F6d_validation_figure.R  —  Robustness validation figure (three panels)
# -----------------------------------------------------------------------------
# a  Leave-one-centre-out: full-sample coefficients vs coefficients after removing each centre (14 groups)
# b  50 repeated split-halves: distribution of the between-half coefficient correlation r
# c  Why "discovery-style" split-half is unusable: the never−ever immune-fraction difference reverses between halves A and B
#
# Output: 04_figures/figS1_stability.{png,pdf}
# Note: on 2026-11-24 this was demoted from main-text Figure 6 to Supplementary Figure S1 (the blood control was promoted to Figure 6)
# =============================================================================

suppressWarnings(suppressMessages({ library(data.table) }))

ROOT <- normalizePath(if (file.exists("01_data/processed/beta_clean.rds")) "." else "..")
RES  <- file.path(ROOT, "03_results")
FIG  <- file.path(ROOT, "04_figures")
say  <- function(...) cat(sprintf(...), "\n", sep = "")

COL <- c(main = "#2C3E50", warm = "#A63603", cool = "#2166AC", grey = "#8C8C8C")

loco  <- fread(file.path(RES, "ext_loco.csv"))
lpts  <- fread(file.path(RES, "ext_loco_points.csv"))
rep50 <- fread(file.path(RES, "ext_splithalf_repeats.csv"))
sh    <- fread(file.path(RES, "ext_splithalf.csv"))

# ---- panel c needs recomputation: never / ever immune fractions in halves A/B
cl <- readRDS(file.path(ROOT, "01_data/processed/clinical_clean.rds"))
for (v in c("age", "cp_epi", "cp_fibro", "cp_immune"))
  cl[[v]] <- suppressWarnings(as.numeric(cl[[v]]))
need <- c("age", "sex", "stage", "histology", "cp_epi", "cp_immune", "tss")
base <- cl[cl$smoke_status %in% c("never", "former", "current") &
             stats::complete.cases(cl[, need]), ]
X <- as.data.table(base[base$histology == "LUAD", ])
X[, ever := as.integer(smoke_status != "never")]
tb <- table(X$tss); big <- names(tb)[tb >= 10]
X[, tssf := factor(ifelse(tss %in% big, tss, "other"))]
set.seed(20261124L)
X[, stratum := paste(tssf, ever, sep = "_")]
X[, fold := { idx <- seq_len(.N); rep(c("A", "B"), length.out = .N)[sample(idx)] },
  by = stratum]
comp <- X[, .(never_imm = mean(cp_immune[ever == 0]),
              ever_imm  = mean(cp_immune[ever == 1]),
              never_epi = mean(cp_epi[ever == 0]),
              ever_epi  = mean(cp_epi[ever == 1])), by = fold]
comp[, diff_imm := ever_imm - never_imm]
print(comp)

# ---------------------------------------------------------------------------
draw <- function() {
par(mfrow = c(3, 1), mgp = c(2.05, 0.55, 0), las = 1,
    cex.axis = 0.60, cex.lab = 0.56, tcl = -0.22, lwd = 0.8,
    family = "sans", col.axis = "#333333", col.lab = "#222222")

# ---- panel a
par(mar = c(3.2, 4.6, 2.0, 1.6))
set.seed(7)
sub <- lpts[, .SD[sample(.N, min(2500, .N))], by = centre]
lim <- range(c(sub$b_main, sub$b_out))
plot(sub$b_main, sub$b_out, pch = 16, cex = 0.22,
     col = adjustcolor(COL[["cool"]], 0.10),
     xlim = lim, ylim = lim, xlab = "", ylab = "", axes = FALSE)
axis(1); axis(2); box(bty = "l", col = "#555555")
abline(0, 1, col = COL[["warm"]], lwd = 1.3, lty = 2)
abline(h = 0, v = 0, col = "#DCDCDC", lwd = 0.7)
mtext("Full-sample coefficient", 1, line = 1.85, cex = 0.56)
mtext("Coefficient after removal", 2, line = 2.7, cex = 0.56, las = 0)
mtext("a", side = 3, line = 0.5, adj = 0, font = 2, cex = 0.85, at = par("usr")[1])
mtext("Leave-one-centre-out", side = 3, line = 0.5, adj = 0, cex = 0.58,
      at = par("usr")[1] + 0.11 * diff(par("usr")[1:2]))
legend("topleft", legend = c(sprintf("%d centre groups, %s CpGs", nrow(loco),
                                    format(unique(loco$n_cpg), big.mark = ",")),
                             "sign preserved in 100%",
                             sprintf("r = %.3f-%.3f", min(loco$r_beta), max(loco$r_beta))),
       bty = "n", cex = 0.47, text.col = COL[["main"]], inset = c(-0.02, 0.01))

# ---- panel b
par(mar = c(3.2, 4.6, 2.0, 1.6))
h <- hist(rep50$r_beta, breaks = seq(0.66, 0.88, by = 0.02), plot = FALSE)
plot(h, freq = TRUE, col = adjustcolor(COL[["cool"]], 0.35), border = "white",
     xlab = "", ylab = "", axes = FALSE, main = "")
axis(1); axis(2); box(bty = "l", col = "#555555")
abline(v = median(rep50$r_beta), col = COL[["warm"]], lwd = 1.4)
mtext("Correlation between halves (r)", 1, line = 1.85, cex = 0.56)
mtext("Number of splits", 2, line = 2.7, cex = 0.56, las = 0)
mtext("b", side = 3, line = 0.5, adj = 0, font = 2, cex = 0.85, at = par("usr")[1])
mtext("Repeated split-half", side = 3, line = 0.5, adj = 0, cex = 0.58,
      at = par("usr")[1] + 0.13 * diff(par("usr")[1:2]))
text(par("usr")[1] + 0.03 * diff(par("usr")[1:2]), max(h$counts) * 0.90,
     sprintf("median r = %.2f\nsign kept %.1f%%",
             median(rep50$r_beta), median(rep50$pct_same_sign)),
     cex = 0.47, adj = c(0, 1), col = COL[["main"]])

# ---- panel c
par(mar = c(3.2, 4.6, 2.0, 1.6))
bp <- barplot(matrix(c(comp$never_imm, comp$ever_imm), nrow = 2, byrow = TRUE),
              beside = TRUE, ylim = c(0, 0.60), axes = FALSE,
              col = c(COL[["grey"]], COL[["cool"]]), border = NA,
              names.arg = c("half A", "half B"), cex.names = 0.60,
              xlab = "", ylab = "", space = c(0.4, 1.1))
axis(2, at = seq(0, 0.5, 0.1)); box(bty = "l", col = "#555555")
mtext("Immune fraction", 2, line = 2.7, cex = 0.56, las = 0)
mtext("c", side = 3, line = 0.5, adj = 0, font = 2, cex = 0.85, at = par("usr")[1])
mtext("Why one split fails", side = 3, line = 0.5, adj = 0, cex = 0.58,
      at = par("usr")[1] + 0.14 * diff(par("usr")[1:2]))
for (i in seq_along(bp[1, ])) {
  d <- comp$diff_imm[i]
  text(mean(bp[, i]), 0.555, sprintf("%+.3f", d), cex = 0.55, font = 2,
       col = ifelse(d > 0, COL[["cool"]], COL[["warm"]]))
  text(mean(bp[, i]), 0.50, "ever - never", cex = 0.40, col = "#777777")
}
legend("topright", legend = c("never", "ever"),
       fill = c(COL[["grey"]], COL[["cool"]]), border = NA, bty = "n",
       cex = 0.47, inset = c(0.01, 0.0), y.intersp = 0.9)

}

png(file.path(FIG, "figS1_stability.png"), width = 6.6, height = 7.4,
    units = "in", res = 300, type = "cairo")
draw(); invisible(dev.off())
pdf(file.path(FIG, "figS1_stability.pdf"), width = 6.6, height = 7.4)
draw(); invisible(dev.off())
say("Wrote 04_figures/figS1_stability.{png,pdf}")
say("panel c composition difference: A %+.3f ; B %+.3f", comp$diff_imm[comp$fold == "A"],
    comp$diff_imm[comp$fold == "B"])
