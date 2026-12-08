# =============================================================================
# F2_main_effects.R  —  Fig 2  Smoking status: large but low-amplitude signature
# -----------------------------------------------------------------------------
# Four panels:
#   a  Volcano plot (LUAD, n=421): x = signed three-group range, y = -log10(P_status)
#   b  DMP counts in three cohorts (FDR only vs dual criteria), annotated with never n
#   c  Classic smoking-signature loci (7 CpGs, including SNP-filtered ones)
#   d  Top 12 genes
#
# Conventions (figure and main text must agree):
#   delta_beta  = max(mean_never, mean_former, mean_current) - min(...)
#                 -- range of the three-level factor, not an "ever vs never" difference.
#   sign        = sign(mean_never - ever-weighted mean)
#                 -- direction defined as "never-smokers vs weighted mean of smokers".
#   x           = sign * delta_beta
#   Thus "colored <=> FDR<0.05 and |x|>=0.05" holds exactly, matching the vertical threshold lines.
# =============================================================================

suppressWarnings(suppressMessages(source("S00_config.R")))
set.seed(20261124)

RES <- RES_DIR
FIG <- FIG_DIR
say <- function(...) cat(sprintf(...), "\n", sep = "")

# --- 0. Load -----------------------------------------------------------------
luad <- utils::read.csv(file.path(RES, "smoke_assoc_cpg_LUAD.csv"), stringsAsFactors = FALSE)
st   <- utils::read.csv(file.path(RES, "s04b_stratum_summary.csv"), stringsAsFactors = FALSE)
gene <- utils::read.csv(file.path(RES, "annot_top_dmp_genes.csv"),  stringsAsFactors = FALSE)
know <- utils::read.csv(file.path(RES, "annot_known_genes.csv"),    stringsAsFactors = FALSE)
anno <- utils::read.csv(file.path(DATA_DIR, "probe_annotation.csv"), stringsAsFactors = FALSE)
# ★ annot_top_dmp_genes.csv is capped at 500 rows for plotting ★ counting genes
#   from it returns 500 by construction, so the true number of genes carrying at
#   least one DMP must come from the full per-CpG DMP table instead.
dmp_ann <- utils::read.csv(file.path(RES, "s04b_dmp_annotated.csv"), stringsAsFactors = FALSE)
n_gene_dmp <- local({
  g <- dmp_ann$gene
  g <- g[nzchar(g)]
  length(unique(unlist(strsplit(g, ";", fixed = TRUE))))
})

# --- 1. Direction and effect size --------------------------------------------
stL  <- st[st$stratum == "LUAD", ]
nf   <- stL$former; nc <- stL$current
ever <- (nf * luad$mean_former + nc * luad$mean_current) / (nf + nc)
sgn  <- ifelse(luad$mean_never > ever, 1, -1)
x    <- sgn * luad$delta_beta
y    <- -log10(pmax(luad$P_status, 1e-300))

dual  <- !is.na(luad$FDR_status) & luad$FDR_status < FDR_CUT & luad$delta_beta >= EFFECT_SCREEN
hypo  <- dual & sgn > 0
hyper <- dual & sgn < 0
pct_h <- 100 * mean(sgn[dual] > 0)

say("[1] LUAD n = %d; DMPs = %d; hypomethylated %d (%.1f%%); hypermethylated %d",
    stL$n, sum(dual), sum(hypo), pct_h, sum(hyper))
say("    Hypomethylated |dB| median %.3f / max %.3f; hypermethylated median %.3f",
    stats::median(luad$delta_beta[hypo]), max(luad$delta_beta[hypo]),
    stats::median(luad$delta_beta[hyper]))

p_cut <- max(luad$P_status[luad$FDR_status < FDR_CUT], na.rm = TRUE)
say("    FDR=0.05 corresponds to P = %.3e (-log10 = %.2f)", p_cut, -log10(p_cut))

# --- 2. Counts in three cohorts ----------------------------------------------
strat <- data.frame(
  stratum = c("All\n(LUAD+LUSC)", "LUAD", "LUSC"),
  n       = c(st$n[st$stratum == "all"], stL$n, st$n[st$stratum == "LUSC"]),
  never   = c(st$never[st$stratum == "all"], stL$never, st$never[st$stratum == "LUSC"]),
  fdr05   = c(st$FDR_05[st$stratum == "all"], stL$FDR_05, st$FDR_05[st$stratum == "LUSC"]),
  dual    = c(st$FDR_05_eff[st$stratum == "all"], stL$FDR_05_eff, st$FDR_05_eff[st$stratum == "LUSC"]),
  stringsAsFactors = FALSE
)
print(strat, row.names = FALSE)

# --- 3. Classic loci (cg21161138 removed by SNP filtering; recover from annotation) ----
panel <- c("cg05575921", "cg21566642", "cg03636183", "cg21161138",
           "cg09935388", "cg06126421", "cg01940273")
mi <- match(panel, luad$cpg)
ai <- match(panel, anno$cpg)
cl <- data.frame(
  cpg        = panel,
  gene       = anno$gene[ai],
  region     = anno$region_class[ai],
  kept       = anno$keep_main[ai],
  is_snp     = anno$is_snp[ai],
  delta_beta = luad$delta_beta[mi],
  FDR_status = luad$FDR_status[mi],
  stringsAsFactors = FALSE
)
cl$gene[is.na(cl$gene) | cl$gene == ""] <- "--"
cl$call <- ifelse(!is.na(cl$kept) & !cl$kept, "excluded (SNP)",
           ifelse(is.na(cl$FDR_status), "not analysed",
           ifelse(cl$FDR_status < FDR_CUT,
                  ifelse(cl$delta_beta >= EFFECT_SCREEN, "replicated", "FDR only"),
                  "not replicated")))
cat("\n--- Classic loci ---\n")
print(cl[, c("cpg", "gene", "delta_beta", "FDR_status", "call")], row.names = FALSE, digits = 3)

# --- 4. Gene level -----------------------------------------------------------
gtop <- head(gene[order(-gene$n_dmp), ], 12)
nAHRR <- know$n_dmp[know$gene == "AHRR"]
nF2RL <- know$n_dmp[know$gene == "F2RL3"]
cat("\n--- Top 12 genes ---\n"); print(gtop[, c("gene", "n_dmp", "top_region")], row.names = FALSE)
cat(sprintf("Reference: AHRR = %d, F2RL3 = %d\n", nAHRR, nF2RL))

# --- 5. Plotting -------------------------------------------------------------
COL_H <- "#B2182B"
COL_M <- "#2166AC"
COL_G <- "#9E9E9E"

draw <- function(dev) {
  ff <- file.path(FIG, paste0("fig2_main_effects.", dev))
  if (dev == "png") grDevices::png(ff, width = 7.4, height = 7.0, units = "in", res = 300)
  else grDevices::pdf(ff, width = 7.4, height = 7.0)

  graphics::layout(matrix(c(1, 2, 3, 4), 2, 2, byrow = TRUE),
                   widths = c(1.42, 1), heights = c(1.12, 1))
  graphics::par(family = "sans", las = 1, cex.main = 1)

  # ---------------- (a) Volcano plot ----------------
  graphics::par(mar = c(3.9, 4.2, 2.7, 1.0), mgp = c(2.3, 0.55, 0), tcl = -0.25)
  xl <- c(-0.23, 0.23)
  graphics::plot(NA, xlim = xl, ylim = c(0, 10.8), bty = "l",
                 xlab = expression("Signed effect size, " * Delta * beta ~ "(beta units)"),
                 ylab = expression(-log[10] * "(" * italic(P) * ")"),
                 cex.lab = 0.92, cex.axis = 0.82)
  graphics::grid(col = "grey93", lty = 1)
  graphics::abline(v = c(-EFFECT_SCREEN, EFFECT_SCREEN), lty = 3, lwd = 1, col = "grey55")
  graphics::abline(h = -log10(p_cut), lty = 2, lwd = 1.1, col = "grey30")

  # Grey points carry shape only; subsample 45,000 proportionally, else 270k vector points bloat the PDF to 12 MB
  gi <- which(!dual)
  if (length(gi) > 45000) gi <- gi[sort(sample.int(length(gi), 45000))]
  graphics::points(x[gi], y[gi], pch = 16, cex = 0.16, col = COL_G)
  graphics::points(x[dual], y[dual], pch = 16, cex = 0.22,
                   col = ifelse(sgn[dual] > 0, COL_H, COL_M))

  graphics::legend("topleft", bty = "n", cex = 0.62, pch = 16, pt.cex = 0.95,
                   x.intersp = 0.6, y.intersp = 1.05,
                   col = c(COL_H, COL_M, COL_G),
                   legend = c(sprintf("%s DMPs, %.1f%% hypomethylated",
                                      format(sum(dual), big.mark = ","), pct_h),
                              sprintf("%d DMPs, hypermethylated", sum(hyper)),
                              "no call"))
  # Threshold label: dense point cloud, so add a white backing or red points cover it
  lab <- "FDR = 0.05"; lcex <- 0.55
  lw <- graphics::strwidth(lab, cex = lcex); lh <- graphics::strheight(lab, cex = lcex)
  lx <- xl[2] - 0.004; ly <- -log10(p_cut) + lh * 0.55
  graphics::rect(lx - lw * 1.10, ly - lh * 0.62, lx + lw * 0.06, ly + lh * 0.78,
                 col = grDevices::adjustcolor("white", 0.88), border = NA, xpd = NA)
  graphics::text(lx, ly, lab, adj = c(1, 0), cex = lcex, col = "grey25")
  graphics::mtext(sprintf("n = %s CpGs", format(nrow(luad), big.mark = ",")),
                  side = 3, line = 0.45, adj = 0, cex = 0.68, col = "grey30")
  graphics::mtext("a", side = 3, line = 1.75, adj = -0.05, font = 2, cex = 1.15)

  # ---------------- (b) Three cohorts ----------------
  graphics::par(mar = c(3.9, 4.6, 2.7, 0.7), mgp = c(2.9, 0.5, 0), tcl = -0.25)
  graphics::plot(NA, xlim = c(0.45, 3.55), ylim = c(1, 2.4e4), log = "y", bty = "l",
                 xaxt = "n", xlab = "", ylab = "DMPs",
                 cex.lab = 0.92, cex.axis = 0.8)
  graphics::grid(nx = NA, ny = NULL, col = "grey93", lty = 1)
  graphics::rect(1:3 - 0.26, 1, 1:3 + 0.26, strat$fdr05, col = "grey80", border = NA)
  graphics::rect(1:3 - 0.16, 1, 1:3 + 0.16, pmax(strat$dual, 1), col = COL_H, border = NA)
  # Grey numbers above grey bars (taller); red numbers atop red bars (inside grey) — vertically offset to avoid collision
  graphics::text(1:3, strat$fdr05, format(strat$fdr05, big.mark = ","),
                 pos = 3, cex = 0.56, col = "grey35", offset = 0.28, xpd = NA)
  graphics::text(1:3, strat$dual / 3.2, format(strat$dual, big.mark = ","),
                 cex = 0.54, col = "white", font = 2)
  graphics::axis(1, at = 1:3, labels = strat$stratum, cex.axis = 0.64, tick = FALSE,
                 padj = 0.9, line = 0)
  graphics::mtext(sprintf("never = %d / %d / %d", strat$never[1], strat$never[2], strat$never[3]),
                  side = 1, line = 2.7, cex = 0.58, col = "grey35")
  graphics::mtext("n = 769 / 421 / 348", side = 1, line = 3.6, cex = 0.58, col = "grey35")
  graphics::legend("topright", bty = "n", cex = 0.56, fill = c("grey80", COL_H),
                   border = NA, x.intersp = 0.6, y.intersp = 1.0,
                   legend = c("FDR < 0.05", "+ |dB| >= 0.05"))
  graphics::mtext("b", side = 3, line = 1.75, adj = -0.05, font = 2, cex = 1.15)

  # ---------------- (c) Classic-locus table ----------------
  graphics::par(mar = c(2.5, 4.2, 3.0, 1.0))
  graphics::plot(NA, xlim = c(0, 10), ylim = c(0.2, nrow(cl) + 1.5), bty = "n",
                 axes = FALSE, xlab = "", ylab = "")
  xs <- c(0.10, 3.10, 5.30, 6.85, 8.05)
  graphics::text(xs, nrow(cl) + 1.10, c("CpG", "gene", "dB", "FDR", "call"),
                 adj = 0, cex = 0.64, font = 2, col = "grey25")
  graphics::segments(0.05, nrow(cl) + 0.88, 9.95, nrow(cl) + 0.88, col = "grey60", lwd = 0.8)
  for (i in seq_len(nrow(cl))) {
    yy <- nrow(cl) - i + 1
    if (i %% 2 == 0)
      graphics::rect(0.02, yy - 0.42, 9.95, yy + 0.42, col = "grey96", border = NA)
    cc <- switch(cl$call[i], "replicated" = COL_H, "FDR only" = "#E08214",
                 "excluded (SNP)" = "grey55", "grey35")
    graphics::text(xs[1], yy, cl$cpg[i], adj = 0, cex = 0.62, family = "mono")
    graphics::text(xs[2], yy, cl$gene[i], adj = 0, cex = 0.62,
                   font = ifelse(cl$gene[i] == "--", 1, 3))
    graphics::text(xs[3], yy, ifelse(is.na(cl$delta_beta[i]), "--",
                                     sprintf("%.3f", cl$delta_beta[i])),
                   adj = 0, cex = 0.62, family = "mono")
    graphics::text(xs[4], yy, ifelse(is.na(cl$FDR_status[i]), "--",
                                     sprintf("%.3f", cl$FDR_status[i])),
                   adj = 0, cex = 0.62, family = "mono")
    graphics::text(xs[5], yy, cl$call[i], adj = 0, cex = 0.58, col = cc)
  }
  graphics::mtext("Classical smoking markers", side = 3, line = 1.05, adj = 0,
                  font = 2, cex = 0.84)
  graphics::mtext(sprintf("2 of 7 reach FDR < 0.05 and |dB| >= %.2f", EFFECT_SCREEN),
                  side = 1, line = 1.35, adj = 0, cex = 0.58, col = "grey35")
  graphics::mtext("c", side = 3, line = 2.0, adj = -0.05, font = 2, cex = 1.15)

  # ---------------- (d) Top genes ----------------
  graphics::par(mar = c(4.0, 5.0, 3.0, 1.0), mgp = c(2.2, 0.5, 0), tcl = -0.25)
  g <- gtop[order(gtop$n_dmp), ]
  graphics::plot(NA, xlim = c(0, max(g$n_dmp) * 1.28), ylim = c(0.4, nrow(g) + 0.9),
                 bty = "l", axes = FALSE, xlab = "DMPs per gene", ylab = "",
                 cex.lab = 0.9, cex.axis = 0.76)
  graphics::axis(1, cex.axis = 0.76)
  graphics::axis(2, at = seq_len(nrow(g)), labels = g$gene, cex.axis = 0.62,
                 tick = FALSE, line = -0.4, las = 1)
  graphics::grid(nx = NULL, ny = NA, col = "grey93", lty = 1)
  graphics::rect(0, seq_len(nrow(g)) - 0.33, g$n_dmp, seq_len(nrow(g)) + 0.33,
                 col = adjustcolor(COL_H, 0.72), border = NA)
  graphics::text(g$n_dmp, seq_len(nrow(g)), g$n_dmp, pos = 4, cex = 0.56,
                 col = "grey25", offset = 0.35, xpd = NA)
  graphics::mtext("Top genes by DMP count", side = 3, line = 1.05, adj = 0,
                  font = 2, cex = 0.84)
  graphics::mtext(sprintf("reference genes: AHRR %d DMPs, F2RL3 %d DMPs", nAHRR, nF2RL),
                  side = 1, line = 3.1, adj = 0, cex = 0.58, col = "grey35")
  graphics::mtext("d", side = 3, line = 2.0, adj = -0.05, font = 2, cex = 1.15)

  grDevices::dev.off()
}

for (dv in c("png", "pdf")) draw(dv)

# --- 6. Summary table --------------------------------------------------------
out <- data.frame(
  item = c("LUAD n", "CpG tested", "DMP dual criteria", "DMP FDR only",
           "hypomethylated n", "hypomethylated pct", "hypermethylated n",
           "delta_beta median", "delta_beta max", "genes with >=1 DMP",
           "P cut at FDR 0.05"),
  value = c(stL$n, nrow(luad), sum(dual), sum(luad$FDR_status < FDR_CUT, na.rm = TRUE),
            sum(hypo), round(pct_h, 2), sum(hyper),
            round(stats::median(luad$delta_beta[dual]), 4), round(max(luad$delta_beta[dual]), 4),
            n_gene_dmp, signif(p_cut, 4))
)
utils::write.csv(out,    file.path(RES, "fig2_summary.csv"),     row.names = FALSE)
utils::write.csv(cl,     file.path(RES, "fig2_classic_cpg.csv"), row.names = FALSE)
utils::write.csv(strat,  file.path(RES, "fig2_strata.csv"),      row.names = FALSE)
cat("\n[Done] fig2_main_effects.png / .pdf + fig2_summary.csv / fig2_classic_cpg.csv\n")
