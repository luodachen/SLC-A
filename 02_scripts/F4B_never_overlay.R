# =============================================================================
# F4B_never_overlay.R  ·  Fig 4B: two-colour overlay of never and ever
#
# Purpose: to show that the association between the 7-CpG score and cell composition is also present (even stronger) in the "zero-exposure" group,
#       indicating that the score measures cell composition, not tobacco exposure.
#
# ⚠ Difference from _diag_compartment.R (this correction must be retained):
#   The original script applied scale() **separately** to the ever and never groups, forcing both means to 0 and sd to 1.
#   Overlaying two separately standardised regression lines would "necessarily coincide" visually, creating circular reasoning.
#   The correlation coefficient r is invariant to linear transformations, so r itself is unaffected;
#   but intercepts and scatter positions are not comparable. This script uses the **raw mean(-M)** scale (no standardisation),
#   so both groups lie on the same physical coordinates and the overlay is valid.
#
# Output: 04_figures/fig4b_never_overlay.{png,pdf}
#       03_results/fig4b_overlay_stats.csv
# =============================================================================

suppressWarnings(suppressMessages({
  ROOT <- normalizePath(if (file.exists("01_data/processed/beta_clean.rds")) "." else "..")
  RES  <- file.path(ROOT, "03_results")
  FIG  <- file.path(ROOT, "04_figures")
  PROC <- file.path(ROOT, "01_data", "processed")
}))
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(...) cat(sprintf(...), "\n", sep = "")

PAN <- c("cg05575921", "cg03636183", "cg21161138", "cg21566642",
         "cg09935388", "cg06126421", "cg01940273")

log_msg("[1/3] Reading data")
beta <- readRDS(file.path(PROC, "beta_clean.rds"))
cl   <- readRDS(file.path(PROC, "clinical_clean.rds"))

pan <- PAN[PAN %in% rownames(beta)]
miss <- setdiff(PAN, pan)
log_msg("      panel CpGs matched %d/%d; missing CpGs: %s",
        length(pan), length(PAN),
        if (length(miss)) paste(miss, collapse = ", ") else "none")
stopifnot(length(pan) >= 5)

# ---- Common scoring function: mean(-M), with no standardisation -------------------------------
score_of <- function(ids) {
  M <- beta[pan, ids, drop = FALSE]
  keep <- colSums(is.na(M)) <= 1
  M <- M[, keep, drop = FALSE]; ids <- ids[keep]
  for (i in seq_len(nrow(M))) {
    v <- M[i, ]; v[is.na(v)] <- mean(v, na.rm = TRUE); M[i, ] <- v
  }
  data.frame(sample_id = ids,
             score = colMeans(-M),          # raw scale
             n_cpg_used = nrow(M),
             stringsAsFactors = FALSE)
}

log_msg("[2/3] Scoring both groups (same scale)")
sel_e <- cl$histology == "LUAD" & cl$smoke_status %in% c("former", "current") &
         !is.na(cl$pack_year) & cl$sample_id %in% colnames(beta)
sel_n <- cl$histology == "LUAD" & cl$smoke_status == "never" &
         cl$sample_id %in% colnames(beta)

se_ <- score_of(cl$sample_id[which(sel_e)]); se_$group <- "ever"
sn_ <- score_of(cl$sample_id[which(sel_n)]); sn_$group <- "never"

mk <- function(s, nm) {
  d <- cl[match(s$sample_id, cl$sample_id),
          c("cp_epi", "cp_immune", "cp_fibro", "pack_year", "age", "sex", "stage")]
  d <- cbind(s, d)
  d$group <- factor(nm, levels = c("Ever", "Never"))
  for (v in c("cp_epi", "cp_immune", "cp_fibro", "pack_year"))
    d[[v]] <- as.numeric(d[[v]])
  d
}
d <- rbind(mk(se_, "Ever"), mk(sn_, "Never"))
log_msg("      ever %d | never %d | score range %.2f ~ %.2f",
        sum(d$group == "Ever"), sum(d$group == "Never"),
        min(d$score), max(d$score))

# ---- Statistics: r and slope per group, and slope difference (interaction test) ---------------------------
stat1 <- function(dd, y) {
  ok <- !is.na(dd$score) & !is.na(dd[[y]])
  x <- dd$score[ok]; z <- dd[[y]][ok]
  ct <- suppressWarnings(cor.test(x, z))
  m  <- lm(z ~ x)
  ci <- suppressWarnings(confint(m, "x"))
  data.frame(n = sum(ok), r = unname(ct$estimate), P = ct$p.value,
             slope = unname(coef(m)[2]),
             lo = ci[1], hi = ci[2], stringsAsFactors = FALSE)
}

rows <- list()
for (y in c("cp_immune", "cp_epi", "cp_fibro")) {
  for (g in levels(d$group)) {
    s <- stat1(d[d$group == g, ], y)
    s$response <- y; s$group <- g; rows[[length(rows) + 1]] <- s
  }
  # Slope difference: response ~ score * group
  dd <- d[!is.na(d[[y]]) & !is.na(d$score), ]
  a  <- anova(lm(as.formula(paste0(y, " ~ score * group")), data = dd))
  rows[[length(rows) + 1]] <- data.frame(
    n = nrow(dd), r = NA_real_, P = a$`Pr(>F)`[3], slope = NA_real_,
    lo = NA_real_, hi = NA_real_, response = y, group = "interaction_P",
    stringsAsFactors = FALSE)
}
st <- do.call(rbind, rows)
utils::write.csv(st, file.path(RES, "fig4b_overlay_stats.csv"), row.names = FALSE)

cat("\n--- Fig 4B statistics (common scale) ---\n")
print(st[, c("response", "group", "n", "r", "P", "slope")], row.names = FALSE,
      digits = 3)

# ---- Plotting -----------------------------------------------------------------
COL <- c(Ever = "#2C5F8D", Never = "#B5442C")
pch <- c(Ever = 16, Never = 17)

draw <- function(y, ylab, letter) {
  ok <- !is.na(d[[y]]) & !is.na(d$score)
  dd <- d[ok, ]
  plot(dd$score, dd[[y]], type = "n",
       xlab = "7-CpG score  (mean \u2212M)",
       ylab = ylab, las = 1, bty = "l",
       cex.axis = 0.9, cex.lab = 0.95, mgp = c(2.3, 0.5, 0))
  grid(col = "grey92", lty = 1)
  for (g in levels(dd$group)) {
    sub <- dd[dd$group == g, ]
    points(sub$score, sub[[y]], pch = pch[g], col = adjustcolor(COL[g], 0.45),
           cex = 0.58)
    tmp <- data.frame(y = sub[[y]], x = sub$score)
    m <- lm(y ~ x, data = tmp)
    xs <- seq(min(sub$score), max(sub$score), length.out = 100)
    pr <- predict(m, newdata = data.frame(x = xs), interval = "confidence")
    polygon(c(xs, rev(xs)), c(pr[, "lwr"], rev(pr[, "upr"])),
            col = adjustcolor(COL[g], 0.12), border = NA)
    lines(xs, pr[, "fit"], col = COL[g], lwd = 2.2)
  }
  sub <- subset(st, response == y & group != "interaction_P")
  it  <- subset(st, response == y & group == "interaction_P")
  fp  <- function(p) if (p < 1e-3) "P < 0.001" else sprintf("P = %.2f", p)
  legend("topright", bty = "o", bg = adjustcolor("white", 0.85), box.col = NA,
         cex = 0.76, seg.len = 1.5, y.intersp = 1.05,
         legend = c(sprintf("%s (n=%d)  r = %+.2f, %s",
                            sub$group, sub$n, sub$r, sapply(sub$P, fp)),
                    sprintf("slope difference  %s", fp(it$P))),
         col = c(COL[as.character(sub$group)], "grey45"),
         lwd = c(2.2, 2.2, NA), lty = c(1, 1, NA), pch = c(NA, NA, NA))
  mtext(letter, side = 3, line = 0.4, adj = 0, font = 2, cex = 1.15)
}

for (dev in c("png", "pdf")) {
  f <- file.path(FIG, paste0("fig4b_never_overlay.", dev))
  if (dev == "png") png(f, width = 7.1, height = 3.3, units = "in", res = 300)
  else pdf(f, width = 7.1, height = 3.3)
  par(mfrow = c(1, 2), mar = c(3.6, 3.9, 2.0, 0.7), oma = c(0, 0, 0, 0),
      family = "sans", cex.main = 1)
  draw("cp_immune", "Immune fraction", "a")
  draw("cp_epi",    "Epithelial fraction", "b")
  dev.off()
}

log_msg("[3/3] Done: %s", file.path(FIG, "fig4b_never_overlay.png"))

# ---- Robustness: if full-sample z-standardisation is used instead, r should be unchanged (verifying the correction has no side effects) ----------
z <- (d$score - mean(d$score, na.rm = TRUE)) / sd(d$score, na.rm = TRUE)
chk <- sapply(levels(d$group), function(g) {
  i <- d$group == g & !is.na(d$cp_immune)
  c(raw = cor(d$score[i], d$cp_immune[i], use = "complete.obs"),
    z   = cor(z[i],        d$cp_immune[i], use = "complete.obs"))
})
cat("\n--- Scale-invariance check (r for raw and z should be identical) ---\n")
print(round(t(chk), 4))

# ---- Sensitivity (T1): multiple panel-composition variants ----------------------------------------
# The panel has two **distinct** problems, each with its own variant; reporting only one "6-CpG" result
# would conflate the two and make it unclear which one the conclusion depends on:
#   ① cg21161138 (AHRR) contains a SNP and was removed by QC in the DMP analysis; the score uses the unfiltered matrix,
#      so all 7 CpGs are present; we must test whether the conclusion depends on this probe;
#   ② cg01940273 and cg21566642 belong to the same CpG island at 2q37.1 and are not two independent pieces of evidence;
#      equal weighting gives that region a 2/7 weight, so we must test whether the conclusion changes after deduplication.
cat("\n--- Sensitivity (T1): panel composition ---\n")

# First quantify the redundancy of the two 2q37.1 probes (cross-sample correlation; higher means they measure the same thing)
if (all(c("cg01940273", "cg21566642") %in% rownames(beta))) {
  v1 <- as.numeric(beta["cg01940273", ]); v2 <- as.numeric(beta["cg21566642", ])
  rr <- suppressWarnings(cor(v1, v2, use = "complete.obs"))
  cat(sprintf("     2q37.1 two-probe cross-sample r = %+.3f (%d samples, including adjacent normal)\n", rr, ncol(beta)))
}

score_ids <- function(ids, sample_ids) {
  M <- beta[ids, sample_ids, drop = FALSE]
  k <- colSums(is.na(M)) <= 1
  M <- M[, k, drop = FALSE]; keep_id <- sample_ids[k]
  for (i in seq_len(nrow(M))) {
    v <- M[i, ]; v[is.na(v)] <- mean(v, na.rm = TRUE); M[i, ] <- v
  }
  setNames(colMeans(-M), keep_id)
}

VARIANTS <- list(
  "P7 (primary)"     = pan,
  "P6 no-AHRR"       = setdiff(pan, "cg21161138"),
  "P6 no-2q37.1-dup" = setdiff(pan, "cg01940273"),
  "P5 drop both"     = setdiff(pan, c("cg21161138", "cg01940273"))
)

out_p <- do.call(rbind, lapply(names(VARIANTS), function(vn) {
  ids <- VARIANTS[[vn]]
  se  <- score_ids(ids, cl$sample_id[which(sel_e)])
  sn  <- score_ids(ids, cl$sample_id[which(sel_n)])
  sc  <- c(se, sn); gp <- c(rep("Ever", length(se)), rep("Never", length(sn)))
  ii  <- match(names(sc), cl$sample_id)
  dd  <- data.frame(score = as.numeric(sc), group = gp,
                    cp_immune = cl$cp_immune[ii], cp_epi = cl$cp_epi[ii])
  do.call(rbind, lapply(c("cp_immune", "cp_epi"), function(y) {
    do.call(rbind, lapply(c("Ever", "Never"), function(g) {
      z  <- dd[dd$group == g & !is.na(dd[[y]]), ]
      ct <- cor.test(z$score, z[[y]])
      data.frame(panel = vn, n_cpg = length(ids), response = y, group = g,
                 n = nrow(z), r = unname(ct$estimate), P = ct$p.value,
                 stringsAsFactors = FALSE)
    }))
  }))
}))
print(out_p, row.names = FALSE, digits = 3)

# Conclusion stability: whether "Never\'s |r| is not weaker than Ever\'s" holds for immune/epi in every variant
stab <- do.call(rbind, lapply(split(out_p, out_p$panel), function(s) {
  w <- reshape(s[, c("response", "group", "r")], idvar = "response",
               timevar = "group", direction = "wide")
  data.frame(panel = s$panel[1],
             immune_never_ge_ever = abs(w$r.Never[1]) >= abs(w$r.Ever[1]),
             epi_never_ge_ever    = abs(w$r.Never[2]) >= abs(w$r.Ever[2]))
}))
cat("\n--- Conclusion stability (whether Never\'s |r| >= Ever holds in all variants) ---\n")
print(stab, row.names = FALSE)
stopifnot(all(stab$immune_never_ge_ever))

utils::write.csv(out_p, file.path(RES, "fig4b_sens_panels.csv"), row.names = FALSE)
cat("\nWritten: 03_results/fig4b_sens_panels.csv\n")
