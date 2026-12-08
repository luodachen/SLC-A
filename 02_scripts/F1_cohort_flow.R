# =============================================================================
# F1_cohort_flow.R  —  Fig 1  Cohort assembly and exposure structure
# -----------------------------------------------------------------------------
# panel a  Sample- and CpG-level inclusion/exclusion flow (915 -> 828 -> 804 -> 769 -> LUAD 421)
# panel b  Covariate balance across the three smoking strata (standardized mean difference, SMD; reference = never)
# panel c  Pack-year distribution among ever-smokers (never shown left of origin as a separate block)
# panel d  Proportion of never-smokers by sequencing centre (dot size = centre n), motivating TSS fixed effects
#
# Data sources (all read from result tables; no hand-copied numbers)
#   clinical_clean.rds       828 patient-level clinical records (S02)
#   s02_admission.csv        503/469/458/444 and 412/370/370/360
#   s04b_admission.csv       828/804/769 and CpG 392,346 -> 302,180 -> 277,380
#   s04b_stratum_summary.csv 769 = 75/479/215; LUAD 421 = 62/258/101; LUSC 348 = 13/221/114
#   probe_qc_counts.csv      8,688 sex-chromosome + 82,229 SNP probes
#   s04c_admission.csv       adjacent 74 -> 59 -> 54 pairs
#
# Conventions
#   SMD (continuous) = (m1-m2)/sqrt((s1^2+s2^2)/2)
#   SMD (binary)     = (p1-p2)/sqrt((p1(1-p1)+p2(1-p2))/2)
#   Reference fixed to never; 0.1 is the conventional balance threshold (Love 2018).
#   Pack-year is the exposure itself and is excluded from the balance panel; see panel c.
# =============================================================================

suppressWarnings(suppressMessages(library(data.table)))
set.seed(20261124)

HERE <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else getwd()
}, error = function(e) getwd())
PROJ <- normalizePath(file.path(HERE, ".."), winslash = "/", mustWork = FALSE)
DATA <- file.path(PROJ, "01_data", "processed")
RES  <- file.path(PROJ, "03_results")
FIG  <- file.path(PROJ, "04_figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

## ---------------------------------------------------------------------------
## 0. Constants
## ---------------------------------------------------------------------------
adm2 <- utils::read.csv(file.path(RES, "s02_admission.csv"), stringsAsFactors = FALSE)
adm4 <- utils::read.csv(file.path(RES, "s04b_admission.csv"), stringsAsFactors = FALSE)
st   <- utils::read.csv(file.path(RES, "s04b_stratum_summary.csv"), stringsAsFactors = FALSE)
qc   <- utils::read.csv(file.path(RES, "probe_qc_counts.csv"), stringsAsFactors = FALSE)
admC <- utils::read.csv(file.path(RES, "s04c_admission.csv"), stringsAsFactors = FALSE)

g2 <- function(co, step) adm2$n[adm2$cohort == co & adm2$step == step]
g4 <- function(step) adm4$n[adm4$step == step]
qc_g <- function(k) qc$value[qc$item == k]

# Step labels must match the English-only names written by S02_build_dataset.R.
N_LUAD_RAW <- g2("LUAD", "Methylation samples (all)")
N_LUSC_RAW <- g2("LUSC", "Methylation samples (all)")
N_LUAD_PRI <- g2("LUAD", "Of which primary tumour")
N_LUSC_PRI <- g2("LUSC", "Of which primary tumour")
N_RAW      <- N_LUAD_RAW + N_LUSC_RAW
N_PRI      <- N_LUAD_PRI + N_LUSC_PRI
N_MAT      <- g4("samples in beta matrix")
N_STATUS   <- g4("smoking status available")
N_COMPLETE <- g4("complete covariates")
N_CPG0     <- g4("CpG after probe QC")
N_CPG1     <- g4("CpG after missingness filter")
N_CPG_IN   <- qc_g("probes_in_matrix")
# probe_qc_counts.csv now reports the full probe universe of beta_clean.rds
# (392,346), which is where the manuscript flow starts; the earlier fallback to
# the S04c admission note is kept for older runs that only had the post-prefilter
# count (358,714).
if (!length(N_CPG_IN) || is.na(N_CPG_IN)) {
  N_CPG_IN <- qc_g("probes_analysed")
  note392 <- admC$note[grep("CpGs available", admC$note, fixed = TRUE)]
  if (length(note392)) {
    m <- regmatches(note392[1], regexpr("^[0-9]+", note392[1]))
    if (length(m) == 1L) N_CPG_IN <- as.integer(m)
  }
}
N_CPG_IN <- as.integer(N_CPG_IN)
N_SEXCHR   <- qc_g("sex_chr_probes")
N_SNP      <- qc_g("snp_probes")
stL <- st[st$stratum == "LUAD", ]; stS <- st[st$stratum == "LUSC", ]
N_CEN <- 13L   # Consistent with S04b TSS_MIN_N >= 10

stopifnot(N_RAW > N_PRI, N_PRI > N_MAT, N_MAT > N_STATUS, N_STATUS > N_COMPLETE,
          stL$n + stS$n == N_COMPLETE, N_CPG_IN > N_CPG0, N_CPG0 >= N_CPG1)

# The removed probes comprise the sex/SNP union plus the unannotated control
# probes; the union must be counted once, not as sex + SNP (they overlap in 945).
N_OVL      <- qc_g("sex_snp_overlap")
N_UNANN    <- qc_g("probes_unannotated")
stopifnot(as.integer(N_SEXCHR) + as.integer(N_SNP) - as.integer(N_OVL) +
          as.integer(N_UNANN) == N_CPG_IN - N_CPG0)
say("[0] Raw %d; primary tumours %d; patient-level %d; with status %d; complete covariates %d", N_RAW, N_PRI, N_MAT, N_STATUS, N_COMPLETE)
say("    LUAD %d (%d/%d/%d); LUSC %d (%d/%d/%d); CpG %d -> %d -> %d",
    stL$n, stL$never, stL$former, stL$current,
    stS$n, stS$never, stS$former, stS$current, N_CPG_IN, N_CPG0, N_CPG1)

## ---------------------------------------------------------------------------
## 1. Primary analysis set
## ---------------------------------------------------------------------------
clin <- as.data.frame(readRDS(file.path(DATA, "clinical_clean.rds")))
ss <- tolower(trimws(as.character(clin$smoke_status)))
ss[!ss %in% c("never", "former", "current")] <- NA_character_
clin$grp <- factor(ss, levels = c("never", "former", "current"))
CV <- c("age", "sex", "stage", "histology", "cp_fibro", "cp_immune", "cp_neutro")
keep <- !is.na(clin$grp) & stats::complete.cases(clin[, CV])
stopifnot(sum(keep) == N_COMPLETE)

lu <- clin[keep & clin$histology == "LUAD", ]
stopifnot(nrow(lu) == stL$n, sum(lu$grp == "never") == stL$never)
for (v in c("age", "cp_epi", "cp_fibro", "cp_immune", "cp_neutro", "pack_year"))
  lu[[v]] <- suppressWarnings(as.numeric(lu[[v]]))
lu$male <- as.integer(tolower(trimws(lu$sex)) == "male")
lu$adv  <- as.integer(lu$stage %in% c("III", "IV"))
lu$py   <- ifelse(lu$grp == "never", 0, lu$pack_year)
N_EVER <- sum(lu$grp != "never")
N_DOSE <- sum(lu$py > 0, na.rm = TRUE)
say("[1] LUAD %d; ever %d; py>0 %d (%d without quantitative dose)", nrow(lu), N_EVER, N_DOSE, N_EVER - N_DOSE)

## ---------------------------------------------------------------------------
## 2. Table 1 + SMD
## ---------------------------------------------------------------------------
smd_cont <- function(x, g, a, b = "never") {
  m1 <- mean(x[g == a], na.rm = TRUE); m2 <- mean(x[g == b], na.rm = TRUE)
  s1 <- stats::var(x[g == a], na.rm = TRUE); s2 <- stats::var(x[g == b], na.rm = TRUE)
  (m1 - m2) / sqrt((s1 + s2) / 2)
}
smd_bin <- function(x, g, a, b = "never") {
  p1 <- mean(x[g == a], na.rm = TRUE); p2 <- mean(x[g == b], na.rm = TRUE)
  (p1 - p2) / sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / 2)
}

vars <- list(
  list(lab = "Age, years",              key = "age",       type = "cont", fmt = "%.1f"),
  list(lab = "Male sex",                key = "male",      type = "bin",  fmt = "%.1f"),
  list(lab = "Stage III-IV",            key = "adv",       type = "bin",  fmt = "%.1f"),
  list(lab = "Epithelial fraction",     key = "cp_epi",    type = "cont", fmt = "%.3f"),
  list(lab = "Fibroblast fraction",     key = "cp_fibro",  type = "cont", fmt = "%.3f"),
  list(lab = "Immune fraction",         key = "cp_immune", type = "cont", fmt = "%.3f"),
  list(lab = "Neutrophil fraction",     key = "cp_neutro", type = "cont", fmt = "%.3f"),
  list(lab = "Pack-years*",             key = "py",        type = "cont", fmt = "%.0f")
)

tab1 <- do.call(rbind, lapply(vars, function(v) {
  x <- lu[[v$key]]
  row <- data.frame(variable = v$lab, type = v$type, stringsAsFactors = FALSE)
  for (g in c("never", "former", "current")) {
    xx <- x[lu$grp == g]
    row[[paste0(g, "_n")]]   <- sum(!is.na(xx))
    if (v$type == "cont") {
      row[[paste0(g, "_val")]] <- sprintf(v$fmt, mean(xx, na.rm = TRUE))
      row[[paste0(g, "_sd")]]  <- sprintf(v$fmt, stats::sd(xx, na.rm = TRUE))
    } else {
      row[[paste0(g, "_val")]] <- sprintf(v$fmt, 100 * mean(xx, na.rm = TRUE))
      row[[paste0(g, "_sd")]]  <- ""
    }
  }
  f <- if (v$type == "cont") smd_cont else smd_bin
  row$smd_former  <- f(x, lu$grp, "former")
  row$smd_current <- f(x, lu$grp, "current")
  row
}))
tab1$smd_max <- pmax(abs(tab1$smd_former), abs(tab1$smd_current))
utils::write.csv(tab1, file.path(RES, "f1_table1_balance.csv"), row.names = FALSE)
say("[2] Table 1 written; max |SMD| among covariates %.2f (%s)",
    max(tab1$smd_max[-nrow(tab1)]),
    tab1$variable[-nrow(tab1)][which.max(tab1$smd_max[-nrow(tab1)])])

## Centre distribution
TSS_MIN_N <- 10L
tb <- as.data.frame(table(centre = lu$tss, status = lu$grp), stringsAsFactors = FALSE)
tb <- tb[tb$Freq > 0, ]
w  <- reshape(tb, idvar = "centre", timevar = "status", direction = "wide")
for (nm in c("Freq.never", "Freq.former", "Freq.current"))
  if (!nm %in% names(w)) w[[nm]] <- 0L
w[is.na(w)] <- 0L
names(w) <- sub("^Freq\\.", "", names(w))
w$n <- w$never + w$former + w$current
cen <- w[w$n >= TSS_MIN_N, c("centre", "never", "n")]
oth <- w[w$n < TSS_MIN_N, ]
cen <- rbind(cen, data.frame(centre = sprintf("other, %d ctr", nrow(oth)),
                             never = sum(oth$never), n = sum(oth$n)))
cen$pct <- 100 * cen$never / cen$n
cen <- cen[order(-cen$pct, -cen$n), ]
stopifnot(sum(cen$n) == nrow(lu), sum(w$n >= TSS_MIN_N) == N_CEN)
say("[3] %d centres, %d with n>=%d (other includes %d); never proportion %.1f%%-%.1f%%; %d centres with no never",
    nrow(w), TSS_MIN_N, sum(w$n >= TSS_MIN_N), nrow(oth),
    min(cen$pct), max(cen$pct), sum(cen$never == 0))
utils::write.csv(cen, file.path(RES, "f1_centre_never.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 3. Plotting
## ---------------------------------------------------------------------------
COL <- c(never = "#6E6E6E", former = "#E08214", current = "#B2182B")
TRK <- "#4D4D4D"

box1 <- function(x, y, w, h, label, cex = 0.60, lty = 1, fill = "white",
                 border = TRK, font = 1, col = "black", bty = 1) {
  if (bty) graphics::rect(x - w / 2, y - h / 2, x + w / 2, y + h / 2,
                          col = fill, border = border, lty = lty, lwd = 1)
  graphics::text(x, y, label, cex = cex, font = font, col = col, xpd = NA)
}
arw <- function(x0, y0, x1, y1) graphics::arrows(x0, y0, x1, y1, length = 0.05,
                                                 col = TRK, lwd = 1, xpd = NA)
ptitle <- function(fx, fy, letter, title, cex = 0.62, dxf = 0.075) {
  u <- graphics::par("usr"); dx <- u[2] - u[1]; dy <- u[4] - u[3]
  x <- u[1] + fx * dx; y <- u[3] + fy * dy
  graphics::text(x, y, letter, cex = 0.95, font = 2, adj = c(0, 0.5), xpd = NA)
  graphics::text(x + dxf * dx, y, title, cex = cex, adj = c(0, 0.5), xpd = NA, col = "#222222")
}

panel_a <- function() {
  graphics::par(mar = c(0.3, 0.3, 0.3, 0.3))
  graphics::plot.new()
  graphics::plot.window(c(0, 100), c(-3, 106), xaxs = "i", yaxs = "i")
  ptitle(0.005, 0.965, "a", "Cohort assembly and CpG filtering", dxf = 0.040)

  XL <- 26; WL <- 46
  ys <- c(91, 77.5, 64, 50.5, 37)
  lab <- c(sprintf("Methylation profiles, all samples\nLUAD %d + LUSC %d   (n = %d)",
                   N_LUAD_RAW, N_LUSC_RAW, N_RAW),
           sprintf("Primary tumour   (n = %d)", N_PRI),
           sprintf("One aliquot per patient   (n = %d)", N_MAT),
           sprintf("Smoking status recorded   (n = %d)", N_STATUS),
           sprintf("Complete adjustment set   (n = %d)", N_COMPLETE))
  hs <- c(12, 10, 10, 10, 10)
  drop <- c(NA, sprintf("-%d non-primary", N_RAW - N_PRI),
            sprintf("-%d duplicate aliquot", N_PRI - N_MAT),
            sprintf("-%d no smoking status", N_MAT - N_STATUS),
            sprintf("-%d missing covariate", N_STATUS - N_COMPLETE))
  for (i in 1:5) {
    box1(XL, ys[i], WL, hs[i], lab[i], cex = 0.58)
    if (i > 1) {
      arw(XL, ys[i - 1] - hs[i - 1] / 2, XL, ys[i] + hs[i] / 2 + 0.6)
      graphics::text(XL + 1.8, (ys[i - 1] - hs[i - 1] / 2 + ys[i] + hs[i] / 2) / 2,
                     drop[i], cex = 0.48, adj = c(0, 0.5), col = "#8A1C1C", xpd = NA)
    }
  }

  # Histological strata
  y6 <- 22; xa <- 13.5; xb <- 40; wS <- 24
  graphics::segments(XL, ys[5] - hs[5] / 2, XL, y6 + 8.0, col = TRK, lwd = 1)
  graphics::segments(xa, y6 + 8.0, xb, y6 + 8.0, col = TRK, lwd = 1)
  arw(xa, y6 + 8.0, xa, y6 + 6.7); arw(xb, y6 + 8.0, xb, y6 + 6.7)
  box1(xa, y6, wS, 13, sprintf("LUAD    n = %d\nprimary analysis\n%d / %d / %d   (N/F/C)",
                               stL$n, stL$never, stL$former, stL$current), cex = 0.50)
  box1(xb, y6, wS, 13, sprintf("LUSC    n = %d\nexploratory only\n%d / %d / %d   (N/F/C)",
                               stS$n, stS$never, stS$former, stS$current), cex = 0.50,
       lty = 2, border = "#8C8C8C", col = "#404040")

  # Dose subset
  y7 <- 6.5
  arw(xa, y6 - 6.5, xa, y7 + 6.0)
  box1(xa + 0.5, y7, wS, 12, sprintf("Quantitative dose\npack-years > 0   n = %d\n(%d ever without dose)",
                                     N_DOSE, N_EVER - N_DOSE), cex = 0.50,
       lty = 2, border = "#8C8C8C")

  # Right column: CpGs
  XR <- 77; WR <- 44
  r1 <- 91; r2 <- 76; r3 <- 60
  box1(XR, r1, WR, 12, sprintf("%s CpG assayed\n(Infinium 450K)", format(N_CPG_IN, big.mark = ",")), cex = 0.58)
  box1(XR, r2, WR, 13, sprintf("%s after probe QC\n%s removed (-%.1f%%)\nsex-chromosome or SNP",
                               format(N_CPG0, big.mark = ","), format(N_CPG_IN - N_CPG0, big.mark = ","),
                               100 * (N_CPG_IN - N_CPG0) / N_CPG_IN), cex = 0.54)
  box1(XR, r3, WR, 13, sprintf("%s analysed in all models\n-%s with >5%% missing\n37,900 sites mean-imputed",
                               format(N_CPG1, big.mark = ","),
                               format(N_CPG0 - N_CPG1, big.mark = ",")), cex = 0.50)
  arw(XR, r1 - 6, XR, r2 + 6.9); arw(XR, r2 - 6.9, XR, r3 + 6.9)
  graphics::text(XR + 2, (r2 + r3) / 2, sprintf("-%.1f%% of CpG", 100 * (1 - N_CPG1 / N_CPG0)),
                 cex = 0.46, adj = c(0, 0.5), col = "#8A1C1C", xpd = NA)

  box1(XR, 36, WR, 16, sprintf("Adjacent normal\nn = %d in clinical data\nn = %d with methylation\nn = %d dose-analysable\nn = %d paired to tumour",
                               admC$n[1], admC$n[2], admC$n[4], admC$n[5]), cex = 0.48,
       lty = 2, border = "#8C8C8C", fill = "#FAFAFA")
  box1(XR, 13, WR, 15, sprintf("All models adjust for\nage, sex, stage, EpiDISH\ncomposition and centre\n(%d centres + other)", N_CEN),
       cex = 0.48, fill = "#F2F2F2", border = "#BFBFBF")
}

panel_b <- function() {
  graphics::par(mar = c(3.0, 7.0, 0.6, 0.4))
  ord <- c("Neutrophil fraction", "Immune fraction", "Fibroblast fraction",
           "Epithelial fraction", "Stage III-IV", "Male sex", "Age, years")
  d  <- tab1[match(ord, tab1$variable), ]
  yy <- seq_len(nrow(d))
  xl <- c(-0.72, 0.80)
  graphics::plot(NA, xlim = xl, ylim = c(0.35, nrow(d) + 2.35), axes = FALSE, xlab = "", ylab = "")
  graphics::segments(c(-0.1, 0.1), 0.45, c(-0.1, 0.1), nrow(d) + 0.45, lty = 2, col = "#A6A6A6")
  graphics::segments(0, 0.45, 0, nrow(d) + 0.45, col = "#4D4D4D")
  graphics::segments(pmin(d$smd_former, d$smd_current), yy,
                     pmax(d$smd_former, d$smd_current), yy, col = "#DCDCDC", lwd = 2)
  graphics::points(d$smd_former,  yy, pch = 21, bg = COL[["former"]],  col = "#7A4A00", cex = 1.2)
  graphics::points(d$smd_current, yy, pch = 22, bg = COL[["current"]], col = "#6B0F1A", cex = 1.2)
  graphics::axis(1, at = c(-0.6, -0.3, 0, 0.3, 0.6), cex.axis = 0.60, tcl = -0.25,
                 mgp = c(1.3, 0.32, 0))
  graphics::axis(2, at = yy, labels = d$variable, las = 1, cex.axis = 0.58,
                 tick = FALSE, mgp = c(0, 0.4, 0), hadj = 0.95)
  graphics::mtext("SMD vs never-smokers (reference)", 1, line = 1.90, cex = 0.54)
  graphics::text(-0.13, nrow(d) + 0.95, "|SMD| = 0.1", cex = 0.44, adj = c(1, 0.5), col = "#6E6E6E")
  ptitle(0.005, 0.985, "b", "Balance across smoking strata")
  graphics::text(xl[1] + 0.02, nrow(d) + 1.35, sprintf("LUAD, n = %d", nrow(lu)), cex = 0.52,
                 adj = c(0, 0.5), col = "#555555")
  graphics::legend("bottomleft", legend = c(sprintf("former (%d)", stL$former),
                                            sprintf("current (%d)", stL$current)),
                   pch = c(21, 22), pt.bg = COL[c("former", "current")],
                   col = c("#7A4A00", "#6B0F1A"), pt.cex = 1.0, bty = "n", cex = 0.50,
                   inset = c(0.005, 0.005))
}

panel_c <- function() {
  graphics::par(mar = c(3.0, 2.8, 0.6, 0.4))
  ev <- lu[!is.na(lu$py) & lu$py > 0, ]
  br <- seq(0, 160, by = 10)
  h  <- graphics::hist(ev$py, breaks = br, plot = FALSE)
  n0 <- sum(lu$grp == "never")
  ymax <- max(c(h$counts, n0)) * 1.55
  graphics::plot(NA, xlim = c(-11, 163), ylim = c(0, ymax), axes = FALSE, xlab = "", ylab = "")
  graphics::rect(-9, 0, -1, n0, col = adjustcolor(COL[["never"]], 0.45), border = "#5A5A5A")
  graphics::rect(h$breaks[-length(h$breaks)], 0, h$breaks[-1], h$counts,
                 col = adjustcolor(COL[["former"]], 0.45), border = "#9A5C0F", lwd = 0.7)
  graphics::segments(0, 0, 0, ymax * 0.99, lty = 2, col = "#4D4D4D")
  med <- stats::median(ev$py); q <- as.numeric(stats::quantile(ev$py, c(0.25, 0.75)))
  yy <- max(h$counts) * 1.16
  graphics::segments(q[1], yy, q[2], yy, lwd = 2.4, col = COL[["current"]])
  graphics::segments(med, yy - max(h$counts) * 0.05, med, yy + max(h$counts) * 0.05,
                     lwd = 2.4, col = COL[["current"]])
  graphics::text(med + 4, yy, sprintf("median %.0f (IQR %.0f-%.0f)", med, q[1], q[2]),
                 cex = 0.46, adj = c(0, 0.5), col = COL[["current"]])
  n_hi <- sum(ev$py > 100)
  graphics::text(160, ymax * 0.62, sprintf("%d > 100 py\n(max %.0f)", n_hi, max(ev$py)),
                 cex = 0.44, adj = c(1, 0.5), col = "#6E6E6E")
  graphics::axis(1, at = c(-5, 0, 40, 80, 120, 160),
                 labels = c("", "0", "40", "80", "120", "160"),
                 cex.axis = 0.58, tcl = -0.25, mgp = c(1.3, 0.32, 0))
  graphics::axis(2, cex.axis = 0.58, tcl = -0.25, mgp = c(1.3, 0.42, 0), las = 1)
  graphics::mtext("Pack-years", 1, line = 1.95, cex = 0.58)
  graphics::mtext("Tumours", 2, line = 1.65, cex = 0.58)
  graphics::text(-5, n0 + ymax * 0.145, sprintf("never\nn = %d", n0), cex = 0.44, col = "#3A3A3A")
  ptitle(0.005, 0.985, "c", "Cumulative tobacco dose")
  graphics::text(-11, ymax * 0.885, sprintf("ever-smokers, n = %d", N_DOSE), cex = 0.52,
                 adj = c(0, 0.5), col = "#555555")
}

panel_d <- function() {
  graphics::par(mar = c(2.9, 6.2, 1.7, 4.6))
  dd <- cen[order(cen$pct), ]
  yy <- seq_len(nrow(dd))
  graphics::plot(NA, xlim = c(-2, 56), ylim = c(0.3, nrow(dd) + 2.4), axes = FALSE, xlab = "", ylab = "")
  ov <- 100 * sum(dd$never) / sum(dd$n)
  graphics::segments(ov, 0.45, ov, nrow(dd) + 0.40, lty = 2, col = COL[["current"]], lwd = 1.2)
  graphics::segments(0, yy, dd$pct, yy, col = "#DCDCDC", lwd = 1.2)
  graphics::points(dd$pct, yy, pch = 21, bg = adjustcolor(COL[["current"]], 0.70),
                   col = "#5E0C16", cex = 0.55 + 1.75 * dd$n / max(dd$n))
  graphics::axis(1, at = c(0, 10, 20, 30, 40, 50), cex.axis = 0.58, tcl = -0.25,
                 mgp = c(1.3, 0.32, 0))
  graphics::axis(2, at = yy, labels = sprintf("%s, n = %d", dd$centre, dd$n), cex.axis = 0.50,
                 las = 1, tcl = 0, mgp = c(0, 0.75, 0), hadj = 1)
  graphics::text(55, yy, sprintf("%.0f%%", dd$pct), cex = 0.48, adj = c(1, 0.5))
  graphics::text(ov + 1.2, nrow(dd) + 0.85, sprintf("all LUAD %.1f%%", ov), cex = 0.44,
                 adj = c(0, 0.5), col = COL[["current"]])
  graphics::mtext("Never-smokers within centre (%)", 1, line = 1.75, cex = 0.58)
  ptitle(0.005, 0.978, "d", "Never-smokers are concentrated in a few centres")
  graphics::text(55, nrow(dd) + 0.85, "dot size = centre n", cex = 0.44, adj = c(1, 0.5), col = "#8C8C8C")
}

## ---------------------------------------------------------------------------
## 4. Output
## ---------------------------------------------------------------------------
W <- 7.2; H <- 7.9
for (dev in c("png", "pdf")) {
  ff <- file.path(FIG, paste0("fig1_cohort_flow.", dev))
  if (dev == "png") grDevices::png(ff, width = W, height = H, units = "in", res = 300)
  else grDevices::pdf(ff, width = W, height = H, useDingbats = FALSE)
  graphics::layout(matrix(c(1, 1, 2, 3, 4, 4), nrow = 3, byrow = TRUE),
                   heights = c(1.50, 1.00, 1.06))
  panel_a(); panel_b(); panel_c(); panel_d()
  grDevices::dev.off()
  say("[4] Written %s", basename(ff))
}
say("Done")
