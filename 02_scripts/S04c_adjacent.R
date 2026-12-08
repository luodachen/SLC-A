# =============================================================================
# Script          : S04c_adjacent.R     [Mechanistic control: dose signature in adjacent normal tissue]
# Purpose         : Use TCGA adjacent normal lung tissue to test whether the dose signature is erased during tumorigenesis.
#
# * Why this script is needed *
#   In the tumour cohort (599 ever-smokers), continuous pack-year gave zero genome-wide
#   significant loci across four definitions and three specifications, while three-category
#   smoking status gave tens of thousands (S04 / S04b). If dose information were simply
#   undetectable, S04's null result would be a data-quality problem; if it is detectable in
#   *normal tissue* but disappears in tumour, the null result is itself a discovery.
#   Only an adjacent-tissue control can distinguish these paths — this script underpins the conclusion.
#
# * Division of labour among the three metrics (the easiest part to get wrong) *
#   1) Slope (M units/pack-year): **not directly comparable across tissues**. Tumour M variance far
#      exceeds adjacent (heterogeneity, CIMP), so the same correlation strength gives a much larger
#      slope: measured adjacent rho is 2-3x tumour yet slopes are smaller, reversing the conclusion.
#   2) Correlation r / Spearman rho: scale-free and comparable in strength, but its null distribution
#      depends on n (under H0 median |r| ~ 0.674/sqrt(n)), so comparing r across cohorts is confounded.
#   3) Signature score: weight top DMPs by direction into a sample-level variable, then py ~ score.
#      A single test with no multiplicity correction is the only realistic way to detect dose
#      signal at n=59; the null uses an empirical random-CpG-set distribution, absorbing n.
#   slope is not comparable across tissues (tumour M-value variance is far larger);
#   use r for strength and a probe-set score for the actual test.
#
# Design (four layers)
#   L1 Adjacent-cohort dose (n~59 ever-smokers)  M ~ py + age + sex + cohort  => per-CpG scan
#   L2 Paired difference (same patient tumour - adjacent, n~54 pairs)
#        dM = M_normal - M_tumour,  dM ~ py      => difference in dose slope between tissues
#      Paired difference = "patient fixed effects + tissue x pack_year", but full rank and directly interpretable.
#      * Do NOT write M ~ patient + tissue + py + tissue:py *
#        py is constant within patient and fully absorbed by patient fixed effects, so the design
#        matrix loses rank; QR drops a column numerically and the main effect is uninterpretable.
#   L3 Classic loci under three metrics side by side (rho / slope, labeled comparable or not)
#   L4 Signature score (primary test): direction-weighted top-DMP score vs pack-year, two tissues;
#      null from random CpG sets. Positive evidence that the dose signature persists in adjacent but vanishes in tumour.
#
# Input          : 01_data/processed/beta_clean.rds, clinical_clean.rds
#                 xena/TCGA-{LUAD,LUSC}.methylation450.tsv.gz (adjacent columns -11A)
#                 xena/{LUAD,LUSC}_clinicalMatrix (adjacent smoking fields)
#                 03_results/smoke_assoc_cpg.csv (S04b, signature loci for L4)
#                 01_data/processed/probe_annotation.csv (optional, gene names and QC)
# Output         : 03_results/adjacent_normal_dose_cpg.csv    L1 genome-wide
#                 03_results/paired_tissue_dose_cpg.csv     L2 genome-wide
#                 03_results/paired_landmark.csv            L3 classic loci
#                 03_results/adjacent_signature_score.csv   L4 score test (primary conclusion)
#                 03_results/adjacent_status_cpg.csv        adjacent ever vs never (mostly underpowered)
#                 03_results/adjacent_normal_meta.csv       adjacent sample table (reproducibility)
#                 03_results/s04c_admission.csv             attrition
#                 03_results/s04c_summary.csv               key numbers (for the main text)
#                 04_figures/fig2a_landmark_tissue.{png,pdf}
#                 04_figures/fig2b_delta_slope.{png,pdf}
#                 04_figures/fig2c_signature_dose.{png,pdf}
# Run            : Rscript S04c_adjacent.R        (~2 min, mostly reading the 1.4 GB compressed matrix)
# Env            : SLC_XENA_DIR  data directory (default <project>/01_data/raw/xena)
#                 SLC_S04C_NULL_B  number of null replicates (default 200)
# =============================================================================

if (!exists("SMOKE_TEST")) {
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
}

t_start <- Sys.time()
log_rule("S04c adjacent-normal control")
# log_msg() concatenates with paste0 and does not interpret format strings; use sayf() throughout
sayf <- function(fmt, ...) log_msg(sprintf(fmt, ...))

XD <- Sys.getenv("SLC_XENA_DIR", unset = "")
if (!dir.exists(XD)) stop("Xena directory not found; set SLC_XENA_DIR (e.g. <PROJ_ROOT>/01_data/raw/xena): ", XD)
log_msg("Xena directory: ", XD)

## ---------------------------------------------------------------------------
## 0. Utilities
## ---------------------------------------------------------------------------
adm <- data.frame(step = character(0), n = integer(0), note = character(0),
                  stringsAsFactors = FALSE)
add_adm <- function(step, n, note = "") {
  adm <<- rbind(adm, data.frame(step = step, n = as.integer(n), note = note,
                                stringsAsFactors = FALSE))
}

read_cm <- function(f) {
  d <- data.table::fread(file.path(XD, f), data.table = FALSE, check.names = FALSE)
  rownames(d) <- d[[1]]
  d
}
pick <- function(d, cand) {
  hit <- cand[cand %in% names(d)]
  if (!length(hit)) return(rep(NA, nrow(d)))
  d[[hit[1]]]
}

# Chunked univariate regression: Yt = samples x CpGs (M scale), X includes the target term column
# Return slope / se / t / P / r (partial correlation, scale-free)
slope_scan <- function(Yt, X, term, chunk = CHUNK_SIZE) {
  stopifnot(term %in% colnames(X))
  pr <- qr_prep(X); qx <- qr(X)
  n <- nrow(X); dfr <- n - pr$rank
  if (dfr < 5) stop("Insufficient residual degrees of freedom (df < 5)")
  XtXinv <- solve(crossprod(X))
  j <- match(term, colnames(X))
  big <- chunk_idx(ncol(Yt), chunk)
  b <- se <- rep(NA_real_, ncol(Yt))
  for (bi in seq_along(big)) {
    cols <- big[[bi]]
    Y <- Yt[, cols, drop = FALSE]
    s2 <- qr_rss(pr, Y) / dfr
    cf <- qr.coef(qx, Y)
    b[cols] <- cf[j, ]
    se[cols] <- sqrt(XtXinv[j, j] * s2)
  }
  tst <- b / se
  pv <- 2 * stats::pt(-abs(tst), df = dfr)
  # Partial correlation: r = sign(t) * sqrt(t^2/(t^2+df)), i.e. correlation after removing covariates
  r <- sign(tst) * sqrt(tst^2 / (tst^2 + dfr))
  list(slope = b, se = se, t = tst, p = pv, r = r, df = dfr, rank = pr$rank)
}

## ---------------------------------------------------------------------------
## 1. Adjacent sample manifest
## ---------------------------------------------------------------------------
log_rule("1. Adjacent-normal manifest")

cm_all <- lapply(c("LUAD", "LUSC"), function(co) {
  cm <- read_cm(sprintf("%s_clinicalMatrix", co))
  sm <- tolower(trimws(as.character(pick(cm, c("tobacco_smoking_history",
                                               "tobacco_smoking_history_indicator")))))
  grp <- rep(NA_character_, length(sm))
  grp[sm %in% c("1", "never", "never smoked")] <- "never"
  grp[sm %in% c("2", "current", "current smoker")] <- "current"
  # * TCGA code 5 = "quit smoking, years unspecified", i.e. former *
  #   Treating it as current would misclassify former smokers; S02's map_smoke() already handles
  #   it as former, so this must match the primary analysis (an early diagnostic script once misclassified it).
  grp[sm %in% c("3", "4", "5", "former", "former smoker")] <- "former"
  data.frame(sample = rownames(cm), cohort = co,
             type = as.character(pick(cm, "sample_type")),
             py_cm = suppressWarnings(as.numeric(pick(cm, "number_pack_years_smoked"))),
             status_cm = grp,
             sex_cm = as.character(pick(cm, c("gender", "sex"))),
             age_cm = suppressWarnings(as.numeric(pick(cm, c("age_at_initial_pathologic_diagnosis",
                                                             "age_at_index", "years_to_birth")))),
             stringsAsFactors = FALSE)
})
adj_cm <- do.call(rbind, cm_all)
adj_cm <- adj_cm[!is.na(adj_cm$type) & adj_cm$type == "Solid Tissue Normal", ]
sayf("  Adjacent normals in clinical table = %d (%s)", nrow(adj_cm),
     paste(names(table(adj_cm$cohort)), table(adj_cm$cohort), sep = "=", collapse = " "))
add_adm("adjacent normals in clinicalMatrix", nrow(adj_cm), "")

# Tumour cohort (S02 output): patient-level pack_year / status as the first source of adjacent exposure
dat <- read_input(file.path(DATA_DIR, "beta_clean.rds"),
                  file.path(DATA_DIR, "clinical_clean.rds"))
bt <- dat$beta; ct <- dat$clin
stopifnot(identical(colnames(bt), ct$sample_id))
tum_case <- substr(ct$sample_id, 1, 12)
if (anyDuplicated(tum_case)) {
  o <- order(ct$sample_id)
  keep1 <- !duplicated(tum_case[o])
  ct <- ct[o, , drop = FALSE][keep1, , drop = FALSE]
  bt <- bt[, ct$sample_id, drop = FALSE]
  tum_case <- substr(ct$sample_id, 1, 12)
  log_msg("  ", nrow(ct), " cases after de-duplicating multiple aliquots per case")
}

## ---------------------------------------------------------------------------
## 2. Read adjacent methylation matrix
## ---------------------------------------------------------------------------
log_rule("2. Adjacent methylation matrix")

mats <- list()
for (co in c("LUAD", "LUSC")) {
  want <- adj_cm$sample[adj_cm$cohort == co]
  if (!length(want)) next
  f <- file.path(XD, sprintf("TCGA-%s.methylation450.tsv.gz", co))
  if (!file.exists(f)) { log_msg("  !! Missing file, skipping ", basename(f)); next }
  hdr <- names(data.table::fread(f, nrows = 0, check.names = FALSE))
  # * Header width is 15 or 16 depending on the mirror * Use the first 15 chars as key, then
  #   de-duplicate by case, otherwise match() gives zero hits (hit before in _check_adjacent.R).
  key <- substr(hdr, 1, 15)
  hit <- hdr[key %in% want]
  hit <- hit[!duplicated(substr(hit, 1, 15))]
  sayf("  %s: %d adjacent in clinical, %d methylation columns matched (%d header columns)",
       co, length(want), length(hit), length(hdr))
  if (!length(hit)) next
  m <- data.table::fread(f, select = c(hdr[1], hit), data.table = FALSE,
                         check.names = FALSE)
  rownames(m) <- m[[1]]; m[[1]] <- NULL
  m <- as.matrix(m)
  colnames(m) <- substr(colnames(m), 1, 15)
  m <- m[intersect(rownames(bt), rownames(m)), , drop = FALSE]
  sayf("    %d CpGs x %d samples; NA %.2f%%", nrow(m), ncol(m), 100 * mean(is.na(m)))
  mats[[co]] <- m
}
if (!length(mats)) stop("No adjacent methylation columns were read")
cg <- Reduce(intersect, lapply(mats, rownames))
Mn <- do.call(cbind, lapply(mats, function(m) m[cg, , drop = FALSE]))
if (anyDuplicated(colnames(Mn))) stop("Duplicated adjacent sample IDs")
add_adm("adjacent with methylation", ncol(Mn), sprintf("%d CpGs available", nrow(Mn)))
sayf("  Combined adjacent matrix %d CpGs x %d samples", nrow(Mn), ncol(Mn))

# 2.1 Sample QC
mean_b <- colMeans(Mn, na.rm = TRUE)
na_frac <- colMeans(is.na(Mn))
bad <- which(is.na(mean_b) | mean_b < 0.15 | mean_b > 0.85 | na_frac > 0.05)
if (length(bad)) {
  log_msg("  !! QC removed ", length(bad), " samples: ",
          paste(sprintf("%s(mean=%.3f,na=%.1f%%)", colnames(Mn)[bad],
                        mean_b[bad], 100 * na_frac[bad]), collapse = "; "))
  Mn <- Mn[, -bad, drop = FALSE]
}
add_adm("adjacent after QC", ncol(Mn), "mean beta 0.15-0.85 and NA<5%")

# 2.2 Attach clinical data
adj <- adj_cm[match(colnames(Mn), adj_cm$sample), , drop = FALSE]
stopifnot(!anyNA(adj$sample))
case_adj <- substr(adj$sample, 1, 12)

py_t <- ct$pack_year[match(case_adj, tum_case)]
st_t <- as.character(ct$smoke_status[match(case_adj, tum_case)])
sx_t <- as.character(ct$sex[match(case_adj, tum_case)])
ag_t <- ct$age[match(case_adj, tum_case)]

adj$pack_year <- ifelse(is.na(py_t), adj$py_cm, py_t)
adj$status <- ifelse(is.na(st_t) | st_t == "NA", adj$status_cm, st_t)
adj$sex <- ifelse(is.na(sx_t), adj$sex_cm, sx_t)
adj$age <- ifelse(is.na(ag_t), adj$age_cm, ag_t)
adj$sex <- ifelse(grepl("^f", tolower(adj$sex)), "female",
                  ifelse(grepl("^m", tolower(adj$sex)), "male", NA_character_))

both <- !is.na(adj$py_cm) & !is.na(py_t)
if (sum(both) >= 5) {
  dd <- adj$py_cm[both] - py_t[both]
  sayf("  pack-year from two sources comparable in %d cases: median difference %.1f, |diff|>5 in %d cases (GDC primary, clinical fallback)",
       sum(both), stats::median(dd), sum(abs(dd) > 5))
}
sayf("  Adjacent pack-year available %d/%d; status available %d/%d",
     sum(!is.na(adj$pack_year)), nrow(adj), sum(!is.na(adj$status)), nrow(adj))
sayf("  Status distribution: %s",
     paste(names(table(adj$status)), table(adj$status), sep = "=", collapse = " "))
sayf("  pack-year (>0): median %.1f, range %.1f-%.1f",
     stats::median(adj$pack_year, na.rm = TRUE),
     min(adj$pack_year, na.rm = TRUE), max(adj$pack_year, na.rm = TRUE))

## ---------------------------------------------------------------------------
## 3. Cell fractions (de-convolution in adjacent tissue only)
## ---------------------------------------------------------------------------
log_rule("3. Adjacent cell fractions / EpiDISH on normal tissue")
cf <- data.frame(cp_epi = rep(NA_real_, ncol(Mn)),
                 cp_fibro = rep(NA_real_, ncol(Mn)),
                 cp_immune = rep(NA_real_, ncol(Mn)))
if (have("EpiDISH")) {
  ref1 <- EpiDISH::centEpiFibIC.m
  cmn <- intersect(rownames(ref1), rownames(Mn))
  sayf("  Reference probes %d / %d", length(cmn), nrow(ref1))
  if (length(cmn) >= 300) {
    # * estF is already "samples x cell types"; do not transpose again * (see S02 comment)
    f1 <- EpiDISH::epidish(beta.m = Mn[cmn, , drop = FALSE],
                           ref.m  = ref1[cmn, , drop = FALSE],
                           method = "RPC")$estF
    stopifnot(all(c("Epi", "Fib", "IC") %in% colnames(f1)), nrow(f1) == ncol(Mn))
    cf <- data.frame(cp_epi = f1[, "Epi"], cp_fibro = f1[, "Fib"], cp_immune = f1[, "IC"])
    sayf("  Epi median %.3f (%.3f-%.3f); Fib median %.3f; IC median %.3f",
         stats::median(cf$cp_epi), min(cf$cp_epi), max(cf$cp_epi),
         stats::median(cf$cp_fibro), stats::median(cf$cp_immune))
  } else {
    log_msg("!! Too few reference probes; no cell-fraction columns")
  }
} else {
  log_msg("!! EpiDISH unavailable, skipping")
}
adj <- cbind(adj, cf)
# * Adjacent and tumour cellular composition differ completely; never use tumour cp_* as adjacent covariates *
utils::write.csv(adj, file.path(RES_DIR, "adjacent_normal_meta.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 4. L1: Dose scan in adjacent cohort
## ---------------------------------------------------------------------------
log_rule("4. L1 dose model in normal tissue")

sel1 <- !is.na(adj$pack_year) & adj$pack_year > 0 &
        !is.na(adj$age) & !is.na(adj$sex) & !is.na(adj$cohort)
add_adm("L1 analysable (dose)", sum(sel1), "py>0 and age/sex/cohort complete")
sayf("  L1 n = %d (%s)", sum(sel1),
     paste(names(table(adj$cohort[sel1])), table(adj$cohort[sel1]), sep = "=", collapse = " "))
if (sum(sel1) < 25) stop("Fewer than 25 samples for L1")

Y1 <- t(beta2m(Mn[, sel1, drop = FALSE]))
d1 <- adj[sel1, , drop = FALSE]
X1 <- stats::model.matrix(~ pack_year + age + sex + cohort, data = d1)
sayf("  Design: %d samples x %d columns (rank %d)", nrow(X1), ncol(X1), qr(X1)$rank)

r1 <- slope_scan(Y1, X1, "pack_year")
res1 <- data.frame(cpg = colnames(Y1), slope_per_py = r1$slope, se = r1$se,
                   t = r1$t, r = r1$r, P = r1$p,
                   FDR = stats::p.adjust(r1$p, "BH"), stringsAsFactors = FALSE)
res1 <- res1[order(res1$P), ]
utils::write.csv(res1, file.path(RES_DIR, "adjacent_normal_dose_cpg.csv"), row.names = FALSE)
n1 <- sum(res1$FDR < FDR_CUT, na.rm = TRUE)
sayf("  L1 FDR<%.2f : %d / %d ; fraction P<0.05 %.3f ; minP %.2g ; median |r| %.3f",
     FDR_CUT, n1, nrow(res1), mean(res1$P < 0.05, na.rm = TRUE),
     min(res1$P, na.rm = TRUE), stats::median(abs(res1$r), na.rm = TRUE))
# Null reference: zero hits alone do not imply "no signal"; compare with the expected count under H0
sayf("    (under H0 median |r| ~ %.3f, expected P<0.05 ~ %.1f%%)",
     0.674 / sqrt(r1$df + 2), 5)

X1b <- stats::model.matrix(~ pack_year + age + sex, data = d1)
r1b <- slope_scan(Y1, X1b, "pack_year")
n1b <- sum(stats::p.adjust(r1b$p, "BH") < FDR_CUT, na.rm = TRUE)
sayf("  Sensitivity (no cohort adjustment): FDR<%.2f = %d", FDR_CUT, n1b)

sel1c <- sel1 & !is.na(adj$cp_epi) & !is.na(adj$cp_fibro)
n1c <- NA_integer_
if (sum(sel1c) >= 25) {
  X1c <- stats::model.matrix(~ pack_year + age + sex + cohort + cp_epi + cp_fibro,
                             data = adj[sel1c, , drop = FALSE])
  r1c <- slope_scan(t(beta2m(Mn[, sel1c, drop = FALSE])), X1c, "pack_year")
  n1c <- sum(stats::p.adjust(r1c$p, "BH") < FDR_CUT, na.rm = TRUE)
  sayf("  Sensitivity (+cell fractions, n=%d): FDR<%.2f = %d", sum(sel1c), FDR_CUT, n1c)
}

## ---------------------------------------------------------------------------
## 5. L2: Paired difference
## ---------------------------------------------------------------------------
log_rule("5. L2 paired tumour-minus-normal model")

ti <- match(case_adj, tum_case)
ok <- !is.na(ti) & !is.na(adj$pack_year) & adj$pack_year > 0
add_adm("paired with tumour + dose", sum(ok), "both sides available for the same patient and py>0")
sayf("  Paired n = %d (%s)", sum(ok),
     paste(names(table(adj$cohort[ok])), table(adj$cohort[ok]), sep = "=", collapse = " "))
if (sum(ok) < 25) stop("Fewer than 25 pairs")

Mn_ok <- Mn[, ok, drop = FALSE]
Mt_ok <- bt[, ct$sample_id[ti[ok]], drop = FALSE]
stopifnot(identical(rownames(Mn_ok), rownames(Mt_ok)))
py <- adj$pack_year[ok]

MnM <- beta2m(Mn_ok); MtM <- beta2m(Mt_ok)
Y2 <- t(MnM - MtM)                    # Positive = higher methylation in adjacent
X2 <- stats::model.matrix(~ py)
r2 <- slope_scan(Y2, X2, "py")
rn <- slope_scan(t(MnM), X2, "py")
rt <- slope_scan(t(MtM), X2, "py")

res2 <- data.frame(cpg = colnames(Y2),
                   r_normal = rn$r, r_tumour = rt$r,
                   slope_normal = rn$slope, slope_tumour = rt$slope,
                   delta_slope = r2$slope, se_delta = r2$se,
                   P_delta = r2$p, FDR_delta = stats::p.adjust(r2$p, "BH"),
                   P_normal = rn$p, P_tumour = rt$p,
                   stringsAsFactors = FALSE)
res2 <- res2[order(res2$P_delta), ]
utils::write.csv(res2, file.path(RES_DIR, "paired_tissue_dose_cpg.csv"), row.names = FALSE)
n2 <- sum(res2$FDR_delta < FDR_CUT, na.rm = TRUE)
sayf("  L2 interaction FDR<%.2f : %d / %d ; minP %.2g", FDR_CUT, n2, nrow(res2),
     min(res2$P_delta, na.rm = TRUE))
sayf("  Median |r|: adjacent %.3f vs tumour %.3f (same n, directly comparable; null ~ %.3f)",
     stats::median(abs(res2$r_normal), na.rm = TRUE),
     stats::median(abs(res2$r_tumour), na.rm = TRUE), 0.674 / sqrt(nrow(Mn_ok)))
sayf("  Median |slope|: adjacent %.5f vs tumour %.5f -- * NOT directly comparable, tumour M variance is far larger *",
     stats::median(abs(res2$slope_normal), na.rm = TRUE),
     stats::median(abs(res2$slope_tumour), na.rm = TRUE))

## ---------------------------------------------------------------------------
## 6. L3: Classic loci under three metrics
## ---------------------------------------------------------------------------
log_rule("6. L3 classic CpGs")

f_anno <- file.path(DATA_DIR, "probe_annotation.csv")
anno <- if (file.exists(f_anno)) utils::read.csv(f_anno, stringsAsFactors = FALSE) else NULL
if (is.null(anno)) log_msg("  (probe_annotation.csv not found; gene names left blank; run S03 first)")
gene_of <- function(g, a = anno) {
  if (is.null(a)) return(NA_character_)
  v <- a$gene[match(g, a$cpg)]
  if (length(v) == 0 || is.na(v) || !nzchar(v)) return(NA_character_)
  v
}

lm_cg <- c("cg05575921", "cg03636183", "cg21161138", "cg21566642",
           "cg09935388", "cg06126421", "cg01940273")
lm_cg <- intersect(lm_cg, rownames(Mn_ok))
rho <- function(v, x) stats::cor(v, x, method = "spearman", use = "complete.obs")
land <- do.call(rbind, lapply(lm_cg, function(g) {
  i <- match(g, res2$cpg)
  data.frame(cpg = g, gene = gene_of(g),
             rho_normal = rho(as.numeric(Mn_ok[g, ]), py),
             rho_tumour = rho(as.numeric(Mt_ok[g, ]), py),
             r_normal = res2$r_normal[i], r_tumour = res2$r_tumour[i],
             slope_normal = res2$slope_normal[i], slope_tumour = res2$slope_tumour[i],
             delta_slope = res2$delta_slope[i],
             P_delta = res2$P_delta[i], FDR_delta = res2$FDR_delta[i],
             stringsAsFactors = FALSE)
}))
utils::write.csv(land, file.path(RES_DIR, "paired_landmark.csv"), row.names = FALSE)
sayf("  %-12s %-9s %8s %8s %8s %8s %8s", "CpG", "gene",
     "rho_norm", "rho_tum", "r_norm", "r_tum", "P_delta")
for (i in seq_len(nrow(land))) {
  sayf("  %-12s %-9s %+8.3f %+8.3f %+8.3f %+8.3f %8.2g",
       land$cpg[i], substr(ifelse(is.na(land$gene[i]), "-", land$gene[i]), 1, 9),
       land$rho_normal[i], land$rho_tumour[i], land$r_normal[i], land$r_tumour[i],
       land$P_delta[i])
}

## ---------------------------------------------------------------------------
## 7. L4: Signature score (primary test)
## ---------------------------------------------------------------------------
log_rule("7. L4 signature score")

# 7.1 Signature loci: top DMPs from S04b, weighted by current-vs-never direction
f_smoke <- file.path(RES_DIR, "smoke_assoc_cpg.csv")
sig_tab <- NULL
if (file.exists(f_smoke)) {
  sm <- utils::read.csv(f_smoke, stringsAsFactors = FALSE, colClasses = c(cpg = "character"))
  sm <- sm[order(sm$P_status), ]
  # * Using NA as a logical index selects the NA rows too *
  #   sm[c(TRUE,NA), ] returns true rows plus a full NA row, inflating n by >20,000;
  #   head(500) still picks real DMPs (NA rows sort last), so results are right but counts wrong.
  #   Subsetting with an NA logical keeps NA rows; head() still picks real DMPs,
  #   so the numbers look fine while the pool size is silently wrong.
  hit_sig <- sm$FDR_status < FDR_CUT & sm$delta_beta >= EFFECT_SCREEN
  hit_sig[is.na(hit_sig)] <- FALSE
  sig_tab <- sm[hit_sig, ]
  sayf("  Signature pool (status DMPs) = %d CpGs", nrow(sig_tab))
} else {
  log_msg("!! Missing smoke_assoc_cpg.csv, L4 skipped (run S04b first)")
}

sig_res <- NULL
if (!is.null(sig_tab) && nrow(sig_tab) >= 200) {
  mk_score <- function(M, cg, sgn) {
    Z <- M[cg, , drop = FALSE]
    colMeans(sweep(Z, 1, sgn, "*"), na.rm = TRUE)
  }
  # Same loci and directions scored in both tissues; each standardized to remove tissue-level differences
  score_t <- function(M, cg, sgn) {
    s <- mk_score(M, cg, sgn)
    as.numeric((s - mean(s, na.rm = TRUE)) / stats::sd(s, na.rm = TRUE))
  }
  # Within-tissue test: score ~ py + age + sex + cohort (same covariates as L1 for comparison)
  test_score <- function(M, cg, sgn, dd, n_null = 200L, seed = 20261123) {
    Mt <- beta2m(M)
    sc <- score_t(Mt, cg, sgn)
    fit <- stats::lm(sc ~ pack_year + age + sex + cohort, data = dd)
    cf <- summary(fit)$coefficients
    row <- cf[grep("^pack_year", rownames(cf))[1], ]
    # Null: random CpG sets of the same size (direction irrelevant; only the mean is used)
    set.seed(seed)
    pool <- rownames(Mt)
    nul <- vapply(seq_len(n_null), function(i) {
      rc <- sample(pool, length(cg))
      s2 <- score_t(Mt, rc, rep(1, length(rc)))
      f2 <- stats::lm(s2 ~ pack_year + age + sex + cohort, data = dd)
      c2 <- summary(f2)$coefficients
      unname(c2[grep("^pack_year", rownames(c2))[1], 1])
    }, numeric(1))
    list(score = sc, beta = unname(row[1]), se = unname(row[2]),
         t = unname(row[3]), P = unname(row[4]), dfr = fit$df.residual,
         null_beta = nul, null_sd = stats::sd(nul),
         null_p = (1 + sum(abs(nul) >= abs(row[1]))) / (n_null + 1),
         n = nrow(dd))
  }

  n_null <- as.integer(Sys.getenv("SLC_S04C_NULL_B", unset = "200"))
  out <- list()
  for (N in c(200L, 500L, 2000L)) {
    cgN <- head(sig_tab$cpg, N)
    sgnN <- sign(sig_tab$db_current_vs_never[match(cgN, sig_tab$cpg)])
    sgnN[is.na(sgnN) | sgnN == 0] <- 1
    # Adjacent
    tn <- test_score(Mn[, sel1, drop = FALSE], cgN, sgnN,
                     adj[sel1, , drop = FALSE], n_null = n_null, seed = 1000 + N)
    # Tumour (same signature loci, full cohort)
    selT <- !is.na(ct$pack_year) & ct$pack_year > 0 & !is.na(ct$age) &
            !is.na(ct$sex) & !is.na(ct$cohort)
    tt <- test_score(bt[, selT, drop = FALSE], cgN, sgnN,
                     ct[selT, , drop = FALSE], n_null = n_null, seed = 2000 + N)
    # Tumour's ability to separate status (positive control: this score should separate ever/never)
    st <- tolower(as.character(ct$smoke_status))
    okE <- st %in% c("never", "former", "current")
    scT <- tt$score
    dif <- mean(scT[okE & st != "never"], na.rm = TRUE) -
           mean(scT[okE & st == "never"], na.rm = TRUE)
    out[[length(out) + 1]] <- data.frame(
      n_cpg = N,
      normal_n = tn$n, normal_r = tn$t / sqrt(tn$t^2 + tn$dfr),
      normal_beta_per_py = tn$beta, normal_P = tn$P,
      normal_null_sd = tn$null_sd, normal_empirical_P = tn$null_p,
      tumour_n = tt$n, tumour_r = tt$t / sqrt(tt$t^2 + tt$dfr),
      tumour_beta_per_py = tt$beta, tumour_P = tt$P,
      tumour_null_sd = tt$null_sd, tumour_empirical_P = tt$null_p,
      tumour_ever_minus_never = dif,
      stringsAsFactors = FALSE)
    # 500-CpG scores for plotting
    if (N == 500L) {
      score500 <- list(normal = tn$score, normal_n = tn$n,
                       tumour = tt$score, tumour_n = tt$n)
      py500 <- list(normal = adj$pack_year[sel1], tumour = ct$pack_year[selT])
    }
  }
  sig_res <- do.call(rbind, out)
  utils::write.csv(sig_res, file.path(RES_DIR, "adjacent_signature_score.csv"), row.names = FALSE)
  log_msg("  Written: adjacent_signature_score.csv")
  for (i in seq_len(nrow(sig_res))) {
    sayf("  top%-4d adjacent beta=%+.4f (P=%.2g, empirical P=%.3f, n=%d) | tumour beta=%+.4f (P=%.2g, n=%d)",
         sig_res$n_cpg[i], sig_res$normal_beta_per_py[i], sig_res$normal_P[i],
         sig_res$normal_empirical_P[i], sig_res$normal_n[i],
         sig_res$tumour_beta_per_py[i], sig_res$tumour_P[i], sig_res$tumour_n[i])
  }
}

## ---------------------------------------------------------------------------
## 7b. L4b: Pre-specified classic-locus score (7 CpGs, direction fixed negative from literature)
## ---------------------------------------------------------------------------
# * Why a single score is more defensible as the primary test than per-CpG scanning *
#   At n=59, genome-wide FDR needs |r|>0.65, so no real effect could pass;
#   but if the effect is concentrated at a few known loci, combining them into one
#   variable needs one test, bypassing multiplicity and the "too many tests for power" problem.
#   The direction must be fixed *a priori* (literature: smoking -> hypomethylation), not taken
#   from adjacent data, otherwise the test becomes circular.
#   A pre-specified panel score needs one test instead of 392k and avoids
#   circularity: the sign comes from the literature, not from the same samples.
pan_cg <- c("cg05575921", "cg03636183", "cg21161138", "cg21566642",
            "cg09935388", "cg06126421", "cg01940273")
pan_cg <- intersect(pan_cg, rownames(Mn))
pan_res <- NULL
if (length(pan_cg) >= 5) {
  sgn_p <- rep(-1, length(pan_cg))     # Literature direction: ever smoking -> hypomethylation
  score_panel <- function(M) {
    Z <- beta2m(M[pan_cg, , drop = FALSE])
    s <- colMeans(sweep(Z, 1, sgn_p, "*"), na.rm = TRUE)
    as.numeric((s - mean(s, na.rm = TRUE)) / stats::sd(s, na.rm = TRUE))
  }
  fit_panel <- function(M, dd, n_null = 500L, seed = 42) {
    sc <- score_panel(M)
    fit <- stats::lm(sc ~ pack_year + age + sex + cohort, data = dd)
    cf <- summary(fit)$coefficients
    row <- cf[grep("^pack_year", rownames(cf))[1], ]
    set.seed(seed)
    pool <- rownames(M)
    nul <- vapply(seq_len(n_null), function(i) {
      rc <- sample(pool, length(pan_cg))
      s2 <- colMeans(beta2m(M[rc, , drop = FALSE]))
      s2 <- as.numeric((s2 - mean(s2, na.rm = TRUE)) / stats::sd(s2, na.rm = TRUE))
      c2 <- summary(stats::lm(s2 ~ pack_year + age + sex + cohort, data = dd))$coefficients
      unname(c2[grep("^pack_year", rownames(c2))[1], 1])
    }, numeric(1))
    list(beta = unname(row[1]), se = unname(row[2]), t = unname(row[3]),
         P = unname(row[4]), n = nrow(dd), dfr = fit$df.residual,
         null_sd = stats::sd(nul),
         emp_P = (1 + sum(abs(nul) >= abs(row[1]))) / (n_null + 1))
  }
  fp_n <- fit_panel(Mn[, sel1, drop = FALSE], adj[sel1, , drop = FALSE])
  selT2 <- !is.na(ct$pack_year) & ct$pack_year > 0 & !is.na(ct$age) &
           !is.na(ct$sex) & !is.na(ct$cohort)
  fp_t <- fit_panel(bt[, selT2, drop = FALSE], ct[selT2, , drop = FALSE])
  pan_res <- data.frame(
    panel = paste(pan_cg, collapse = ";"),
    normal_n = fp_n$n, normal_beta = fp_n$beta, normal_r = fp_n$t / sqrt(fp_n$t^2 + fp_n$dfr),
    normal_P = fp_n$P, normal_empirical_P = fp_n$emp_P, normal_null_sd = fp_n$null_sd,
    tumour_n = fp_t$n, tumour_beta = fp_t$beta, tumour_r = fp_t$t / sqrt(fp_t$t^2 + fp_t$dfr),
    tumour_P = fp_t$P, tumour_empirical_P = fp_t$emp_P, tumour_null_sd = fp_t$null_sd,
    stringsAsFactors = FALSE)
  utils::write.csv(pan_res, file.path(RES_DIR, "adjacent_panel_score.csv"), row.names = FALSE)
  sayf("  Classic %d-CpG score: adjacent beta=%+.4f (r=%+.3f, P=%.3f, empirical P=%.3f, n=%d)",
       length(pan_cg), pan_res$normal_beta, pan_res$normal_r,
       pan_res$normal_P, pan_res$normal_empirical_P, pan_res$normal_n)
  sayf("                    tumour beta=%+.4f (r=%+.3f, P=%.3g, empirical P=%.3f, n=%d)",
       pan_res$tumour_beta, pan_res$tumour_r,
       pan_res$tumour_P, pan_res$tumour_empirical_P, pan_res$tumour_n)
  # Adjacent plot (companion to Fig 2c)
  save_fig("fig2d_panel_score", function() {
    pn <- score_panel(Mn[, sel1, drop = FALSE]); pnn <- adj$pack_year[sel1]
    pt <- score_panel(bt[, selT2, drop = FALSE]); pnt <- ct$pack_year[selT2]
    op <- par(mfrow = c(1, 2), mar = c(4, 4, 2.4, 0.8), mgp = c(2.4, 0.6, 0))
    on.exit(par(op), add = TRUE)
    for (k in c("normal", "tumour")) {
      sc <- if (k == "normal") pn else pt
      px <- if (k == "normal") pnn else pnt
      o <- !is.na(px) & !is.na(sc)
      cl <- if (k == "normal") "#2166AC" else "#B2182B"
      graphics::plot(px[o], sc[o], pch = 16, cex = 0.45, col = cl,
                     xlab = "pack-year", ylab = "canonical CpG score (z)",
                     main = sprintf("%s (n=%d)", ifelse(k == "normal", "Adjacent", "Tumour"), sum(o)),
                     las = 1)
      graphics::abline(stats::lm(sc[o] ~ px[o]), lwd = 2, col = cl)
      graphics::abline(h = 0, lty = 3, col = "grey50")
      # Annotations must use the same numbers as the CSV: the adjusted partial correlation from
      # pan_res; do not recompute cor() here — that is unadjusted Pearson and reviewers will notice.
      graphics::legend("topleft", bty = "n", cex = 0.72,
                       legend = sprintf("adjusted r = %+.3f (P=%.3f)",
                                        if (k == "normal") pan_res$normal_r else pan_res$tumour_r,
                                        if (k == "normal") pan_res$normal_P else pan_res$tumour_P))
    }
  })
} else {
  log_msg("  Fewer than 5 classic loci, skipping panel score")
}

## ---------------------------------------------------------------------------
## 8. Supplementary: adjacent ever vs never (mostly underpowered, direction check only)
## ---------------------------------------------------------------------------
log_rule("8. Supplementary: adjacent ever vs never")
sel3 <- !is.na(adj$status) & adj$status %in% c("never", "former", "current") &
        !is.na(adj$age) & !is.na(adj$sex)
n3 <- NA_integer_
if (sum(sel3) >= 30) {
  ev <- factor(ifelse(adj$status[sel3] == "never", "never", "ever"),
               levels = c("never", "ever"))
  if (min(table(ev)) >= 5) {
    X3 <- stats::model.matrix(~ ev + age + sex + cohort,
                              data = transform(adj[sel3, , drop = FALSE], ev = ev))
    r3 <- slope_scan(t(beta2m(Mn[, sel3, drop = FALSE])), X3, "evever")
    res3 <- data.frame(cpg = colnames(Mn)[sel3], slope_ever = r3$slope, se = r3$se,
                       r = r3$r, P = r3$p, FDR = stats::p.adjust(r3$p, "BH"),
                       stringsAsFactors = FALSE)
    res3 <- res3[order(res3$P), ]
    utils::write.csv(res3, file.path(RES_DIR, "adjacent_status_cpg.csv"), row.names = FALSE)
    n3 <- sum(res3$FDR < FDR_CUT, na.rm = TRUE)
    sayf("  n=%d (never=%d / ever=%d); FDR<%.2f = %d ; minP %.2g",
         sum(sel3), table(ev)[["never"]], table(ev)[["ever"]],
         FDR_CUT, n3, min(res3$P, na.rm = TRUE))
  } else {
    sayf("  Never group has only %d cases; cannot compare (this belongs in the Limitations)",
         min(table(ev)))
  }
} else {
  log_msg("  Insufficient samples, skipping")
}

## ---------------------------------------------------------------------------
## 9. Summary / figures
## ---------------------------------------------------------------------------
log_rule("9. Summary")
summ <- data.frame(
  item = c("adjacent_with_methylation", "adjacent_with_pack_year",
           "L1_n", "L1_dmp_fdr05", "L1_dmp_fdr05_nocohort", "L1_dmp_fdr05_cellfrac",
           "L1_median_abs_r",
           "L2_n_pairs", "L2_interaction_fdr05", "L2_median_abs_r_normal",
           "L2_median_abs_r_tumour",
           "L3_landmark_min_P_delta", "adjacent_never_n",
           "L4b_panel_normal_r", "L4b_panel_normal_P",
           "L4b_panel_tumour_r", "L4b_panel_tumour_P",
           "L4b_panel_attenuation_ratio"),
  value = c(ncol(Mn), sum(!is.na(adj$pack_year) & adj$pack_year > 0),
            sum(sel1), n1, n1b, ifelse(is.na(n1c), NA, n1c),
            stats::median(abs(res1$r), na.rm = TRUE),
            sum(ok), n2,
            stats::median(abs(res2$r_normal), na.rm = TRUE),
            stats::median(abs(res2$r_tumour), na.rm = TRUE),
            min(land$P_delta, na.rm = TRUE),
            sum(adj$status == "never", na.rm = TRUE),
            if (is.null(pan_res)) NA else pan_res$normal_r,
            if (is.null(pan_res)) NA else pan_res$normal_P,
            if (is.null(pan_res)) NA else pan_res$tumour_r,
            if (is.null(pan_res)) NA else pan_res$tumour_P,
            if (is.null(pan_res)) NA else abs(pan_res$normal_r) / abs(pan_res$tumour_r)),
  stringsAsFactors = FALSE)
utils::write.csv(summ, file.path(RES_DIR, "s04c_summary.csv"), row.names = FALSE)
for (i in seq_len(nrow(summ))) sayf("  %-30s %s", summ$item[i],
                                    format(summ$value[i], digits = 4))

# 9.1 Classic loci: dose scatter in the two tissues (M scale; slopes not comparable, shapes are)
save_fig("fig2a_landmark_tissue", function() {
  k <- length(lm_cg); nc <- 3; nr <- ceiling(k / nc)
  op <- par(mfrow = c(nr, nc), mar = c(3.8, 3.8, 2.2, 0.8),
            mgp = c(2.2, 0.6, 0), cex.main = 0.78, cex.lab = 0.75, cex.axis = 0.7)
  on.exit(par(op), add = TRUE)
  for (g in lm_cg) {
    vn <- as.numeric(MnM[g, ]); vt <- as.numeric(MtM[g, ])
    rn_i <- land$rho_normal[land$cpg == g]; rt_i <- land$rho_tumour[land$cpg == g]
    yl <- range(c(vn, vt), finite = TRUE)
    graphics::plot(py, vn, pch = 16, cex = 0.55, col = "#2166AC", ylim = yl,
                   xlab = "pack-year", ylab = "M value",
                   main = sprintf("%s%s", g,
                                  if (!is.na(gene_of(g))) paste0(" (", gene_of(g), ")") else ""))
    graphics::points(py, vt, pch = 17, cex = 0.5, col = "#B2182B")
    graphics::abline(stats::lm(vn ~ py), col = "#2166AC", lwd = 1.6)
    graphics::abline(stats::lm(vt ~ py), col = "#B2182B", lwd = 1.6)
    graphics::legend("topright", bty = "n", cex = 0.6,
                     legend = c(sprintf("adj rho %+.2f", rn_i),
                                sprintf("tum rho %+.2f", rt_i)),
                     col = c("#2166AC", "#B2182B"), pch = c(16, 17))
  }
})

# 9.2 delta_slope distribution (direction of the paired interaction effect)
save_fig("fig2b_delta_slope", function() {
  ok2 <- is.finite(res2$delta_slope)
  graphics::hist(res2$delta_slope[ok2], breaks = 120, col = "grey85", border = NA,
                 main = "Dose slope: adjacent minus tumour",
                 xlab = expression(Delta * "slope (normal - tumour) per pack-year"),
                 ylab = "CpG count", las = 1)
  graphics::abline(v = 0, lty = 2, col = "grey30")
  graphics::abline(v = stats::median(res2$delta_slope[ok2]), col = "#B2182B", lwd = 2)
  graphics::legend("topleft", bty = "n", cex = 0.72,
                   legend = c(sprintf("median %+.5f", stats::median(res2$delta_slope[ok2])),
                              sprintf("interaction FDR<%.2f: %d", FDR_CUT, n2)),
                   col = c("#B2182B", NA), lwd = c(2, NA))
})

# 9.3 Signature score vs pack-year (graphical version of L4, the most intuitive figure)
if (exists("score500")) {
  save_fig("fig2c_signature_dose", function() {
    op <- par(mfrow = c(1, 2), mar = c(4, 4, 2.4, 0.8), mgp = c(2.4, 0.6, 0))
    on.exit(par(op), add = TRUE)
    for (tt in c("normal", "tumour")) {
      sc <- score500[[tt]]; px <- py500[[tt]]
      o <- !is.na(px) & !is.na(sc)
      graphics::plot(px[o], sc[o], pch = 16, cex = 0.45,
                     col = if (tt == "normal") "#2166AC" else "#B2182B",
                     xlab = "pack-year", ylab = "smoking signature score (z)",
                     main = sprintf("%s (n=%d)", ifelse(tt == "normal", "Adjacent", "Tumour"), sum(o)),
                     las = 1)
      graphics::abline(stats::lm(sc[o] ~ px[o]), lwd = 2,
                       col = if (tt == "normal") "#2166AC" else "#B2182B")
      graphics::abline(h = 0, lty = 3, col = "grey50")
      rr <- stats::cor(px[o], sc[o])
      graphics::legend("topleft", bty = "n", cex = 0.75,
                       legend = sprintf("r = %+.3f", rr))
    }
  })
}

utils::write.csv(adm, file.path(RES_DIR, "s04c_admission.csv"), row.names = FALSE)
log_msg("Attrition:")
for (i in seq_len(nrow(adm))) sayf("  %-34s %7d  %s",
                                   adm$step[i], adm$n[i], adm$note[i])
sayf("S04c completed in %.1f s",
     as.numeric(difftime(Sys.time(), t_start, units = "secs")))

## ---------------------------------------------------------------------------
## 10. Takeaway (auto-generated to keep the text and numbers in sync)
## ---------------------------------------------------------------------------
log_rule("10. Takeaway")
sayf("L1 (adjacent n=%d) %d CpGs at FDR<%.2f; median |r| %.3f (null ~ %.3f)",
     sum(sel1), n1, FDR_CUT, stats::median(abs(res1$r), na.rm = TRUE),
     0.674 / sqrt(nrow(Y1)))
sayf("L2 (paired n=%d) %d CpGs with tissue x dose interaction at FDR<%.2f -- %s",
     sum(ok), n2, FDR_CUT,
     if (n2 >= 100) "Between-tissue difference holds genome-wide" else
       if (n2 >= 10) "Consistent direction but limited genome-wide evidence; supportive only" else
         "Underpowered for genome-wide conclusions; report only classic loci and score results")
if (!is.null(sig_res)) {
  b <- sig_res[sig_res$n_cpg == 500L, ]
  sayf("L4 (500-CpG score) adjacent beta=%+.4f/pack-year P=%.3g; tumour beta=%+.4f/pack-year P=%.3g",
       b$normal_beta_per_py, b$normal_P, b$tumour_beta_per_py, b$tumour_P)
  log_msg("   Note: this signature comes from tumour-side DMPs (PMD / long-gene hypomethylation axis), not classic smoking loci,")
  log_msg("   so it is more an indicator of the tumour hypomethylation phenotype and is not suited to testing the classic smoking signature.")
}
if (!is.null(pan_res)) {
  sayf("L4b (classic 7-CpG score) adjacent r=%+.3f P=%.3f (empirical P=%.3f); tumour r=%+.3f P=%.3g",
       pan_res$normal_r, pan_res$normal_P, pan_res$normal_empirical_P,
       pan_res$tumour_r, pan_res$tumour_P)
  # * Sign convention * score = mean(-M), so r>0 means "higher dose, lower methylation".
  #   Compare |r| for strength, not signed r — the direction was once misread here.
  #   Score is mean(-M), so r>0 means hypomethylation with dose; compare |r|.
  rn_abs <- abs(pan_res$normal_r); rt_abs <- abs(pan_res$tumour_r)
  ratio <- rn_abs / max(rt_abs, 1e-6)
  sayf("    |r|: adjacent %.3f vs tumour %.3f, ratio %.1f-fold", rn_abs, rt_abs, ratio)
  takeaway <- if (rn_abs >= 0.2 && rt_abs < 0.1)
    sprintf("Classic signature strengthens with dose in adjacent and is attenuated %.1f-fold in tumour (attenuation, not complete loss)", ratio)
    else if (rn_abs >= 0.2 && rt_abs >= 0.2)
      "Classic signature strengthens with dose on both sides; difference is in strength, not presence"
    else "No clear dose association for the classic signature in either tissue: does not support 'detectable in adjacent, attenuated in tumour'"
  sayf("   -- %s (automatic)", takeaway)
}
