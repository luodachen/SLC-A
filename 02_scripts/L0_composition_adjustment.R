#!/usr/bin/env Rscript
# =============================================================================
# Script : L0_composition_adjustment.R
# Purpose: L0 "before/after composition-adjustment contrast". On the same LUAD samples and the same CpGs,
#                 fit two smoking-status models:
#                   unadj : M ~ status + age + sex + stage + TSS
#                   adj   : unadj + EpiDISH composition fractions (main model of the present paper)
#                 output per-CpG attenuation, a 2x2 cross-tabulation of the dual-criterion hit sets, a summary table,
#                 and cross-check against the published smoke_assoc_cpg_LUAD.csv.
#
# Why    : the status model of the present paper already includes composition covariates, but has never reported how many
#                 of the 7,446 DMPs remain after removing composition. This step quantifies the explanatory share of the
#                 composition term without wet-lab work, and is the most direct computational evidence on whether "the 7,446 are merely due to composition".
#                 It also distinguishes "signal removed by adjustment" (supporting composition dominance) from "signal retained after adjustment"
#                 (requiring a partial-attribution interpretation).
#
# Input  : 01_data/processed/beta_clean.rds           (CpG x sample)
#                 01_data/processed/clinical_clean.rds
#                 01_data/processed/probe_annotation.csv     (keep_main column)
#                 03_results/smoke_assoc_cpg_LUAD.csv        (optional, cross-check reference)
#                 03_results/celldmc_coef_ever_vs_never.rds  (optional, cross-validation)
#
# Output : 03_results/l0_comp_adj_summary.csv        summary contrast
#                 03_results/l0_comp_adj_overlap.csv       dual-criterion 2x2 cross-tabulation
#                 03_results/l0_comp_adj_cpg.csv           per-CpG contrast
#                 03_results/l0_comp_adj_negctrl.csv       negative control (requires an external reference)
#                 03_results/l0_comp_adj_celldmc.csv       CellDMC cross-check (when available)
#
# Run    :
#   From 02_scripts/ of the source project package (paths resolved automatically):
#     env -u LC_ALL -u LC_CTYPE -u LANG -u LC_COLLATE \
#       Rscript L0_composition_adjustment.R
#   From 03_code/ of delivery package A (large matrices are not copied into the package; specify explicitly):
#     SLC_DATA_DIR="<source package>/01_data/processed" SLC_RES_DIR="<A>/02_data/results" \
#       Rscript L0_composition_adjustment.R
#
# Env (all optional):
#   SLC_DATA_DIR      directory containing beta_clean.rds
#   SLC_RES_DIR       output directory for results
#   SLC_L0_QUICK=1    run only the first 20,000 CpGs for a pipeline smoke test (no full conclusions)
#   SLC_L0_CHUNK=50000 CpGs per chunk
#   SLC_NEGCTRL_CSV   purified-cell reference CSV (columns cpg,beta_epi,beta_immune), enables the negative control
#   SLC_L0_SKIP_REF=1 skip the cross-check against smoke_assoc_cpg_LUAD.csv
#
# Depends: base R + stats + utils only (runs in a bare R installation)
# -----------------------------------------------------------------------------
# Interpretation guide (read as follows when writing the paper; do not over-interpret):
#   * large drop in hit count / clear coefficient attenuation after adjustment -> the composition term explains a large share
#   * most hits retained after adjustment -> write only "partial attribution / composition-consistent"
#   * this script gives a before/after adjustment contrast, not a causal decomposition; if composition mediates the exposure,
#     covariate adjustment removes the true effect as well, so both over-adjustment and residual confounding must be discussed.
# =============================================================================

options(stringsAsFactors = FALSE, warn = 1)
t_start <- Sys.time()

log <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"),
                                 paste0(..., collapse = "")), sep = "")
rule <- function(txt) { log(strrep("-", 68)); if (nzchar(txt)) log(txt) }

# -----------------------------------------------------------------------------
# 0. Path resolution (does not rely on a --file= containing Chinese characters, avoiding untranslatable paths under the C locale)
# -----------------------------------------------------------------------------
.args  <- commandArgs(trailingOnly = FALSE)
.f     <- grep("^--file=", .args, value = TRUE)
script_dir <- if (length(.f)) dirname(sub("^--file=", "", .f[1])) else getwd()

pick_dir <- function(cands, must_have = NULL) {
  for (d in cands) {
    if (!nzchar(d)) next
    if (!is.null(must_have) && !file.exists(file.path(d, must_have))) next
    if (dir.exists(d)) return(normalizePath(d, winslash = "/", mustWork = FALSE))
  }
  ""
}

# The project is self-contained: data live in <PROJ_ROOT>/01_data/processed and
# results in <PROJ_ROOT>/03_results. SRC_PKG below is only a legacy fallback kept
# for compatibility with an earlier layout; it is not required for reproduction.
SRC_PKG <- ""

DATA_DIR <- pick_dir(c(
  Sys.getenv("SLC_DATA_DIR"),
  file.path(script_dir, "..", "01_data", "processed"),
  file.path(getwd(), "01_data", "processed")
), must_have = "beta_clean.rds")

if (!nzchar(DATA_DIR)) stop("beta_clean.rds not found; please set SLC_DATA_DIR")

RES_DIR <- pick_dir(c(
  Sys.getenv("SLC_RES_DIR"),
  file.path(script_dir, "..", "03_results"),
  file.path(getwd(), "03_results")
))
if (!nzchar(RES_DIR)) { RES_DIR <- file.path(getwd(), "l0_results"); dir.create(RES_DIR, recursive = TRUE, showWarnings = FALSE) }

QUICK    <- identical(Sys.getenv("SLC_L0_QUICK", "0"), "1")
CHUNK    <- as.integer(Sys.getenv("SLC_L0_CHUNK", "50000"))
MAX_NA   <- 5L
TSS_MINN <- 10L
FDR_CUT  <- 0.05
EFF_FLOOR <- 0.05

rule("L0 before/after composition-adjustment contrast")
log("DATA_DIR = ", DATA_DIR)
log("RES_DIR  = ", RES_DIR)
log(sprintf("mode = %s ; chunk = %d", if (QUICK) "QUICK (smoke test)" else "FULL", CHUNK))

# -----------------------------------------------------------------------------
# 1. Common utilities (same footing as S00_config.R; implemented here self-containedly for standalone running)
# -----------------------------------------------------------------------------
EPS_BETA <- 1e-6
beta2m <- function(b) { b <- pmin(pmax(b, EPS_BETA), 1 - EPS_BETA); log2(b / (1 - b)) }

qr_prep <- function(X) {
  q <- qr(X)
  Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  list(Q = Q, rank = q$rank)
}
qr_rss <- function(pr, Y) colSums((Y - pr$Q %*% crossprod(pr$Q, Y))^2)

add_block <- function(X, M, tol = 1e-8) {
  M <- as.matrix(M); r0 <- qr(X, tol = tol)$rank; Xc <- X; kept <- logical(ncol(M))
  for (j in seq_len(ncol(M))) {
    Xn <- cbind(Xc, M[, j, drop = FALSE])
    if (qr(Xn, tol = tol)$rank > r0) { Xc <- Xn; r0 <- r0 + 1L; kept[j] <- TRUE }
  }
  list(X = Xc, keep = kept)
}

usable_vars <- function(df, vars, max_na = 0.20) {
  keep <- intersect(vars, names(df))
  drop <- keep[vapply(keep, function(v) {
    na <- mean(is.na(df[[v]]))
    lv <- if (is.factor(df[[v]]) || is.character(df[[v]]))
      length(unique(stats::na.omit(df[[v]]))) >= 2L else TRUE
    (na > max_na) || !lv
  }, logical(1))]
  setdiff(keep, drop)
}

make_X <- function(df, vars) {
  if (!length(vars)) return(matrix(1, nrow = nrow(df), dimnames = list(NULL, "(Intercept)")))
  X <- stats::model.matrix(~ ., data = df[, vars, drop = FALSE])
  q <- qr(X)
  if (q$rank < ncol(X)) {
    log(sprintf("  collinear dropped: %s",
                paste(colnames(X)[setdiff(seq_len(ncol(X)), q$pivot[seq_len(q$rank)])], collapse = ", ")))
    X <- X[, q$pivot[seq_len(q$rank)], drop = FALSE]
  }
  X
}

tss_matrix <- function(cl, min_n) {
  t1 <- as.character(cl$tss); tb <- table(t1)
  t2 <- ifelse(t1 %in% names(tb)[tb >= min_n], t1, "other")
  M <- stats::model.matrix(~ factor(t2))[, -1, drop = FALSE]
  colnames(M) <- paste0("tss", seq_len(ncol(M)))
  M
}

# -----------------------------------------------------------------------------
# 2. Read data and attrition (strictly reproducing the LUAD stratification of S04b_status.R)
# -----------------------------------------------------------------------------
rule("1/6 data and attrition")
clin <- readRDS(file.path(DATA_DIR, "clinical_clean.rds"))
beta <- readRDS(file.path(DATA_DIR, "beta_clean.rds"))
if (!is.matrix(beta)) beta <- as.matrix(beta)
stopifnot(identical(colnames(beta), clin$sample_id))
log(sprintf("input matrix: %d CpG x %d samples", nrow(beta), ncol(beta)))

ss <- tolower(trimws(as.character(clin$smoke_status)))
ss[!ss %in% c("never", "former", "current")] <- NA_character_
grp_all <- factor(ss, levels = c("never", "former", "current"))

COVARS <- c("age", "sex", "stage", "histology", "purity",
            "cp_basal", "cp_ciliated", "cp_fibro", "cp_endo",
            "cp_immune", "cp_neutro")
CV <- usable_vars(clin, COVARS)
log(sprintf("usable covariates in the full cohort: %s", paste(CV, collapse = ", ")))

keep <- !is.na(grp_all) & stats::complete.cases(clin[, CV, drop = FALSE])
clin_all <- clin[keep, , drop = FALSE]
grp_all <- droplevels(grp_all[keep])
beta <- beta[, clin_all$sample_id, drop = FALSE]
log(sprintf("full-cohort attrition: n=%d", nrow(clin_all)))

# Probe filtering (keep_main) + missingness handling (>5 dropped, remaining values imputed with the row mean)
# ★ order matters ★
#   S04b performs missingness filtering and row-mean imputation on the FULL COHORT before stratifying to LUAD.
#   Filtering after stratification would drop 14,077 fewer CpGs (291,457 instead of 277,380),
#   making comparison with the main model impossible. Missingness rates must be computed on the complete-covariate cohort.
f_ann <- file.path(DATA_DIR, "probe_annotation.csv")
if (!file.exists(f_ann)) stop("probe_annotation.csv missing; please run S03 first")
ann <- utils::read.csv(f_ann, stringsAsFactors = FALSE,
                       colClasses = c(cpg = "character"))
keep_cg <- ann$cpg[as.logical(ann$keep_main)]
hit <- intersect(keep_cg, rownames(beta))
beta <- beta[hit, , drop = FALSE]
log(sprintf("probe QC: %d CpG", nrow(beta)))

na_cnt <- as.integer(rowSums(is.na(beta)))
beta <- beta[na_cnt <= MAX_NA, , drop = FALSE]
na_cnt <- na_cnt[na_cnt <= MAX_NA]
if (sum(na_cnt > 0)) {
  rm_ <- rowMeans(beta, na.rm = TRUE)
  pos <- which(is.na(beta), arr.ind = TRUE)
  if (nrow(pos)) beta[pos] <- rm_[pos[, 1]]
}
stopifnot(!anyNA(beta))
log(sprintf("missingness: final %d CpG", nrow(beta)))
if (nrow(beta) != 277380L) log("!! expected 277,380 CpGs, got a different number; please check probe QC")

# Stratification: take columns from the QC'd matrix
is_luad <- toupper(trimws(as.character(clin_all$histology))) == "LUAD"
clin <- clin_all[is_luad, , drop = FALSE]
grp  <- droplevels(grp_all[is_luad])
beta <- beta[, clin$sample_id, drop = FALSE]
log(sprintf("LUAD stratum: n=%d (%s)", nrow(clin),
            paste(sprintf("%s=%d", levels(grp), as.integer(table(grp))), collapse = " ")))
if (nrow(clin) != 421L) log("!! expected 421 samples, got a different number; please check upstream S02 output")
invisible(gc())

cpg_all <- rownames(beta)
if (QUICK) {
  n_take <- min(20000L, length(cpg_all))
  cpg_use <- cpg_all[seq_len(n_take)]
  beta <- beta[cpg_use, , drop = FALSE]
  log(sprintf("QUICK mode: retaining only the first %d CpGs", n_take))
}
cpg_use <- rownames(beta)

# Group means (beta scale) and Δβ (three-level range, same definition as in the present paper)
bsub <- beta
mg <- function(lv) { ii <- which(grp == lv); rowMeans(bsub[, ii, drop = FALSE]) }
m_n <- mg("never"); m_f <- mg("former"); m_c <- mg("current")
delta_beta <- pmax(m_n, m_f, m_c) - pmin(m_n, m_f, m_c)

Yt <- t(beta2m(beta))                      # n x CpG, M scale
stopifnot(identical(colnames(Yt), cpg_use))
rm(bsub, beta); invisible(gc())
log(sprintf("modelling scale: M-value, %d x %d", nrow(Yt), ncol(Yt)))

# -----------------------------------------------------------------------------
# 3. Design matrices: unadj and adj differ only in the composition fractions; everything else is identical
# -----------------------------------------------------------------------------
rule("2/6 design matrices")
CV_L <- usable_vars(clin, CV)
log(sprintf("usable covariates within LUAD: %s", paste(CV_L, collapse = ", ")))

# Consistent with the actual footing of S04b_status.R: cp_epi is absent from COVARS;
# cp_fibro + cp_immune + cp_neutro are used; the three main fractions are closed, so cp_epi is collinear with them,
# adding it does not change the column space but does change column names and rank diagnostics, so it is excluded.
COMP <- c("cp_fibro", "cp_immune", "cp_neutro")
COMP <- intersect(COMP, names(clin))
BASE_VARS <- setdiff(CV_L, COMP)
log(sprintf("base covariates: %s", paste(BASE_VARS, collapse = ", ")))
log(sprintf("composition covariates: %s", paste(COMP, collapse = ", ")))

Xbase <- make_X(clin, BASE_VARS)
Ts <- tss_matrix(clin, TSS_MINN)
Xbase <- add_block(Xbase, Ts)$X
log(sprintf("TSS: %d centre columns entered the model", ncol(Ts)))

Xadj <- add_block(Xbase, make_X(clin, COMP)[, -1, drop = FALSE])$X
# make_X includes an intercept; the intercept column is dropped when appending to avoid duplication

G <- stats::model.matrix(~ grp)[, -1, drop = FALSE]
colnames(G) <- c("vs_former", "vs_current")

X0_un <- Xbase;              X1_un <- add_block(Xbase, G)$X
X0_ad <- Xadj;               X1_ad <- add_block(Xadj,  G)$X
for (nm in c("X0_un", "X1_un", "X0_ad", "X1_ad")) {
  X <- get(nm)
  stopifnot(qr(X)$rank == ncol(X), all(nzchar(colnames(X))))
}
log(sprintf("rank: unadj null=%d full=%d ; adj null=%d full=%d",
            ncol(X0_un), ncol(X1_un), ncol(X0_ad), ncol(X1_ad)))

# -----------------------------------------------------------------------------
# 4. Genome-wide 2-df F tests (chunked to control memory)
# -----------------------------------------------------------------------------
fit_one <- function(tag, X0, X1) {
  rule(sprintf("3/6 fitting: %s", tag))
  pr0 <- qr_prep(X0); pr1 <- qr_prep(X1)
  dgrp <- pr1$rank - pr0$rank
  dres <- nrow(Yt) - pr1$rank
  stopifnot(dgrp == 2L, dres > 10)
  XtXinv <- solve(crossprod(X1))
  i_f <- match("vs_former", colnames(X1)); i_c <- match("vs_current", colnames(X1))
  q1 <- qr(X1)
  idx <- split(seq_len(ncol(Yt)), ceiling(seq_len(ncol(Yt)) / CHUNK))
  out <- vector("list", length(idx))
  for (bi in seq_along(idx)) {
    cols <- idx[[bi]]
    Y <- Yt[, cols, drop = FALSE]
    r0 <- qr_rss(pr0, Y); r1 <- qr_rss(pr1, Y); r1[r1 <= 0] <- NA_real_
    Fst <- ((r0 - r1) / dgrp) / (r1 / dres)
    cf <- qr.coef(q1, Y)
    s2 <- r1 / dres
    b_f <- cf[i_f, ]; b_c <- cf[i_c, ]
    se_f <- sqrt(XtXinv[i_f, i_f] * s2); se_c <- sqrt(XtXinv[i_c, i_c] * s2)
    out[[bi]] <- data.frame(
      cpg = colnames(Y),
      F = as.numeric(Fst),
      P = as.numeric(stats::pf(Fst, dgrp, dres, lower.tail = FALSE)),
      b_former_vs_never = as.numeric(b_f),
      b_current_vs_never = as.numeric(b_c),
      P_former_vs_never = 2 * stats::pt(-abs(b_f / se_f), dres),
      P_current_vs_never = 2 * stats::pt(-abs(b_c / se_c), dres),
      stringsAsFactors = FALSE)
    if (bi %% 2 == 0 || bi == length(idx)) log(sprintf("  %-6s %d/%d chunk", tag, bi, length(idx)))
  }
  dm <- do.call(rbind, out)
  dm$FDR <- stats::p.adjust(dm$P, method = "BH")
  dm$delta_beta <- delta_beta[match(dm$cpg, cpg_use)]
  j <- match(dm$cpg, cpg_use)
  dm$mean_never <- m_n[j]; dm$mean_former <- m_f[j]; dm$mean_current <- m_c[j]
  dm$db_signed <- (m_c[j] * sum(grp == "current") + m_f[j] * sum(grp == "former")) /
                  sum(grp != "never") - m_n[j]
  dm$direction <- ifelse(dm$db_signed < 0, "hypo_in_ever", "hyper_in_ever")
  lambda <- median(stats::qchisq(1 - dm$P, df = dgrp), na.rm = TRUE) /
            stats::qchisq(0.5, df = dgrp)
  n_fdr  <- sum(dm$FDR < FDR_CUT, na.rm = TRUE)
  n_dual <- sum(dm$FDR < FDR_CUT & dm$delta_beta >= EFF_FLOOR, na.rm = TRUE)
  log(sprintf("  %-6s FDR<%.2f = %d ; dual criterion = %d ; lambda = %.3f ; minP = %.3g",
              tag, FDR_CUT, n_fdr, n_dual, lambda, min(dm$P, na.rm = TRUE)))
  list(tab = dm, n_fdr = n_fdr, n_dual = n_dual, lambda = lambda,
       dgrp = dgrp, dres = dres, rank0 = pr0$rank, rank1 = pr1$rank)
}

un <- fit_one("unadj", X0_un, X1_un)
ad <- fit_one("adj",   X0_ad, X1_ad)

# -----------------------------------------------------------------------------
# 5. Contrast tables
# -----------------------------------------------------------------------------
rule("4/6 before/after composition-adjustment contrast")
stopifnot(identical(un$tab$cpg, ad$tab$cpg))
cpg <- un$tab$cpg
U <- un$tab; A <- ad$tab

dual_u <- U$FDR < FDR_CUT & U$delta_beta >= EFF_FLOOR
dual_a <- A$FDR < FDR_CUT & A$delta_beta >= EFF_FLOOR
dual_u[is.na(dual_u)] <- FALSE; dual_a[is.na(dual_a)] <- FALSE

ov <- data.frame(
  set = c("unadj_only", "both", "adj_only", "neither"),
  n = c(sum(dual_u & !dual_a), sum(dual_u & dual_a),
        sum(!dual_u & dual_a), sum(!dual_u & !dual_a)),
  stringsAsFactors = FALSE)
log("dual-criterion overlap, 2x2 cross-tabulation:")
for (i in seq_len(nrow(ov))) log(sprintf("  %-12s %7d", ov$set[i], ov$n[i]))
lost <- ov$n[1] / max(sum(dual_u), 1)
log(sprintf("proportion gained without adjustment / lost after adjustment: %.1f%%", 100 * lost))

cmp <- data.frame(
  cpg = cpg,
  delta_beta = U$delta_beta,
  P_unadj = U$P, FDR_unadj = U$FDR, F_unadj = U$F,
  P_adj = A$P, FDR_adj = A$FDR, F_adj = A$F,
  b_ever_unadj = U$b_current_vs_never,
  b_ever_adj = A$b_current_vs_never,
  coef_retention_pct = 100 * A$b_current_vs_never / U$b_current_vs_never,
  dual_unadj = dual_u, dual_adj = dual_a,
  direction = U$direction,
  stringsAsFactors = FALSE)
utils::write.csv(cmp, file.path(RES_DIR, "l0_comp_adj_cpg.csv"), row.names = FALSE)
utils::write.csv(ov,  file.path(RES_DIR, "l0_comp_adj_overlap.csv"), row.names = FALSE)

summ <- data.frame(
  model = c("unadj", "adj"),
  n_samples = c(nrow(Yt), nrow(Yt)),
  n_cpg = c(ncol(Yt), ncol(Yt)),
  rank_full = c(un$rank1, ad$rank1),
  df_resid = c(un$dres, ad$dres),
  n_FDR = c(un$n_fdr, ad$n_fdr),
  n_dual = c(un$n_dual, ad$n_dual),
  lambda = c(un$lambda, ad$lambda),
  median_delta_beta = c(median(U$delta_beta), median(A$delta_beta)),
  median_abs_b_ever = c(median(abs(U$b_current_vs_never), na.rm = TRUE),
                        median(abs(A$b_current_vs_never), na.rm = TRUE)),
  stringsAsFactors = FALSE)
summ$n_dual_change_pct <- c(NA, 100 * (summ$n_dual[2] - summ$n_dual[1]) / max(summ$n_dual[1], 1))
utils::write.csv(summ, file.path(RES_DIR, "l0_comp_adj_summary.csv"), row.names = FALSE)
log("summary:"); print(summ, row.names = FALSE)

# -----------------------------------------------------------------------------
# 6. Cross-check against the published main-model results
# -----------------------------------------------------------------------------
rule("5/6 cross-check against published model")
f_ref <- file.path(RES_DIR, "smoke_assoc_cpg_LUAD.csv")
if (identical(Sys.getenv("SLC_L0_SKIP_REF"), "1")) {
  log("skipped as requested by SLC_L0_SKIP_REF=1")
} else if (file.exists(f_ref) && !QUICK) {
  ref <- utils::read.csv(f_ref, stringsAsFactors = FALSE, colClasses = c(cpg = "character"))
  j <- match(cpg, ref$cpg)
  ok <- !is.na(j)
  dP <- max(abs(log10(A$P[ok]) - log10(ref$P_status[j[ok]])), na.rm = TRUE)
  rP <- cor(log10(A$P[ok]), log10(ref$P_status[j[ok]]), use = "complete.obs")
  n_ref <- sum(ref$FDR_status < FDR_CUT & ref$delta_beta >= EFF_FLOOR, na.rm = TRUE)
  log(sprintf("reference file: %s", basename(f_ref)))
  log(sprintf("  matched CpGs %d ; log10(P) correlation r = %.6f ; maximum absolute difference = %.4g", sum(ok), rP, dP))
  log(sprintf("  reference dual hits = %d ; adj dual hits in this script = %d ; %s",
              n_ref, ad$n_dual, ifelse(n_ref == ad$n_dual, "PASS", "CHECK (definitions may differ)")))
  if (rP < 0.999) log("  !! adj model P values are not fully aligned with the main model; please check covariate/TSS definitions")
} else {
  log(if (QUICK) "QUICK mode: full cross-check skipped" else "smoke_assoc_cpg_LUAD.csv not found; cross-check skipped")
}

# Optional: cross-check of CellDMC cell-type-specific results (rds available, zero cost)
f_cd <- file.path(RES_DIR, "celldmc_coef_ever_vs_never.rds")
if (file.exists(f_cd)) {
  cd <- readRDS(f_cd)
  log(sprintf("CellDMC results: %d rows, columns = %s", nrow(cd), paste(names(cd), collapse = ", ")))
  if (all(c("celltype", "adjP") %in% names(cd))) {
    tab <- data.frame(celltype = sort(unique(cd$celltype)),
                      n_sig = as.integer(tapply(cd$adjP < 0.05, cd$celltype, sum, na.rm = TRUE)),
                      stringsAsFactors = FALSE)
    utils::write.csv(tab, file.path(RES_DIR, "l0_comp_adj_celldmc.csv"), row.names = FALSE)
    log("exported the number of significant CellDMC CpGs per cell compartment (for the partial-attribution discussion)")
  }
} else log("CellDMC rds not found; skipped")

# Optional negative control: Zheng 2018-style CpGs with equal epithelial/immune baseline
f_neg <- Sys.getenv("SLC_NEGCTRL_CSV")
if (nzchar(f_neg) && file.exists(f_neg)) {
  ng <- utils::read.csv(f_neg, stringsAsFactors = FALSE, colClasses = c(cpg = "character"))
  sel <- ng$cpg[abs(ng$beta_epi - ng$beta_immune) < 0.05]
  ii <- match(intersect(sel, cpg), cpg)
  nctrl <- data.frame(
    set = c("negative_control", "all_cpg"),
    n = c(length(ii), length(cpg)),
    n_dual_unadj = c(sum(dual_u[ii]), sum(dual_u)),
    n_dual_adj = c(sum(dual_a[ii]), sum(dual_a)),
    median_abs_coef_change = c(median(abs(cmp$coef_retention_pct[ii] - 100), na.rm = TRUE),
                                median(abs(cmp$coef_retention_pct - 100), na.rm = TRUE)),
    stringsAsFactors = FALSE)
  utils::write.csv(nctrl, file.path(RES_DIR, "l0_comp_adj_negctrl.csv"), row.names = FALSE)
  log(sprintf("exported %d negative-control CpGs; if their hit counts change systematically with adjustment, this supports composition-driven effects", length(ii)))
} else {
  log("SLC_NEGCTRL_CSV not provided; negative control skipped (can be generated from GSE35069 purified blood cells + ENCODE GSE40699 epithelial cell lines)")
}

rule(sprintf("done in %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
log("outputs: l0_comp_adj_{summary,overlap,cpg}[,negctrl,celldmc].csv")