#!/usr/bin/env Rscript
# =============================================================================
# Script : L1_freeman2016_reanalysis.R
# Purpose: reconcile the present results with the conflicting evidence in the literature.
#                 Freeman et al., Oncotarget 2016;7(43):69579-69591
#                 (doi:10.18632/oncotarget.11831, PMID 27602958, PMC5342499)
#                 performed an EWAS using log(pack-years) in 511 TCGA NSCLC tumours,
#                 reporting 263 discovery CpGs at FDR<0.05, 98 internally validated and 5 externally validated CpGs.
#                 The present paper asks, on the same TCGA data, where the differences come from:
#                   (1) a reproduction of the 511-sample two-stage discovery/validation footing;
#                   (2) a 10-step specification ladder that progressively replaces the 2017 footing with the present-paper footing,
#                       reporting at each step the FDR hit count, dual-criterion hit count, lambda,
#                       overlap with the 7,446-CpG status set of the present paper, and the behaviour of the five Freeman CpGs.
#
# Reuse : verbatim reuse of the beta2m / qr_prep / qr_rss footing from S00_config.R,
#                the full-cohort QC order of L0_composition_adjustment.R and its add_block /
#                make_X / tss_matrix, and the dbeta_per10 and dual criterion of F3_dose_null.R.
#                A self-contained implementation is used so the script runs independently both in delivery package A and in the source project package.
#
# Input : 01_data/processed/beta_clean.rds          (CpG x sample)
#                01_data/processed/clinical_clean.rds      (828 samples, LUAD+LUSC)
#                01_data/processed/probe_annotation.csv    (keep_main)
#                03_results/smoke_assoc_cpg_LUAD.csv       (optional, 7,446 status set)
#
# Output: l1_freeman2016_ladder.csv     specification ladder summary (main deliverable)
#                l1_freeman2016_five_cpg.csv  behaviour of the five Freeman CpGs under each specification
#                l1_freeman2016_twostage.csv  511-sample two-stage reproduction vs the 263/98 of 2017
#                l1_freeman2016_cpg.csv       per-CpG P / FDR / coefficients (reproducible)
#                l1_freeman2016_run_info.txt  run environment and QC log
#
# Run   :
#   env -u LC_ALL -u LC_CTYPE -u LANG -u LC_COLLATE \
#     Rscript L1_freeman2016_reanalysis.R
#   Delivery package A requires an explicit data directory (large matrices are not copied into the package):
#     SLC_DATA_DIR="/path/to/01_data/processed" \
#     SLC_RES_DIR="/path/to/03_results" Rscript L1_freeman2016_reanalysis.R
#
# Env (all optional):
#   SLC_WB_ROOT       workspace root directory
#   SLC_DATA_DIR      directory containing beta_clean.rds
#   SLC_RES_DIR       output directory for results
#   SLC_L1_CHUNK      CpGs per chunk (default 20000)
#   SLC_L1_SAVE_CPG=0 skip the large per-CpG table
#   SLC_L1_QUICK=1    run only the first 20,000 CpGs (pipeline smoke test, no conclusions)
#
# Depends: base R + stats + utils only (runs in a bare R installation)
# -----------------------------------------------------------------------------
# Interpretation guide (read as follows; do not over-interpret):
#   * This script implements a specification ladder, not a replication study of 2017 and not a causal decomposition.
#   * A change in hit count can be attributed only to the single design element changed at that step, provided everything else is held fixed;
#     therefore all specifications share the same 277,380 CpGs, the same M-value matrix and the same missing-value imputation.
#   * race / EGFR / KRAS from 2017 are unavailable in this dataset, and are uniformly replaced by stage;
#     the 2017 ComBat batch correction and low-variance filtering were not reproduced; the differences are documented in the comparison table.
#   * The GSE56044 beta matrix is not included in the present paper, so its external validation cannot be reproduced; the official GEO annotation table was checked:
#     smoking is coded in only three categories, with no continuous pack-years; the five ordinal dose-trend tests in Table 2 of the original paper
#     (P = 0.097-0.585) are all non-significant, and this script does not treat them as dose evidence.
# =============================================================================

options(stringsAsFactors = FALSE, warn = 1)
t_start <- Sys.time()
log <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"),
                                 paste0(..., collapse = "")), sep = "")
rule <- function(txt = "") { log(strrep("-", 70)); if (nzchar(txt)) log(txt) }

# -----------------------------------------------------------------------------
# 0. Path resolution (does not rely on a --file= containing Chinese characters)
# -----------------------------------------------------------------------------
.args <- commandArgs(trailingOnly = FALSE)
.f <- grep("^--file=", .args, value = TRUE)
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
# results in <PROJ_ROOT>/03_results. No external SRC_PKG is required.
SRC_PKG <- ""

DATA_DIR <- pick_dir(c(
  Sys.getenv("SLC_DATA_DIR"),
  file.path(script_dir, "..", "01_data", "processed"),
  file.path(getwd(), "01_data", "processed")
), must_have = "beta_clean.rds")
if (!nzchar(DATA_DIR)) stop("beta_clean.rds not found; please set SLC_DATA_DIR", call. = FALSE)

RES_DIR <- pick_dir(c(
  Sys.getenv("SLC_RES_DIR"),
  file.path(script_dir, "..", "03_results"),
  file.path(getwd(), "03_results")
))
if (!nzchar(RES_DIR)) {
  RES_DIR <- file.path(getwd(), "l1_results")
  dir.create(RES_DIR, recursive = TRUE, showWarnings = FALSE)
}

STATUS_F <- pick_dir(c(Sys.getenv("SLC_STATUS_FILE"), RES_DIR),
                     must_have = "smoke_assoc_cpg_LUAD.csv")
STATUS_F <- if (nzchar(STATUS_F)) file.path(STATUS_F, "smoke_assoc_cpg_LUAD.csv") else ""

CHUNK   <- as.integer(Sys.getenv("SLC_L1_CHUNK", "20000"))
QUICK   <- identical(Sys.getenv("SLC_L1_QUICK", "0"), "1")
SAVECPG <- !identical(Sys.getenv("SLC_L1_SAVE_CPG", "1"), "0")
FDR_CUT <- 0.05
DB_CUT  <- 0.05
MAX_NA  <- 5L
TSS_MINN <- 10L
SEED    <- 20261120L

rule("L1 / Freeman 2016 reanalysis and specification ladder")
log("DATA_DIR = ", DATA_DIR)
log("RES_DIR  = ", RES_DIR)
log(sprintf("chunk=%d  quick=%s  save_cpg=%s", CHUNK, QUICK, SAVECPG))

# -----------------------------------------------------------------------------
# 1. Utilities (same footing as S00_config.R / L0 / F3)
# -----------------------------------------------------------------------------
EPS_BETA <- 1e-6
beta2m <- function(b) { b <- pmin(pmax(b, EPS_BETA), 1 - EPS_BETA); log2(b / (1 - b)) }

qr_prep <- function(X) {
  q <- qr(X); Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  list(Q = Q, rank = q$rank)
}
rss_proj <- function(pr, Y) colSums((Y - pr$Q %*% crossprod(pr$Q, Y))^2)

add_block <- function(X, M, tol = 1e-8) {
  M <- as.matrix(M); r0 <- qr(X, tol = tol)$rank; Xc <- X; kept <- logical(ncol(M))
  for (j in seq_len(ncol(M))) {
    Xn <- cbind(Xc, M[, j, drop = FALSE])
    if (qr(Xn, tol = tol)$rank > r0) { Xc <- Xn; r0 <- r0 + 1L; kept[j] <- TRUE }
  }
  list(X = Xc, keep = kept)
}

make_X <- function(df, vars) {
  if (!length(vars)) return(matrix(1, nrow = nrow(df), dimnames = list(NULL, "(Intercept)")))
  X <- stats::model.matrix(~ ., data = df[, vars, drop = FALSE])
  q <- qr(X)
  if (q$rank < ncol(X)) X <- X[, q$pivot[seq_len(q$rank)], drop = FALSE]
  X
}

tss_matrix <- function(cl, min_n) {
  t1 <- as.character(cl$tss); tb <- table(t1)
  t2 <- ifelse(t1 %in% names(tb)[tb >= min_n], t1, "other")
  M <- stats::model.matrix(~ factor(t2))[, -1, drop = FALSE]
  colnames(M) <- paste0("tss", seq_len(ncol(M))); M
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

# -----------------------------------------------------------------------------
# 2. Read data and full-cohort QC (strictly reproducing L0 / S04b: cohort-wide QC before stratification)
# -----------------------------------------------------------------------------
rule("1/5 data and attrition")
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
keep <- !is.na(grp_all) & stats::complete.cases(clin[, CV, drop = FALSE])
clin_all <- clin[keep, , drop = FALSE]
grp_all  <- droplevels(grp_all[keep])
beta <- beta[, clin_all$sample_id, drop = FALSE]
log(sprintf("full-cohort attrition: n=%d (LUAD %d / LUSC %d)", nrow(clin_all),
            sum(clin_all$histology == "LUAD"), sum(clin_all$histology == "LUSC")))

f_ann <- file.path(DATA_DIR, "probe_annotation.csv")
if (!file.exists(f_ann)) stop("probe_annotation.csv missing")
ann <- utils::read.csv(f_ann, stringsAsFactors = FALSE,
                       colClasses = c(cpg = "character"))
hit <- intersect(ann$cpg[as.logical(ann$keep_main)], rownames(beta))
beta <- beta[hit, , drop = FALSE]
log(sprintf("probe filtering keep_main: %d CpG", nrow(beta)))

na_cnt <- as.integer(rowSums(is.na(beta)))
beta <- beta[na_cnt <= MAX_NA, , drop = FALSE]
na_cnt <- na_cnt[na_cnt <= MAX_NA]
if (sum(na_cnt > 0)) {
  rm_ <- rowMeans(beta, na.rm = TRUE)
  pos <- which(is.na(beta), arr.ind = TRUE)
  if (nrow(pos)) beta[pos] <- rm_[pos[, 1]]
}
stopifnot(!anyNA(beta))
log(sprintf("missingness handling: final %d CpG", nrow(beta)))
if (QUICK) {
  beta <- beta[seq_len(min(20000L, nrow(beta))), , drop = FALSE]
  log(sprintf("QUICK: retaining only %d CpGs (no conclusions)", nrow(beta)))
}
cpg_all <- rownames(beta)
log(sprintf("constructed M-value matrix: %d x %d", ncol(beta), nrow(beta)))
Yt <- t(beta2m(beta))                       # sample x CpG
stopifnot(identical(colnames(Yt), cpg_all))
rm(beta); invisible(gc())

# Present-paper 7,446-CpG status set (positive control)
STATUS_SET <- character(0)
if (nzchar(STATUS_F) && file.exists(STATUS_F)) {
  log("reading status set: ", STATUS_F)
  if (suppressWarnings(requireNamespace("data.table", quietly = TRUE))) {
    st <- data.table::fread(STATUS_F, select = c("cpg", "FDR_status", "delta_beta"),
                            showProgress = FALSE, data.table = FALSE)
  } else {
    st <- utils::read.csv(STATUS_F, stringsAsFactors = FALSE,
                          colClasses = c(cpg = "character",
                                         FDR_status = "numeric",
                                         delta_beta = "numeric"))
  }
  STATUS_SET <- as.character(st$cpg[st$FDR_status < FDR_CUT &
                                     abs(st$delta_beta) >= DB_CUT])
  log(sprintf("status set dual hits: %d", length(STATUS_SET)))
  rm(st); invisible(gc())
} else {
  log("!! smoke_assoc_cpg_LUAD.csv not found: overlap columns will be NA")
}

FIVE <- c("cg25771041", "cg11875268", "cg16200496", "cg22515201", "cg24823993")
log(sprintf("Freeman five CpGs present in this probe set: %d/5", sum(FIVE %in% cpg_all)))

# -----------------------------------------------------------------------------
# 3. Specification ladder definition: only one design element changes at each step
# -----------------------------------------------------------------------------
rule("2/5 specification ladder")
py   <- as.numeric(clin_all$pack_year)
hist <- as.character(clin_all$histology)
ever <- !is.na(grp_all) & grp_all != "never"
has_py <- !is.na(py)
ok_py  <- has_py & py > 0

mk <- function(id, label, rows, dose, base, comp = FALSE, tss = FALSE,
               winsor = FALSE, dual = FALSE, lin = FALSE, note = "") {
  list(id = id, label = label, rows = rows, dose = dose, base = base,
       comp = comp, tss = tss, winsor = winsor, dual = dual,
       lin = lin, note = note)
}
pooled_all  <- which(has_py)
pooled_ever <- which(has_py & ok_py & ever)
luad_all    <- which(has_py & hist == "LUAD")
luad_ever   <- which(has_py & ok_py & ever & hist == "LUAD")

# The winsorisation threshold must be computed on the "present-paper dose subset of 299 LUAD ever-smokers",
# otherwise LUSC and never smokers would be mixed in, giving 102.2 pack-years / 30 samples, inconsistent with the 13 reported in the main text.
cap95 <- unname(stats::quantile(py[luad_ever], 0.95, na.rm = TRUE))
py_w  <- pmin(py, cap95)
log(sprintf("95%% winsorisation threshold (299 LUAD ever-smokers) = %.1f pack-years; %d samples in this subset affected",
            cap95, sum(py[luad_ever] > cap95)))

COMP <- intersect(c("cp_fibro", "cp_immune", "cp_neutro"), names(clin_all))
BASE_POOLED <- c("age", "sex", "stage", "histology")
BASE_LUAD   <- c("age", "sex", "stage")
D_LOG  <- log1p(py)                       # 2017: log(pack-years); +1 allows never smokers to be included
D_LIN  <- py                              # present paper: linear pack-years
D_LINW <- py_w                            # linear after winsorisation
set.seed(SEED)
D_PERM <- D_LOG
D_PERM[pooled_all] <- sample(D_LOG[pooled_all])   # permuted negative control

SPECS <- list(
  mk("S0_pooled_all",   "2017-like: LUAD+LUSC, never included, log dose, FDR only",
     pooled_all,  D_LOG,  BASE_POOLED, note = "no composition / no TSS / no winsorisation / FDR criterion only"),
  mk("S0b_no_stage",    "2017 covariate set (age+sex+histology, no stage)",
     pooled_all,  D_LOG,  c("age", "sex", "histology"),
     note = "2017 age+sex+race+cell-type approximated with available variables"),
  mk("S1_pooled_ever",  "Drop never smokers (state vs dose separation)",
     pooled_ever, D_LOG,  BASE_POOLED, note = "ever smokers only and pack-year>0"),
  mk("S2_luad_all",     "Restrict to LUAD histology",
     luad_all,    D_LOG,  BASE_LUAD,   note = "2017 reported a stronger association in LUSC"),
  mk("S3_luad_ever",    "LUAD + ever only",
     luad_ever,   D_LOG,  BASE_LUAD),
  mk("S4_linear",       "Linear pack-years instead of log",
     luad_ever,   D_LIN,  BASE_LUAD, lin = TRUE),
  mk("S5_composition",  "+ three EpiDISH composition fractions",
     luad_ever,   D_LIN,  BASE_LUAD, comp = TRUE, lin = TRUE),
  mk("S6_tss",          "+ sequencing-centre fixed effects",
     luad_ever,   D_LIN,  BASE_LUAD, comp = TRUE, tss = TRUE, lin = TRUE),
  mk("S7_winsor",       "+ winsorise extreme self-reported pack-years (95th pct)",
     luad_ever,   D_LINW, BASE_LUAD, comp = TRUE, tss = TRUE, winsor = TRUE, lin = TRUE),
  mk("S8_dual",         "+ effect-size floor |dbeta/10py| >= 0.05 (= present paper)",
     luad_ever,   D_LINW, BASE_LUAD, comp = TRUE, tss = TRUE, winsor = TRUE,
     dual = TRUE, lin = TRUE, note = "present-paper F3 continuous-dose footing"),
  mk("P0_perm",         "NEGATIVE CONTROL: dose permuted across pooled cohort",
     pooled_all,  D_PERM, BASE_POOLED,
     note = "permuted dose, testing whether the high lambda of S0 is merely a model-calibration issue")
)
for (s in SPECS) log(sprintf("  %-16s n=%3d  %s", s$id, length(s$rows), s$label))

# -----------------------------------------------------------------------------
# 4. Scans: one chunked pass per specification, extracting RSS0 / RSS1 / coefficients / means
# -----------------------------------------------------------------------------
rule("3/5 genome-wide scans")
chunks <- unname(split(seq_len(ncol(Yt)), ceiling(seq_len(ncol(Yt)) / CHUNK)))

scan_spec <- function(s) {
  cl <- clin_all[s$rows, , drop = FALSE]
  dv <- s$dose[s$rows]
  stopifnot(all(is.finite(dv)))
  X0 <- make_X(cl, s$base)
  if (s$comp) X0 <- add_block(X0, as.matrix(cl[, COMP, drop = FALSE]))$X
  if (s$tss)  X0 <- add_block(X0, tss_matrix(cl, TSS_MINN))$X
  X1 <- add_block(X0, matrix(dv, ncol = 1, dimnames = list(NULL, "dose")))$X
  rk0 <- qr(X0)$rank; rk1 <- qr(X1)$rank
  if (rk1 - rk0 != 1L) stop(s$id, ": dose term not entered into the model (collinear)")
  dfres <- length(s$rows) - rk1
  pr0 <- qr_prep(X0); pr1 <- qr_prep(X1)
  q1  <- qr(X1); j <- match("dose", colnames(X1))
  m <- ncol(Yt)
  r0 <- r1 <- b <- mb <- numeric(m)
  for (cc in chunks) {
    Yc <- Yt[s$rows, cc, drop = FALSE]
    r0[cc] <- rss_proj(pr0, Yc)
    r1[cc] <- rss_proj(pr1, Yc)
    b[cc]  <- qr.coef(q1, Yc)[j, ]
    mb[cc] <- colMeans(Yc)
  }
  Fv <- ((r0 - r1) / (rk1 - rk0)) / (r1 / dfres)
  P  <- stats::pf(Fv, rk1 - rk0, dfres, lower.tail = FALSE)
  FDR <- stats::p.adjust(P, "BH")
  db10 <- stats::plogis(mb + 5 * b) - stats::plogis(mb - 5 * b)
  # |Delta beta| / 10 pack-years is meaningful only when the dose is linear in pack-years.
  # In log(pack-year+1) specifications, b is per log unit; applying ±5*b would inflate the effect
  # by tens of fold, producing spurious "effect-size floor reached" calls. db10 is set to NA in these specifications.
  if (!s$lin) db10 <- rep(NA_real_, m)
  lam <- stats::median(stats::qchisq(1 - P, df = 1), na.rm = TRUE) /
         stats::qchisq(0.5, df = 1)
  list(P = P, FDR = FDR, b = b, db10 = db10, lambda = lam,
       n = length(s$rows), rank0 = rk0, rank1 = rk1, dfres = dfres)
}

RES <- list()
for (s in SPECS) {
  t0 <- Sys.time()
  RES[[s$id]] <- scan_spec(s)
  log(sprintf("  %-16s %.0f s  FDR<0.05=%d  lambda=%.3f", s$id,
              as.numeric(difftime(Sys.time(), t0, units = "secs")),
              sum(RES[[s$id]]$FDR < FDR_CUT), RES[[s$id]]$lambda))
}

# -----------------------------------------------------------------------------
# 5. 511-sample two-stage reproduction (2017: discovery 326 / validation 185)
# -----------------------------------------------------------------------------
rule("4/5 511-sample two-stage reproduction")
set.seed(SEED)
cl_pool <- clin_all[pooled_all, , drop = FALSE]
d_pool  <- D_LOG[pooled_all]
take_n  <- c(LUAD = 268L, LUSC = 243L)
sel <- unlist(lapply(names(take_n), function(h) {
  idx <- which(as.character(cl_pool$histology) == h)
  k <- min(take_n[[h]], length(idx))
  sample(idx, k)
}), use.names = FALSE)
cl511 <- cl_pool[sel, , drop = FALSE]; d511 <- d_pool[sel]
ndisc <- c(LUAD = 171L, LUSC = 155L)   # total 326; remaining 97 + 88 = 185
is_d <- logical(nrow(cl511))
for (h in names(ndisc)) {
  idx <- which(as.character(cl511$histology) == h)
  is_d[sample(idx, min(ndisc[[h]], length(idx)))] <- TRUE
}
log(sprintf("sampling: n=%d (LUAD %d / LUSC %d); discovery %d / validation %d",
            nrow(cl511), sum(cl511$histology == "LUAD"),
            sum(cl511$histology == "LUSC"), sum(is_d), sum(!is_d)))

two_scan <- function(rows, dose, vars) {
  cl <- clin_all[rows, , drop = FALSE]
  X0 <- make_X(cl, vars)
  X1 <- add_block(X0, matrix(dose, ncol = 1, dimnames = list(NULL, "dose")))$X
  rk0 <- qr(X0)$rank; rk1 <- qr(X1)$rank; dfres <- length(rows) - rk1
  pr0 <- qr_prep(X0); pr1 <- qr_prep(X1)
  q1 <- qr(X1); j <- match("dose", colnames(X1))
  r0 <- r1 <- b <- numeric(ncol(Yt))
  for (cc in chunks) {
    Yc <- Yt[rows, cc, drop = FALSE]
    r0[cc] <- rss_proj(pr0, Yc); r1[cc] <- rss_proj(pr1, Yc)
    b[cc] <- qr.coef(q1, Yc)[j, ]
  }
  Fv <- (r0 - r1) / (r1 / dfres)
  list(P = stats::pf(Fv, 1, dfres, lower.tail = FALSE), b = b)
}
row_pool_all <- pooled_all
rd <- row_pool_all[is_d]; rv <- row_pool_all[!is_d]
dd <- two_scan(rd, D_LOG[rd], BASE_POOLED)
dv <- two_scan(rv, D_LOG[rv], BASE_POOLED)
fdr_d <- stats::p.adjust(dd$P, "BH")
cand <- which(fdr_d < FDR_CUT)
internal <- cand[dv$P[cand] < 0.001 & sign(dd$b[cand]) == sign(dv$b[cand])]
log(sprintf("two-stage: discovery FDR<0.05 = %d ; validation P<0.001 with same direction = %d",
            length(cand), length(internal)))

# -----------------------------------------------------------------------------
# 6. Summary outputs
# -----------------------------------------------------------------------------
rule("5/5 writing tables")
is_status <- if (length(STATUS_SET)) cpg_all %in% STATUS_SET else rep(FALSE, length(cpg_all))
ladder <- do.call(rbind, lapply(SPECS, function(s) {
  z <- RES[[s$id]]
  h <- z$FDR < FDR_CUT
  hitF <- which(h)
  hitD <- if (s$lin) hitF[abs(z$db10[hitF]) >= DB_CUT] else integer(0)
  ov <- if (length(STATUS_SET)) sum(h & is_status) else NA_integer_
  ft <- if (length(STATUS_SET)) {
    tryCatch(stats::fisher.test(table(factor(h, levels = c(FALSE, TRUE)),
                                      factor(is_status, levels = c(FALSE, TRUE)))),
             error = function(e) NULL)
  } else NULL
  five_sig <- sum(FIVE %in% cpg_all[hitF])
  dtag <- if (grepl("perm", s$id)) "permuted log dose" else
          if (identical(s$dose, D_LINW)) "linear winsorised" else
          if (identical(s$dose, D_LOG)) "log(pack-year+1)" else "linear pack-year"
  data.frame(
    spec = s$id, label = s$label, n = z$n, n_cpg = length(cpg_all),
    histology = if (all(clin_all$histology[s$rows] == "LUAD")) "LUAD" else "LUAD+LUSC",
    never_included = any(grp_all[s$rows] == "never"),
    dose = dtag,
    covariates = paste(c(s$base, if (s$comp) COMP, if (s$tss) "TSS"), collapse = "+"),
    composition = s$comp, tss = s$tss, winsor = s$winsor, dual_criterion = s$dual,
    rank_full = z$rank1, df_resid = z$dfres,
    n_FDR05 = length(hitF),
    n_dual_if_applied = if (s$lin) length(hitD) else NA_integer_,
    n_dual = if (s$dual) length(hitD) else NA_integer_,
    lambda = round(z$lambda, 4),
    min_P = signif(min(z$P), 3), min_FDR = signif(min(z$FDR), 3),
    n_overlap_7446 = ov,
    pct_hits_in_7446 = if (length(hitF)) round(100 * ov / length(hitF), 2) else NA_real_,
    fisher_OR = if (!is.null(ft)) signif(ft$estimate, 3) else NA_real_,
    fisher_P = if (!is.null(ft)) signif(ft$p.value, 3) else NA_real_,
    n_freeman5_FDR05 = five_sig,
    note = s$note, stringsAsFactors = FALSE)
}))
utils::write.csv(ladder, file.path(RES_DIR, "l1_freeman2016_ladder.csv"), row.names = FALSE)

five_tab <- do.call(rbind, lapply(SPECS, function(s) {
  z <- RES[[s$id]]
  data.frame(spec = s$id, cpg = FIVE,
             in_probe_set = FIVE %in% cpg_all,
             in_7446_status_set = if (length(STATUS_SET)) FIVE %in% STATUS_SET else NA,
             b = ifelse(FIVE %in% cpg_all, z$b[match(FIVE, cpg_all)], NA_real_),
             P = ifelse(FIVE %in% cpg_all, z$P[match(FIVE, cpg_all)], NA_real_),
             FDR = ifelse(FIVE %in% cpg_all, z$FDR[match(FIVE, cpg_all)], NA_real_),
             dbeta_per10 = ifelse(FIVE %in% cpg_all, z$db10[match(FIVE, cpg_all)], NA_real_),
             stringsAsFactors = FALSE)
}))
utils::write.csv(five_tab, file.path(RES_DIR, "l1_freeman2016_five_cpg.csv"), row.names = FALSE)

twostage <- data.frame(
  item = c("TCGA analytic n", "discovery n", "validation n", "CpG tested",
           "discovery FDR<0.05", "validation P<0.001 + same direction",
           "externally validated CpG (GSE56044)"),
  this_run = c(nrow(cl511), sum(is_d), sum(!is_d), length(cpg_all),
               length(cand), length(internal), NA_integer_),
  freeman2016 = c(511L, 326L, 185L, 271316L, 263L, 98L, 5L),
  note = c("268 LUAD + 243 LUSC, fixed seed 20261120", "", "",
           "keep_main probes after full-cohort QC in the present paper; 2017 used autosomes + ComBat + a low-variance filter",
           "BH-FDR; 2017 used FDRtool", "same direction + P<0.001",
           "The GSE56044 beta matrix is not included in the present paper; the official GEO annotation table was checked (136 samples, smoking in three categories only, no pack-years). The five ordinal dose-trend tests in Table 2 of the original paper (P = 0.097-0.585) are all non-significant; significance was reported only for the 3/5 binary ever/never comparisons and two LUAD subgroups"),
  stringsAsFactors = FALSE)
utils::write.csv(twostage, file.path(RES_DIR, "l1_freeman2016_twostage.csv"), row.names = FALSE)

if (SAVECPG) {
  out <- data.frame(cpg = cpg_all, stringsAsFactors = FALSE)
  for (s in SPECS) {
    z <- RES[[s$id]]
    out[[paste0("P_", s$id)]]     <- z$P
    out[[paste0("FDR_", s$id)]]   <- z$FDR
    out[[paste0("b_", s$id)]]     <- z$b
    out[[paste0("db10_", s$id)]]  <- z$db10
  }
  utils::write.csv(out, file.path(RES_DIR, "l1_freeman2016_cpg.csv"), row.names = FALSE)
  rm(out); invisible(gc())
}

info <- c(
  "L1 / Freeman 2016 reanalysis - run information",
  sprintf("timestamp      : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("R version      : %s", R.version.string),
  sprintf("DATA_DIR       : %s", DATA_DIR),
  sprintf("RES_DIR        : %s", RES_DIR),
  sprintf("status file    : %s", STATUS_F),
  sprintf("QC full cohort : %d samples", nrow(clin_all)),
  sprintf("CpG after QC   : %d", length(cpg_all)),
  sprintf("chunk / quick  : %d / %s", CHUNK, QUICK),
  sprintf("seed           : %d", SEED),
  sprintf("winsor cap95   : %.2f pack-years", cap95),
  sprintf("status dual set: %d CpG", length(STATUS_SET)),
  sprintf("Freeman 5 CpG  : %d/5 in probe set", sum(FIVE %in% cpg_all)),
  "",
  "Reference: Freeman JR, Chu S, Hsu T, Huang YT. Epigenome-wide association",
  "study of smoking and DNA methylation in non-small cell lung neoplasms.",
  "Oncotarget. 2016;7(43):69579-69591. doi:10.18632/oncotarget.11831.",
  "PMID 27602958; PMCID PMC5342499.",
  "",
  "Not reproduced: ComBat batch correction, low-variance probe filter, race,",
  "EGFR/KRAS mutation covariates, GSE56044 external validation.",
  "All specifications share one M-value matrix and one probe set by design.",
  "Delta-beta/10-pack-years and the dual criterion are reported only for the",
  "linear-dose specifications (S4-S8): a log-dose coefficient is per log unit",
  "and cannot be interpreted as a per-10-pack-year effect.")
writeLines(info, file.path(RES_DIR, "l1_freeman2016_run_info.txt"))

print(ladder[, c("spec", "n", "n_FDR05", "n_dual_if_applied", "lambda",
                 "n_overlap_7446", "pct_hits_in_7446", "fisher_OR",
                 "n_freeman5_FDR05")], row.names = FALSE)
log(sprintf("done in %.1f min; results written to %s",
            as.numeric(difftime(Sys.time(), t_start, units = "mins")), RES_DIR))
