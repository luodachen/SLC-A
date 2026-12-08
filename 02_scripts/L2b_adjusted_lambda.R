# =============================================================================
# Script : L2b_adjusted_lambda.R
# Purpose: Re-examine the source of genomic inflation (lambda = 1.95)
#          observed on the tumour side of L2.
#
#
# Background
#   L2 (S04c_adjacent.R) fitted M ~ pack_year on paired samples without adjusting for any covariate:
#     normal lambda = 1.15 (≈ clean), tumour lambda = 1.95 (nominal P<0.05 = 10.8%)
#   Two mutually exclusive explanations:
#     H1 confounding: purity, cell composition, histology (LUAD/LUSC), age and sex
#        are correlated with pack-year and affect nearly all CpGs -> diffuse weak associations
#     H2 distributional artifact: tumour M values have large variance and heavy tails,
#        and non-normal residuals bias t-test P values downward -> lambda is inflated even when there is no true association
#   Discrimination: (1) add covariates stepwise and see whether lambda falls (prediction of H1)
#             (2) permute pack-year within groups and recompute lambda (prediction of H2: still high after permutation)
#
# Inputs
#   01_data/processed/beta_clean.rds, clinical_clean.rds
#   03_results/adjacent_normal_meta.csv   (QC'd normal samples + covariates from S04c)
#   xena/TCGA-{LUAD,LUSC}.methylation450.tsv.gz
#
# Outputs
#   03_results/l2b_lambda_summary.csv     lambda / nominal significance proportion for each model
#   03_results/l2b_permutation_null.csv   lambda under the permutation null
#   03_results/l2b_panel_cpg.csv          partial correlations of the seven panel CpGs on the tumour side
#   06_logs/L2b_adjusted_lambda.log
#
# Run (from 02_scripts):
#   Rscript L2b_adjusted_lambda.R
# =============================================================================

suppressWarnings(suppressMessages({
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
  if (!nzchar(.cf)) stop("cannot locate S00_config.R")
  source(.cf)
}))

t_start <- Sys.time()
log_rule("L2b attribution of genomic inflation")
sayf <- function(fmt, ...) log_msg(sprintf(fmt, ...))

XD <- Sys.getenv("SLC_XENA_DIR", unset = "")
if (!dir.exists(XD)) stop("Xena directory not found; set SLC_XENA_DIR (e.g. <PROJ_ROOT>/01_data/raw/xena): ", XD)

## ---------------------------------------------------------------------------
## 0. Utilities
## ---------------------------------------------------------------------------
slope_scan <- function(Yt, X, term, chunk = CHUNK_SIZE) {
  stopifnot(term %in% colnames(X))
  pr <- qr_prep(X); qx <- qr(X)
  n <- nrow(X); dfr <- n - pr$rank
  if (dfr < 5) stop("residual df < 5")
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
  r <- sign(tst) * sqrt(tst^2 / (tst^2 + dfr))
  list(slope = b, se = se, t = tst, p = pv, r = r, df = dfr, rank = pr$rank)
}

# Genomic inflation factor: median chi-square / median of chi-square(1)
# ★ NA values must be removed first (CpGs with missing data yield no P value), otherwise median returns NA ★
lam_fun <- function(p) {
  p <- p[is.finite(p)]
  if (!length(p)) return(NA_real_)
  p <- pmax(pmin(p, 1 - 1e-15), 1e-300)
  stats::median(stats::qchisq(1 - p, 1)) / stats::qchisq(0.5, 1)
}

## ---------------------------------------------------------------------------
## 1. Reconstruct the paired samples of L2 (exactly as in S04c)
## ---------------------------------------------------------------------------
log_rule("1. pairs")

adj <- utils::read.csv(file.path(RES_DIR, "adjacent_normal_meta.csv"),
                       stringsAsFactors = FALSE)
sayf("  %d QC'd normal samples (%s)", nrow(adj),
     paste(names(table(adj$cohort)), table(adj$cohort), sep = "=", collapse = " "))

dat <- read_input(file.path(DATA_DIR, "beta_clean.rds"),
                  file.path(DATA_DIR, "clinical_clean.rds"))
bt <- dat$beta; ct <- dat$clin
stopifnot(identical(colnames(bt), ct$sample_id))

tum_case <- substr(ct$sample_id, 1, 12)
if (anyDuplicated(tum_case)) {
  o <- order(ct$sample_id); keep1 <- !duplicated(tum_case[o])
  ct <- ct[o, , drop = FALSE][keep1, , drop = FALSE]
  bt <- bt[, ct$sample_id, drop = FALSE]
  tum_case <- substr(ct$sample_id, 1, 12)
}

ti <- match(substr(adj$sample, 1, 12), tum_case)
ok <- !is.na(ti) & !is.na(adj$pack_year) & adj$pack_year > 0
sayf("  matched n = %d (%s)", sum(ok),
     paste(names(table(adj$cohort[ok])), table(adj$cohort[ok]), sep = "=", collapse = " "))
if (sum(ok) != 54) log_msg("  !! note: matched n = ", sum(ok),
                           ", inconsistent with the 54 recorded in L2; please check")
if (sum(ok) < 25) stop("too few pairs")

adj_p <- adj[ok, , drop = FALSE]
tum_id <- ct$sample_id[ti[ok]]

## ---------------------------------------------------------------------------
## 2. Read normal-tissue methylation (matched samples only) and assemble the tumour matrix
## ---------------------------------------------------------------------------
log_rule("2. methylation matrices")

mats <- list()
for (co in unique(adj_p$cohort)) {
  want <- adj_p$sample[adj_p$cohort == co]
  f <- file.path(XD, sprintf("TCGA-%s.methylation450.tsv.gz", co))
  if (!file.exists(f)) stop("missing: ", f)
  hdr <- names(data.table::fread(f, nrows = 0, check.names = FALSE))
  key <- substr(hdr, 1, 15)
  hit <- hdr[key %in% want]; hit <- hit[!duplicated(substr(hit, 1, 15))]
  sayf("  %s: %d samples needed, %d columns matched", co, length(want), length(hit))
  m <- data.table::fread(f, select = c(hdr[1], hit), data.table = FALSE,
                         check.names = FALSE)
  rownames(m) <- m[[1]]; m[[1]] <- NULL
  m <- as.matrix(m); colnames(m) <- substr(colnames(m), 1, 15)
  m <- m[intersect(rownames(bt), rownames(m)), , drop = FALSE]
  sayf("    %d CpG × %d samples; NA %.2f%%", nrow(m), ncol(m), 100 * mean(is.na(m)))
  mats[[co]] <- m
}
cg <- Reduce(intersect, lapply(mats, rownames))
Mn <- do.call(cbind, lapply(mats, function(m) m[cg, , drop = FALSE]))
Mn <- Mn[, adj_p$sample, drop = FALSE]
Mt <- bt[cg, tum_id, drop = FALSE]
stopifnot(identical(colnames(Mn), adj_p$sample), ncol(Mn) == ncol(Mt))
sayf("  matched matrix %d CpG × %d pairs; tumour NA %.2f%% / normal NA %.2f%%",
     nrow(Mn), ncol(Mn), 100 * mean(is.na(Mt)), 100 * mean(is.na(Mn)))

Yn <- t(beta2m(Mn)); Yt <- t(beta2m(Mt))
py <- adj_p$pack_year

## ---------------------------------------------------------------------------
## 3. Covariates: tumour side and normal side are specified independently
## ---------------------------------------------------------------------------
log_rule("3. covariates")

ctp <- ct[match(tum_id, ct$sample_id), , drop = FALSE]
tcov <- data.frame(
  py              = py,
  purity_proxy    = ctp$purity_proxy,
  purity_absolute = ctp$purity_absolute,
  cp_epi          = ctp$cp_epi,
  cp_fibro        = ctp$cp_fibro,
  cp_immune       = ctp$cp_immune,
  age             = ctp$age,
  sex             = factor(ctp$sex),
  cohort          = factor(ctp$cohort),
  stringsAsFactors = FALSE
)
ncov <- data.frame(
  py         = py,
  cp_epi     = adj_p$cp_epi,
  cp_fibro   = adj_p$cp_fibro,
  cp_immune  = adj_p$cp_immune,
  age        = adj_p$age,
  sex        = factor(adj_p$sex),
  cohort     = factor(adj_p$cohort),
  stringsAsFactors = FALSE
)

sayf("  purity available: purity_proxy %d/%d, purity_absolute %d/%d",
     sum(!is.na(tcov$purity_proxy)), nrow(tcov),
     sum(!is.na(tcov$purity_absolute)), nrow(tcov))
sayf("  cor(py, purity_proxy) = %.3f | cor(py, purity_absolute) = %.3f (within available samples)",
     stats::cor(py, tcov$purity_proxy, use = "complete.obs"),
     stats::cor(py, tcov$purity_absolute, use = "complete.obs"))
sayf("  cor(py, cp_epi) = %.3f | cor(py, cp_immune) = %.3f | cor(py, cp_fibro) = %.3f",
     stats::cor(py, tcov$cp_epi), stats::cor(py, tcov$cp_immune),
     stats::cor(py, tcov$cp_fibro))
# Whether pack-year is imbalanced across histologies (determines whether cohort is a confounder)
med_co <- tapply(py, ctp$cohort, stats::median)
sayf("  median pack-year: %s", paste(names(med_co), sprintf("%.0f", med_co),
                                sep = "=", collapse = " "))
sayf("  Wilcoxon P for pack-year across histologies = %.3f",
     stats::wilcox.test(py ~ ctp$cohort)$p.value)

## ---------------------------------------------------------------------------
## 4. Stepwise covariate addition
## ---------------------------------------------------------------------------
log_rule("4. nested covariate models")

# ★ compositional closure ★
#   EpiDISH Epi + Fib + IC are identically 1; entering all three into the design matrix makes them perfectly collinear with the intercept
#   (Lapack dgesv: system is exactly singular). Therefore each model includes only cp_epi and cp_immune;
#   cp_fibro is determined as 1 minus the other two, so no information is lost.
# ★ two collinearity traps ★
#   1. compositional closure: EpiDISH Epi + Fib + IC are identically 1; entering all three makes them perfectly collinear with the intercept
#      -> each model includes only cp_epi and cp_immune; cp_fibro is determined as 1 minus the other two
#   2. purity_proxy is cp_epi itself (assigned directly in S02_build_dataset.R:690)
#      -> it cannot be included as a separate covariate, otherwise it is perfectly collinear with cp_epi
models <- list(
  list(tissue = "tumour", name = "T0_unadj",      y = Yt, d = tcov,
       rhs = "py"),
  list(tissue = "tumour", name = "T1_epi",        y = Yt, d = tcov,
       rhs = "py + cp_epi"),
  list(tissue = "tumour", name = "T2_epi_immune", y = Yt, d = tcov,
       rhs = "py + cp_epi + cp_immune"),
  list(tissue = "tumour", name = "T3_all_demo",   y = Yt, d = tcov,
       rhs = "py + cp_epi + cp_immune + age + sex + cohort"),
  list(tissue = "normal", name = "N0_unadj",      y = Yn, d = ncov,
       rhs = "py"),
  list(tissue = "normal", name = "N1_demo",       y = Yn, d = ncov,
       rhs = "py + age + sex + cohort"),
  list(tissue = "normal", name = "N2_demo_comp",  y = Yn, d = ncov,
       rhs = "py + age + sex + cohort + cp_epi + cp_immune")
)

res <- vector("list", length(models))
for (i in seq_along(models)) {
  m <- models[[i]]
  X <- stats::model.matrix(stats::as.formula(paste("~", m$rhs)), data = m$d)
  if (qr(X)$rank < ncol(X)) {
    log_msg("  !! design matrix rank-deficient, skipping ", m$name, " (columns ", ncol(X), " rank ", qr(X)$rank, ")")
    next
  }
  sc <- slope_scan(m$y, X, "py")
  res[[i]] <- data.frame(
    tissue = m$tissue, model = m$name, covariates = m$rhs,
    n = nrow(m$d), n_cpg = ncol(m$y), df_resid = sc$df,
    lambda = lam_fun(sc$p),
    prop_p05 = mean(sc$p < 0.05, na.rm = TRUE),
    prop_p01 = mean(sc$p < 0.01, na.rm = TRUE),
    med_abs_r = stats::median(abs(sc$r), na.rm = TRUE),
    min_p = min(sc$p, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  sayf("  %-18s %-46s lambda %.3f | P<0.05 %.2f%% | median |r| %.3f",
       m$name, m$rhs, lam_fun(sc$p), 100 * mean(sc$p < 0.05, na.rm = TRUE),
       stats::median(abs(sc$r), na.rm = TRUE))
}

## Sensitivity: purity_absolute (within available samples, same footing as _diag_compartment)
abs_ok <- !is.na(tcov$purity_absolute)
if (sum(abs_ok) >= 25) {
  Xa <- stats::model.matrix(~ py + purity_absolute, data = tcov[abs_ok, , drop = FALSE])
  sa <- slope_scan(Yt[abs_ok, , drop = FALSE], Xa, "py")
  res[[length(res) + 1]] <- data.frame(
    tissue = "tumour", model = "T4_purityABS_demo",
    covariates = "py + purity_absolute",
    n = sum(abs_ok), n_cpg = ncol(Yt), df_resid = sa$df,
    lambda = lam_fun(sa$p), prop_p05 = mean(sa$p < 0.05, na.rm = TRUE),
    prop_p01 = mean(sa$p < 0.01, na.rm = TRUE),
    med_abs_r = stats::median(abs(sa$r), na.rm = TRUE),
    min_p = min(sa$p, na.rm = TRUE), stringsAsFactors = FALSE)
  sayf("  %-18s n=%d lambda %.3f (subsample; not directly comparable with T0 because n differs)",
       "T4_purityABS_demo", sum(abs_ok), lam_fun(sa$p))
} else {
  log_msg("  !! fewer than 25 samples with purity_absolute available; skipping T4")
}

summ <- do.call(rbind, res)
utils::write.csv(summ, file.path(RES_DIR, "l2b_lambda_summary.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 5. Permutation null: distinguishing confounding from distributional artifacts
## ---------------------------------------------------------------------------
log_rule("5. permutation null")

# Permutations within groups (preserving the LUAD/LUSC structure and sample sizes), using a random CpG subset to limit runtime
set.seed(20261124)
n_sub <- min(20000L, ncol(Yt))
sub_idx <- sort(sample.int(ncol(Yt), n_sub))
sayf("  subset: %d CpG × %d pairs; 100 within-group permutations per group (20 permutations give intervals too wide to support conclusions)",
     length(sub_idx), nrow(Yt))

perm_lam <- function(Y, d, strata, B = 100L) {
  out <- numeric(B)
  for (b in seq_len(B)) {
    pp <- d$py
    for (s in unique(strata)) {
      idx <- which(strata == s)
      pp[idx] <- pp[sample(idx)]
    }
    Xb <- stats::model.matrix(~ pp, data = data.frame(pp = pp))
    out[b] <- lam_fun(slope_scan(Y, Xb, "pp")$p)
  }
  out
}

lam_perm_t <- perm_lam(Yt[, sub_idx, drop = FALSE], tcov, ctp$cohort)
lam_perm_n <- perm_lam(Yn[, sub_idx, drop = FALSE], ncov, adj_p$cohort)

# Observed lambda on the same subset (control, avoiding non-comparability between subset and full set)
X0t <- stats::model.matrix(~ py, data = tcov)
X0n <- stats::model.matrix(~ py, data = ncov)
lam_obs_t <- lam_fun(slope_scan(Yt[, sub_idx, drop = FALSE], X0t, "py")$p)
lam_obs_n <- lam_fun(slope_scan(Yn[, sub_idx, drop = FALSE], X0n, "py")$p)

perm_tab <- rbind(
  data.frame(tissue = "tumour", set = c("observed", rep("permuted", length(lam_perm_t))),
             lambda = c(lam_obs_t, lam_perm_t)),
  data.frame(tissue = "normal", set = c("observed", rep("permuted", length(lam_perm_n))),
             lambda = c(lam_obs_n, lam_perm_n))
)
utils::write.csv(perm_tab, file.path(RES_DIR, "l2b_permutation_null.csv"), row.names = FALSE)

sayf("  tumour: observed lambda %.2f | median permuted lambda %.2f (%.2f-%.2f, n=%d permutations)",
     lam_obs_t, stats::median(lam_perm_t), min(lam_perm_t), max(lam_perm_t),
     length(lam_perm_t))
sayf("  normal: observed lambda %.2f | median permuted lambda %.2f (%.2f-%.2f, n=%d permutations)",
     lam_obs_n, stats::median(lam_perm_n), min(lam_perm_n), max(lam_perm_n),
     length(lam_perm_n))
# Empirical P: proportion of the permutation distribution >= the observed value
sayf("  empirical P (permuted lambda >= observed): tumour %.3f | normal %.3f",
     mean(lam_perm_t >= lam_obs_t), mean(lam_perm_n >= lam_obs_n))

perm_sum <- rbind(
  data.frame(tissue = "tumour", observed = lam_obs_t,
             q10 = stats::quantile(lam_perm_t, 0.10),
             q50 = stats::quantile(lam_perm_t, 0.50),
             q90 = stats::quantile(lam_perm_t, 0.90),
             min = min(lam_perm_t), max = max(lam_perm_t),
             emp_P = mean(lam_perm_t >= lam_obs_t), n_perm = length(lam_perm_t)),
  data.frame(tissue = "normal", observed = lam_obs_n,
             q10 = stats::quantile(lam_perm_n, 0.10),
             q50 = stats::quantile(lam_perm_n, 0.50),
             q90 = stats::quantile(lam_perm_n, 0.90),
             min = min(lam_perm_n), max = max(lam_perm_n),
             emp_P = mean(lam_perm_n >= lam_obs_n), n_perm = length(lam_perm_n))
)
utils::write.csv(perm_sum, file.path(RES_DIR, "l2b_permutation_summary.csv"), row.names = FALSE)
sayf("  permutation quantiles (10/50/90): tumour %.2f / %.2f / %.2f | normal %.2f / %.2f / %.2f",
     perm_sum$q10[1], perm_sum$q50[1], perm_sum$q90[1],
     perm_sum$q10[2], perm_sum$q50[2], perm_sum$q90[2])

## ---------------------------------------------------------------------------
## 6. Partial correlations of the seven-CpG panel under each model (tumour side)
## ---------------------------------------------------------------------------
log_rule("6. panel CpGs in tumour")

pan <- c("cg05575921", "cg03636183", "cg21161138", "cg21566642",
         "cg09935388", "cg06126421", "cg01940273")
hit <- intersect(pan, colnames(Yt))
sayf("  panel hits %d/%d: %s", length(hit), length(pan), paste(hit, collapse = ", "))

panel_rows <- list()
for (m in models[grepl("^T", sapply(models, `[[`, "name"))]) {
  X <- stats::model.matrix(stats::as.formula(paste("~", m$rhs)), data = m$d)
  if (qr(X)$rank < ncol(X)) { log_msg("  !! rank-deficient, skipping ", m$name); next }
  sc <- slope_scan(m$y[, hit, drop = FALSE], X, "py")
  panel_rows[[length(panel_rows) + 1]] <- data.frame(
    model = m$name, cpg = hit, r = sc$r, P = sc$p,
    stringsAsFactors = FALSE)
}
panel_tab <- do.call(rbind, panel_rows)
utils::write.csv(panel_tab, file.path(RES_DIR, "l2b_panel_cpg.csv"), row.names = FALSE)
sayf("  panel CpG r (T0 unadjusted / T3 fully adjusted):")
w <- reshape(panel_tab[, c("model", "cpg", "r")], idvar = "cpg",
             timevar = "model", direction = "wide")
print(w, row.names = FALSE, digits = 3)

## ---------------------------------------------------------------------------
## 7. Wrap-up
## ---------------------------------------------------------------------------
log_rule("7. summary")
sayf("  tumour lambda: unadjusted %.2f -> + purity %.2f -> + purity + composition %.2f -> fully adjusted %.2f",
     summ$lambda[summ$model == "T0_unadj"],
     summ$lambda[summ$model == "T1_purityproxy"],
     summ$lambda[summ$model == "T2_pur_comp"],
     summ$lambda[summ$model == "T3_pur_comp_demo"])
sayf("  normal lambda: unadjusted %.2f -> fully adjusted %.2f",
     summ$lambda[summ$model == "N0_unadj"],
     summ$lambda[summ$model == "N2_demo_comp"])
sayf("  elapsed %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins")))
log_msg("done")
