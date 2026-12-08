# =============================================================================
# Script : S04d_panel_purity_sensitivity.R
# Purpose: Compute the purity-adjusted attenuation ratio of the seven-CpG panel
#          score that Figure 5B plots, as a code output rather than a fixed value.
#
# Background
#   S04c §7b fits the pre-specified seven-CpG score twice:
#       adjacent normal : score ~ pack_year + age + sex + cohort
#       tumour          : score ~ pack_year + age + sex + cohort
#   The ratio of the two partial correlations is the primary attenuation ratio
#   (L4b_panel_attenuation_ratio = 4.912, stored in s04c_summary.csv).
#   The sensitivity bar asks how much of that gap survives when tumour purity is
#   allowed to absorb part of the association. Purity is a tumour-only quantity,
#   so the adjustment is applied on the tumour side only, and the comparison is
#   made within the subset of matched pairs that have an ABSOLUTE purity value.
#
#   To keep the two members of the ratio comparable, the adjacent-side
#   correlation is recomputed on the same subset of patients (rather than reusing
#   the n = 59 estimate from the full adjacent cohort).
#
# Inputs
#   01_data/processed/beta_clean.rds, clinical_clean.rds
#   03_results/adjacent_normal_meta.csv   (QC'd adjacent samples + pack-year)
#   01_data/raw/xena/TCGA-{LUAD,LUSC}.methylation450.tsv.gz  (7 panel CpGs only)
#
# Outputs
#   03_results/panel_purity_sensitivity.csv   all four correlations + both ratios
#   03_results/panel_purity_samples.csv       per-sample score and covariates
#   06_logs/S04d_panel_purity_sensitivity.log
#
# Run (from 02_scripts):
#   Rscript S04d_panel_purity_sensitivity.R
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
log_rule("S04d purity-adjusted attenuation of the seven-CpG panel")
sayf <- function(fmt, ...) log_msg(sprintf(fmt, ...))

XD <- Sys.getenv("SLC_XENA_DIR", unset = "")
if (!dir.exists(XD)) stop("Xena directory not found; set SLC_XENA_DIR: ", XD)

## The panel is fixed a priori in S04c §7b; it is repeated here rather than
## re-derived, so that this sensitivity cannot drift away from the primary test.
PAN <- c("cg05575921", "cg03636183", "cg21161138", "cg21566642",
         "cg09935388", "cg06126421", "cg01940273")
SGN <- rep(-1, length(PAN))          # literature direction: smoking -> hypomethylation

score_panel <- function(M) {
  Z <- beta2m(M)
  s <- colMeans(sweep(Z, 1, SGN[seq_len(nrow(Z))], "*"), na.rm = TRUE)
  as.numeric((s - mean(s, na.rm = TRUE)) / stats::sd(s, na.rm = TRUE))
}

## Partial correlation of `term` with `y`, after the remaining columns of `X`.
## Returned as r = sign(t) * sqrt(t^2 / (t^2 + df)), i.e. on the correlation
## scale, exactly as slope_scan() does in S04c (so the two scripts agree).
fit_term <- function(y, d, rhs, term = "pack_year") {
  # A covariate that is constant inside a subset (e.g. cohort when every tumour
  # with an ABSOLUTE purity value happens to be LUAD) cannot enter the design
  # matrix; it contributes nothing, so it is dropped and the fact is logged.
  vars <- attr(stats::terms(stats::as.formula(paste("~", rhs))), "term.labels")
  keep <- vapply(vars, function(v) {
    if (!v %in% names(d)) return(FALSE)
    x <- d[[v]]
    if (is.numeric(x)) return(stats::sd(x, na.rm = TRUE) > 0)
    nlevels(droplevels(factor(x))) > 1
  }, logical(1))
  if (any(!keep)) sayf("    (dropped constant covariate(s) in this subset: %s)",
                       paste(vars[!keep], collapse = ", "))
  rhs2 <- paste(vars[keep], collapse = " + ")
  if (!term %in% vars[keep]) stop("term ", term, " is constant in this subset")
  X <- stats::model.matrix(stats::as.formula(paste("~", rhs2)), data = d)
  if (qr(X)$rank < ncol(X)) stop("rank-deficient design: ", rhs2)
  fit <- stats::lm.fit(X, y)
  dfr <- nrow(X) - fit$rank
  XtXinv <- solve(crossprod(X))
  j <- match(term, colnames(X))
  b <- fit$coefficients[j]
  se <- sqrt(XtXinv[j, j] * sum(fit$residuals^2) / dfr)
  tst <- b / se
  list(beta = unname(b), se = unname(se), t = unname(tst), df = dfr, rhs = rhs2,
       P = unname(2 * stats::pt(-abs(tst), df = dfr)),
       r = unname(sign(tst) * sqrt(tst^2 / (tst^2 + dfr))))
}

## ---------------------------------------------------------------------------
## 1. Tumour cohort and adjacent manifest
## ---------------------------------------------------------------------------
log_rule("1. samples")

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

adj <- utils::read.csv(file.path(RES_DIR, "adjacent_normal_meta.csv"),
                       stringsAsFactors = FALSE)
sayf("  adjacent samples with methylation: %d", nrow(adj))

pan_cg <- intersect(PAN, rownames(bt))
sayf("  panel CpGs present: %d / %d%s", length(pan_cg), length(PAN),
     if (length(setdiff(PAN, pan_cg)))
       paste0(" (missing: ", paste(setdiff(PAN, pan_cg), collapse = ", "), ")") else "")

## ---------------------------------------------------------------------------
## 2. Adjacent-normal panel score (only the panel rows are read from Xena)
## ---------------------------------------------------------------------------
log_rule("2. adjacent-normal score")

mats <- list()
for (co in unique(adj$cohort)) {
  want <- adj$sample[adj$cohort == co]
  f <- file.path(XD, sprintf("TCGA-%s.methylation450.tsv.gz", co))
  if (!file.exists(f)) stop("missing: ", f)
  hdr <- names(data.table::fread(f, nrows = 0, check.names = FALSE))
  key <- substr(hdr, 1, 15)
  hit <- hdr[key %in% want]
  hit <- hit[!duplicated(substr(hit, 1, 15))]
  m <- data.table::fread(f, select = c(hdr[1], hit), data.table = FALSE,
                         check.names = FALSE)
  rownames(m) <- m[[1]]; m[[1]] <- NULL
  m <- as.matrix(m)
  colnames(m) <- substr(colnames(m), 1, 15)
  m <- m[intersect(pan_cg, rownames(m)), , drop = FALSE]
  sayf("  %s: %d adjacent columns matched, %d panel CpGs read", co, ncol(m), nrow(m))
  mats[[co]] <- m
}
Mn <- do.call(cbind, mats)
Mn <- Mn[, adj$sample, drop = FALSE]
sayf("  adjacent panel matrix %d x %d ; NA %.2f%%",
     nrow(Mn), ncol(Mn), 100 * mean(is.na(Mn)))
if (nrow(Mn) < 5) stop("fewer than five panel CpGs in the adjacent matrix")

## ---------------------------------------------------------------------------
## 3. Tumour panel score
## ---------------------------------------------------------------------------
log_rule("3. tumour score")

selT <- !is.na(ct$pack_year) & ct$pack_year > 0 & !is.na(ct$age) &
        !is.na(ct$sex) & !is.na(ct$cohort)
Mt <- bt[rownames(Mn), selT, drop = FALSE]
ctT <- ct[selT, , drop = FALSE]
sayf("  tumour samples with dose and covariates: %d", ncol(Mt))

selN <- !is.na(adj$pack_year) & adj$pack_year > 0 & !is.na(adj$age) &
        !is.na(adj$sex) & !is.na(adj$cohort)
adjN <- adj[selN, , drop = FALSE]
sayf("  adjacent samples with dose and covariates: %d", nrow(adjN))

sn <- score_panel(Mn[, selN, drop = FALSE])
st <- score_panel(Mt)

## ---------------------------------------------------------------------------
## 4. Primary correlations (reproduce S04c L4b, as an internal check)
## ---------------------------------------------------------------------------
log_rule("4. primary correlations")

f_n <- fit_term(sn, adjN, "pack_year + age + sex + cohort")
f_t <- fit_term(st, ctT, "pack_year + age + sex + cohort")
ratio_primary <- f_n$r / f_t$r
sayf("  adjacent r = %+.3f (P = %.4f, n = %d)", f_n$r, f_n$P, length(sn))
sayf("  tumour   r = %+.3f (P = %.4f, n = %d)", f_t$r, f_t$P, length(st))
sayf("  ratio adjacent/tumour = %.3f  (S04c stores %.3f)",
     ratio_primary,
     suppressWarnings(as.numeric(
       utils::read.csv(file.path(RES_DIR, "s04c_summary.csv"))$value[
         utils::read.csv(file.path(RES_DIR, "s04c_summary.csv"))$item ==
           "L4b_panel_attenuation_ratio"])))

## ---------------------------------------------------------------------------
## 5. Sensitivity variants
## ---------------------------------------------------------------------------
# Two things could drive the adjacent/tumour gap:
#   (i) tumour purity / cellular composition, which varies much more in tumour than
#       in adjacent tissue and is correlated with pack-years (S02, L2b);
#   (ii) anything else that differs between the two tissues.
# ABSOLUTE purity exists for only 81 of 605 tumours, and only 10 of the 54 matched
# pairs, so a purity-adjusted ratio estimated on matched pairs alone would rest on
# 10 observations. Both variants are therefore computed and stored, and the total
# composition adjustment (available for every sample) is the one carried into the
# figure; the purity variant is kept as a reported-but-underpowered check.
log_rule("5. sensitivity variants")

## (a) Tumour-side composition adjustment, all samples (cp_epi, cp_immune)
f_n_c <- fit_term(sn, adjN, "pack_year + age + sex + cohort + cp_epi + cp_immune")
f_t_c <- fit_term(st, ctT,  "pack_year + age + sex + cohort + cp_epi + cp_immune")
ratio_comp <- f_n_c$r / f_t_c$r
sayf("  (a) composition-adjusted both sides: adjacent r %+.3f -> tumour r %+.3f ; ratio %.3f",
     f_n_c$r, f_t_c$r, ratio_comp)

## (b) Tumour-side purity adjustment, all tumours with ABSOLUTE purity
has_pur <- !is.na(ctT$purity_absolute)
f_t_pur_full <- fit_term(st[has_pur], ctT[has_pur, , drop = FALSE],
                         "pack_year + age + sex + cohort + purity_absolute")
f_t_unadj_pur <- fit_term(st[has_pur], ctT[has_pur, , drop = FALSE],
                          "pack_year + age + sex + cohort")
ratio_pur  <- f_n$r / f_t_pur_full$r          # adjacent estimate kept on the full cohort
sayf("  (b) purity-adjusted tumour (n = %d): unadjusted r %+.3f -> adjusted r %+.3f ; ratio %.3f",
     sum(has_pur), f_t_unadj_pur$r, f_t_pur_full$r, ratio_pur)

## (c) Same comparison restricted to matched pairs that have purity
ti <- match(substr(adjN$sample, 1, 12), substr(ctT$sample_id, 1, 12))
ok_pair <- !is.na(ti) & has_pur[ifelse(is.na(ti), 1L, ti)]
sayf("  matched pairs: %d ; with purity_absolute: %d", sum(!is.na(ti)), sum(ok_pair))
if (sum(ok_pair) >= 5) {
  adjP <- adjN[ok_pair, , drop = FALSE]
  ctP  <- ctT[ti[ok_pair], , drop = FALSE]
  f_n_sub <- fit_term(sn[ok_pair], adjP, "pack_year + age + sex + cohort")
  f_t_sub <- fit_term(st[ti[ok_pair]], ctP, "pack_year + age + sex + cohort")
  f_t_pur <- fit_term(st[ti[ok_pair]], ctP,
                      "pack_year + age + sex + cohort + purity_absolute")
  ratio_pair <- f_n_sub$r / f_t_pur$r
  sayf("  (c) matched purity pairs (n = %d): adjacent r %+.3f ; tumour r %+.3f -> %+.3f ; ratio %.3f",
       sum(ok_pair), f_n_sub$r, f_t_sub$r, f_t_pur$r, ratio_pair)
} else {
  f_n_sub <- f_t_sub <- f_t_pur <- list(r = NA_real_, P = NA_real_)
  ratio_pair <- NA_real_
  log_msg("  (c) fewer than five matched purity pairs; not estimable")
}

## ---------------------------------------------------------------------------
## 6. Output
## ---------------------------------------------------------------------------
log_rule("6. output")

out <- data.frame(
  item = c("panel_cpg_n", "adjacent_n", "adjacent_r", "adjacent_P",
           "tumour_n", "tumour_r", "tumour_P",
           "attenuation_ratio_primary",
           "adjacent_r_composition", "tumour_r_composition",
           "attenuation_ratio_composition",
           "tumour_n_purity", "tumour_r_purity_unadj", "tumour_r_purity",
           "tumour_P_purity", "attenuation_ratio_purity",
           "purity_pair_n", "purity_pair_adjacent_r",
           "purity_pair_tumour_r_unadj", "purity_pair_tumour_r_purity",
           "attenuation_ratio_purity_pairs"),
  value = c(length(rownames(Mn)), length(sn), f_n$r, f_n$P,
            length(st), f_t$r, f_t$P,
            ratio_primary,
            f_n_c$r, f_t_c$r,
            ratio_comp,
            sum(has_pur), f_t_unadj_pur$r, f_t_pur_full$r,
            f_t_pur_full$P, ratio_pur,
            sum(ok_pair), f_n_sub$r,
            f_t_sub$r, f_t_pur$r,
            ratio_pair),
  stringsAsFactors = FALSE
)
utils::write.csv(out, file.path(RES_DIR, "panel_purity_sensitivity.csv"), row.names = FALSE)

smp <- rbind(
  data.frame(tissue = "adjacent", sample = adjN$sample,
             pack_year = adjN$pack_year, age = adjN$age, sex = adjN$sex,
             cohort = adjN$cohort, cp_epi = adjN$cp_epi, cp_immune = adjN$cp_immune,
             purity_absolute = NA_real_,
             score = sn, stringsAsFactors = FALSE),
  data.frame(tissue = "tumour", sample = ctT$sample_id,
             pack_year = ctT$pack_year, age = ctT$age, sex = ctT$sex,
             cohort = ctT$cohort, cp_epi = ctT$cp_epi, cp_immune = ctT$cp_immune,
             purity_absolute = ctT$purity_absolute,
             score = st, stringsAsFactors = FALSE)
)
utils::write.csv(smp, file.path(RES_DIR, "panel_purity_samples.csv"), row.names = FALSE)

sayf("  wrote panel_purity_sensitivity.csv and panel_purity_samples.csv")
sayf("  elapsed %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins")))
log_msg("done")
