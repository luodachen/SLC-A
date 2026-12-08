# =============================================================================
# Script          : S04b_status.R     [Main analysis: smoking status vs methylation] v3
# Purpose         : Per-CpG association of smoking status (never / former / current) with
#                   methylation, reported by histological stratum (merged / LUAD / LUSC).
#
# * Key changes in v3 vs v1/v2: stratification *
#   v2 used the merged cohort (n=769, never=75) and found 7,124 DMPs, but among nine classic
#   smoking loci only cg23771366 passed FDR (0.032) and AHRR cg05575921 reached only 0.117.
#   Investigation showed: the merged never group = 62 LUAD + 13 LUSC cases;
#   in LUAD alone cg05575921 FDR=0.028 and cg21566642 FDR=0.038 (signal present);
#   in LUSC alone only 13 never cases and all classic loci FDR >0.9 (invalid control).
#   Merged = LUAD signal + LUSC noise, diluting the classic signature to the margin. Hence:
#     - LUAD is the primary analysis (never 62, valid control, classic loci replicated)
#     - LUSC is exploratory (never 13, underpowered; report only, draw no conclusions)
#     - The merged cohort provides an overall-effect sensitivity check (cross-subtype consistency)
#   This is not post hoc selection, but inevitable given the structural absence of never cases in LUSC.
#
# * Three further methodological upgrades (v1 specifications cannot be reported) *
#   1. Probe filtering: remove sex-chromosome and SNP-containing probes (S03 keep_main).
#      All 392,346 -> 302,180 (77.0%); note cg21161138 and cg17924458 are removed here.
#   2. Missingness: per CpG, mean-impute when missing <= MAXNA, otherwise drop the CpG.
#      v1 used complete cases, silently discarding 21.6% of CpGs for one missing value.
#      Missingness was dispersed (median rate <=2.8% per center), not batch-related.
#   3. Center fixed effects: TSS as fixed effects (centers with n >= TSS_MIN_N kept, rest = other).
#
# Input       : 01_data/processed/beta_clean.rds, clinical_clean.rds
#               01_data/processed/probe_annotation.csv  (keep_main column)
#               03_results/dose_assoc_cpg.csv           (S04, optional; merged table)
# Output      : 03_results/smoke_assoc_cpg.csv               merged cohort (primary, downstream)
#               03_results/smoke_assoc_cpg_LUAD.csv        LUAD (primary analysis)
#               03_results/smoke_assoc_cpg_LUSC.csv        LUSC (exploratory)
#               03_results/smoke_assoc_cpg_noTSS.csv       merged cohort without TSS (sensitivity)
#               03_results/s04b_stratum_summary.csv        comparison of three cohort specifications
#               03_results/s04b_landmark_by_stratum.csv    classic loci x three cohorts
#               03_results/s04b_sensitivity.csv            with/without TSS comparison
#               03_results/smoke_vs_dose_cpg.csv           status vs dose merged table
#               03_results/smoke_group_means.csv           group means (top 2000)
#               03_results/s04b_admission.csv              inclusion/exclusion
#               03_results/SmokeScore.rds                  status score (merged top 500)
#               04_figures/fig1b_volcano_status.{png,pdf}
#               04_figures/fig1d_stratum_landmark.{png,pdf}
# Run         : Rscript S04b_status.R
#
# Environment variables (all optional; defaults equal the reported specification):
#   SLC_S04B_MAXNA=5        maximum allowed missing values per CpG
#   SLC_S04B_TSS=0          disable center fixed effects
#   SLC_S04B_TSS_MINN=10    threshold for pooling a center into other
#   SLC_S04B_PROBEFILTER=0 disable probe filtering
#   SLC_S04B_SKIP_NOTSS=1  skip the no-TSS sensitivity analysis
#   SLC_S04B_SKIP_STRATUM=1 skip LUAD/LUSC stratification
# -----------------------------------------------------------------------------
# Model (one set per cohort)
#   M0: M ~ age + sex + stage [+ histology] + cp_fibro + cp_immune + cp_neutro + TSS
#   M1: M0 + smoke_status (3 levels, 2 df)  => P_status (primary test)
#   Three 1-df contrasts: former vs never / current vs never / current vs former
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
log_rule("S04b smoking-status model v3 (stratified by histology)")

## Classic smoking-signature CpGs (for cross-cohort checks; includes two loci removed by probe filtering, deliberately retained)
CLASSIC <- c("cg05575921", "cg03636183", "cg21566642", "cg21161138",
             "cg09935388", "cg06126421", "cg01940273", "cg17924458",
             "cg23771366", "cg23916797", "cg03332999")

## ---------------------------------------------------------------------------
## 0. Run parameters
## ---------------------------------------------------------------------------
MAX_NA       <- as.integer(Sys.getenv("SLC_S04B_MAXNA", "5"))
USE_TSS      <- Sys.getenv("SLC_S04B_TSS", "1") != "0"
TSS_MIN_N    <- as.integer(Sys.getenv("SLC_S04B_TSS_MINN", "10"))
USE_PF       <- Sys.getenv("SLC_S04B_PROBEFILTER", "1") != "0"
SKIP_NOTSS   <- Sys.getenv("SLC_S04B_SKIP_NOTSS", "0") != "0"
SKIP_STRATUM <- Sys.getenv("SLC_S04B_SKIP_STRATUM", "0") != "0"

log_msg(sprintf("Parameters: MAXNA=%d, TSS=%s (min n=%d), probe_filter=%s, stratum=%s",
                MAX_NA, USE_TSS, TSS_MIN_N, USE_PF, !SKIP_STRATUM))

## ---------------------------------------------------------------------------
## 1. Data loading and sample inclusion/exclusion
## ---------------------------------------------------------------------------
f_beta <- if (SMOKE_TEST) "beta_clean_synth.rds" else "beta_clean.rds"
f_clin <- if (SMOKE_TEST) "clinical_clean_synth.rds" else "clinical_clean.rds"
dat  <- read_input(file.path(DATA_DIR, f_beta), file.path(DATA_DIR, f_clin))
beta <- dat$beta; clin <- dat$clin
stopifnot(identical(colnames(beta), clin$sample_id))
n_cpg_in <- nrow(beta)

adm <- data.frame(step = "samples in beta matrix", n = ncol(beta),
                  note = "Number of columns in the input matrix equals the number of samples", stringsAsFactors = FALSE)
add_adm <- function(step, n, note = "") {
  adm <<- rbind(adm, data.frame(step = step, n = as.integer(n), note = note,
                                stringsAsFactors = FALSE))
}

ss <- tolower(trimws(as.character(clin$smoke_status)))
ss[!ss %in% c("never", "former", "current")] <- NA_character_
grp_all <- factor(ss, levels = c("never", "former", "current"))
add_adm("smoking status available", sum(!is.na(grp_all)),
        paste(names(table(grp_all)), table(grp_all), sep = "=", collapse = " "))

CV <- covars_usable(clin, tag = "S04b")
keep <- !is.na(grp_all) & stats::complete.cases(clin[, CV, drop = FALSE])
keep[is.na(keep)] <- FALSE
add_adm("complete covariates", sum(keep), paste(CV, collapse = ","))
add_adm("analysed (samples)", sum(keep), "Entered the status model")
if (sum(keep) < 100) stop("Too few samples with available smoking status (n < 100)")

beta <- beta[, keep, drop = FALSE]
clin <- clin[keep, , drop = FALSE]
grp  <- droplevels(grp_all[keep])
invisible(gc())

## ---------------------------------------------------------------------------
## 2. Probe filtering
## ---------------------------------------------------------------------------
if (USE_PF) {
  f_ann <- file.path(DATA_DIR, "probe_annotation.csv")
  if (!file.exists(f_ann)) stop("Missing probe_annotation.csv; run S03 first")
  ann <- utils::read.csv(f_ann, stringsAsFactors = FALSE,
                         colClasses = c(cpg = "character"))
  stopifnot(all(c("cpg", "keep_main") %in% colnames(ann)))
  keep_cg <- ann$cpg[as.logical(ann$keep_main)]
  hit <- intersect(keep_cg, rownames(beta))
  log_msg(sprintf("Probe QC: annotation keep_main=%d, overlap with matrix=%d (%.1f%%)",
                  length(keep_cg), length(hit), 100 * length(hit) / n_cpg_in))
  if (length(hit) < 0.5 * n_cpg_in) stop("Fewer than half of CpGs remain after probe filtering; check the annotation table")
  beta <- beta[hit, , drop = FALSE]
  add_adm("CpG after probe QC", nrow(beta),
          sprintf("Sex-chromosome and SNP-containing probes removed (from %d)", n_cpg_in))
} else {
  log_msg("!! Probe filter OFF")
  add_adm("CpG (no probe QC)", nrow(beta), "No filtering")
}
invisible(gc())

## ---------------------------------------------------------------------------
## 3. Missingness: drop above threshold, mean-impute the rest
## ---------------------------------------------------------------------------
na_cnt <- as.integer(base::rowSums(is.na(beta)))
n_drop <- sum(na_cnt > MAX_NA)
log_msg(sprintf("Missingness: %d CpGs have missing values (%.1f%%); %d with >%d missing values were dropped",
                sum(na_cnt > 0), 100 * mean(na_cnt > 0), n_drop, MAX_NA))
if (n_drop > 0) {
  beta <- beta[na_cnt <= MAX_NA, , drop = FALSE]
  na_cnt <- na_cnt[na_cnt <= MAX_NA]
}
add_adm("CpG after missingness filter", nrow(beta),
        sprintf("%d CpGs dropped due to >%d missing values", n_drop, MAX_NA))

n_imp <- sum(na_cnt > 0); n_imp_val <- sum(na_cnt)
if (n_imp > 0) {
  row_mean_b <- rowMeans(beta, na.rm = TRUE)
  pos <- which(is.na(beta), arr.ind = TRUE)
  if (nrow(pos)) beta[pos] <- row_mean_b[pos[, 1]]
  log_msg(sprintf("  Imputed: %d CpGs, %d missing values in total (%.3f%% of matrix)",
                  n_imp, n_imp_val, 100 * n_imp_val / length(beta)))
}
stopifnot(!anyNA(beta))
add_adm("CpG analysed", nrow(beta),
        sprintf("Mean imputation for <=%d missing values (%d CpGs affected)", MAX_NA, n_imp))

utils::write.csv(adm, file.path(RES_DIR, "s04b_admission.csv"), row.names = FALSE)
log_msg("Attrition:")
for (i in seq_len(nrow(adm))) {
  log_msg(sprintf("  %-32s %7d  %s", adm$step[i], adm$n[i], adm$note[i]))
}

## ---------------------------------------------------------------------------
## 4. Transpose the full cohort once for subsetting by cohort
## ---------------------------------------------------------------------------
Yt_all <- t(beta2m(beta))
stopifnot(identical(rownames(Yt_all), colnames(beta)))
log_msg(sprintf("Modelling scale: M-value ; full cohort n = %d ; CpG = %d",
                nrow(Yt_all), ncol(Yt_all)))
invisible(gc())

add_block <- function(X, M, tol = 1e-8) {
  M <- as.matrix(M); r0 <- qr(X, tol = tol)$rank; Xc <- X; kept <- logical(ncol(M))
  for (j in seq_len(ncol(M))) {
    Xn <- cbind(Xc, M[, j, drop = FALSE])   # drop=FALSE preserves the column name
    r1 <- qr(Xn, tol = tol)$rank
    if (r1 > r0) { Xc <- Xn; r0 <- r1; kept[j] <- TRUE }
  }
  list(X = Xc, keep = kept)
}

tss_matrix <- function(cl, min_n) {
  t1 <- as.character(cl$tss)
  tb <- table(t1)
  t2 <- ifelse(t1 %in% names(tb)[tb >= min_n], t1, "other")
  M <- stats::model.matrix(~ factor(t2))[, -1, drop = FALSE]
  colnames(M) <- paste0("tss", seq_len(ncol(M)))
  attr(M, "n_center") <- length(unique(t2))
  M
}

## ---------------------------------------------------------------------------
## 5. Full modelling for a single cohort
## ---------------------------------------------------------------------------
run_model <- function(idx, tag, use_tss, cvars, write_csv = TRUE) {
  cl <- clin[idx, , drop = FALSE]
  g  <- droplevels(grp[idx])
  Yt <- Yt_all[idx, , drop = FALSE]
  n  <- nrow(Yt)
  if (nlevels(g) < 2) { log_msg("[", tag, "] Single level, skipping"); return(NULL) }

  X0 <- build_covariates(cl, vars = cvars, tag = tag)
  if (use_tss && "tss" %in% colnames(cl)) {
    Ts <- tss_matrix(cl, TSS_MIN_N)
    ab <- add_block(X0, Ts)
    X0 <- ab$X
    log_msg(sprintf("[%s] TSS: %d centers + other, %d/%d columns usable",
                    tag, attr(Ts, "n_center"), sum(ab$keep), ncol(Ts)))
  }
  G <- stats::model.matrix(~ g)[, -1, drop = FALSE]
  colnames(G) <- paste0("vs_", levels(g)[-1])
  abg <- add_block(X0, G)
  X1 <- abg$X
  stopifnot(all(nzchar(colnames(X1))),
            all(c("vs_former", "vs_current") %in% colnames(X1)))

  pr0 <- qr_prep(X0); pr1 <- qr_prep(X1)
  dres <- n - pr1$rank; dgrp <- pr1$rank - pr0$rank
  if (dres < 10 || dgrp < 1) { log_msg("[", tag, "] Insufficient degrees of freedom, skipping"); return(NULL) }

  XtXinv <- solve(crossprod(X1))
  i_f <- match("vs_former", colnames(X1)); i_c <- match("vs_current", colnames(X1))
  q1 <- qr(X1)

  # Group means (beta scale)
  bsub <- beta[, idx, drop = FALSE]
  mg <- function(lv) { ii <- which(g == lv)
    if (length(ii)) rowMeans(bsub[, ii, drop = FALSE]) else rep(NA_real_, nrow(bsub)) }
  m_n <- mg("never"); m_f <- mg("former"); m_c <- mg("current")
  rm(bsub); invisible(gc())

  big <- chunk_idx(ncol(Yt), CHUNK_SIZE)
  log_msg(sprintf("[%s] n=%d (%s) ; rank M0=%d M1=%d ; df=%d/%d ; chunks %d",
                  tag, n, paste(sprintf("%s=%d", levels(g), as.integer(table(g))), collapse = " "),
                  pr0$rank, pr1$rank, dgrp, dres, length(big)))

  out <- vector("list", length(big))
  for (bi in seq_along(big)) {
    cols <- big[[bi]]
    Y <- Yt[, cols, drop = FALSE]
    r0 <- qr_rss(pr0, Y); r1 <- qr_rss(pr1, Y); r1[r1 <= 0] <- NA_real_
    Fst <- ((r0 - r1) / dgrp) / (r1 / dres)
    cf  <- qr.coef(q1, Y)
    s2  <- r1 / dres
    b_f <- cf[i_f, ]; b_c <- cf[i_c, ]
    se_f <- sqrt(XtXinv[i_f, i_f] * s2); se_c <- sqrt(XtXinv[i_c, i_c] * s2)
    b_d  <- b_c - b_f
    se_d <- sqrt((XtXinv[i_c, i_c] + XtXinv[i_f, i_f] - 2 * XtXinv[i_c, i_f]) * s2)
    out[[bi]] <- data.frame(
      cpg = colnames(Y),
      F_status = as.numeric(Fst),
      P_status = as.numeric(stats::pf(Fst, dgrp, dres, lower.tail = FALSE)),
      b_former_vs_never   = as.numeric(b_f),
      b_current_vs_never  = as.numeric(b_c),
      b_current_vs_former = as.numeric(b_d),
      P_former_vs_never   = 2 * stats::pt(-abs(b_f / se_f), dres),
      P_current_vs_never  = 2 * stats::pt(-abs(b_c / se_c), dres),
      P_current_vs_former = 2 * stats::pt(-abs(b_d / se_d), dres),
      stringsAsFactors = FALSE)
  }
  dm <- do.call(rbind, out)
  j <- match(dm$cpg, rownames(beta)); stopifnot(!anyNA(j))
  dm$mean_never <- m_n[j]; dm$mean_former <- m_f[j]; dm$mean_current <- m_c[j]
  dm$delta_beta <- pmax(dm$mean_never, dm$mean_former, dm$mean_current) -
                   pmin(dm$mean_never, dm$mean_former, dm$mean_current)
  dm$db_current_vs_never  <- dm$mean_current - dm$mean_never
  dm$db_former_vs_never   <- dm$mean_former  - dm$mean_never
  dm$db_current_vs_former <- dm$mean_current - dm$mean_former
  dm$n_missing <- na_cnt[j]
  dm$FDR_status <- stats::p.adjust(dm$P_status, method = "BH")
  for (v in c("P_former_vs_never", "P_current_vs_never", "P_current_vs_former")) {
    dm[[sub("^P_", "FDR_", v)]] <- stats::p.adjust(dm[[v]], method = "BH")
  }
  dm <- dm[order(dm$P_status), ]; rownames(dm) <- NULL

  n_sg <- sum(dm$FDR_status < FDR_CUT & dm$delta_beta >= EFFECT_SCREEN, na.rm = TRUE)
  n_fd <- sum(dm$FDR_status < FDR_CUT, na.rm = TRUE)
  log_msg(sprintf("[%s] FDR<%.2f = %d ; FDR<%.2f and Δβ>=%.2f = %d ; minP=%.2g",
                  tag, FDR_CUT, n_fd, FDR_CUT, EFFECT_SCREEN, n_sg, min(dm$P_status, na.rm = TRUE)))
  if (write_csv) {
    fn <- if (identical(tag, "all")) "smoke_assoc_cpg.csv" else
      sprintf("smoke_assoc_cpg_%s.csv", tag)
    utils::write.csv(dm, file.path(RES_DIR, fn), row.names = FALSE)
    log_msg("  Written: ", fn)
  }
  attr(dm, "meta") <- list(tag = tag, n = n, n_never = sum(g == "never"),
                           n_former = sum(g == "former"), n_current = sum(g == "current"),
                           n_sig = n_sg, n_fdr = n_fd, dgrp = dgrp, dres = dres,
                           tss = use_tss, cvars = cvars, grp = table(g))
  dm
}

## ---------------------------------------------------------------------------
## 6. Merged cohort (primary, for downstream) + no-TSS sensitivity
## ---------------------------------------------------------------------------
idx_all <- seq_len(nrow(clin))
log_msg("\n== Merged cohort (with TSS) ==")
res <- run_model(idx_all, "all", TRUE, CV)

res_ns <- NULL
if (USE_TSS && !SKIP_NOTSS) {
  log_msg("\n== Merged cohort (without TSS, sensitivity) ==")
  res_ns <- run_model(idx_all, "all", FALSE, CV, write_csv = FALSE)
  if (!is.null(res_ns)) {
    utils::write.csv(res_ns, file.path(RES_DIR, "smoke_assoc_cpg_noTSS.csv"), row.names = FALSE)
    # * The two tables are each sorted by P, so row orders differ; align by cpg before comparing *
    jj <- match(res$cpg, res_ns$cpg)
    stopifnot(!anyNA(jj))
    b1 <- res$b_current_vs_never
    b2 <- res_ns$b_current_vs_never[jj]
    s1 <- res$FDR_status < FDR_CUT
    s2 <- res_ns$FDR_status[jj] < FDR_CUT
    e1 <- s1 & res$delta_beta >= EFFECT_SCREEN
    e2 <- s2 & res_ns$delta_beta[jj] >= EFFECT_SCREEN
    sens <- data.frame(
      item = c("CpG analysed", "FDR<0.05", "FDR<0.05 & dbeta>=0.05",
               "beta correlation", "FDR hit overlap", "hits only with TSS",
               "hits only without TSS", "effect hit overlap"),
      with_TSS = c(nrow(res), sum(s1, na.rm = TRUE), sum(e1, na.rm = TRUE), NA,
                   sum(s1 & s2, na.rm = TRUE), sum(s1 & !s2, na.rm = TRUE),
                   sum(!s1 & s2, na.rm = TRUE), sum(e1 & e2, na.rm = TRUE)),
      without_TSS = c(nrow(res_ns), sum(s2, na.rm = TRUE), sum(e2, na.rm = TRUE), NA,
                      NA, NA, NA, NA), stringsAsFactors = FALSE)
    sens$with_TSS[4] <- round(stats::cor(b1, b2, use = "complete.obs"), 4)
    utils::write.csv(sens, file.path(RES_DIR, "s04b_sensitivity.csv"), row.names = FALSE)
    log_msg(sprintf("  Beta correlation between models %.4f ; FDR overlap %d (with TSS only %d, without TSS only %d)",
                    sens$with_TSS[4], sum(s1 & s2, na.rm = TRUE),
                    sum(s1 & !s2, na.rm = TRUE), sum(!s1 & s2, na.rm = TRUE)))
  }
}

## ---------------------------------------------------------------------------
## 7. Stratification: LUAD (primary analysis) / LUSC (exploratory)
## ---------------------------------------------------------------------------
res_sub <- list()
if (!SKIP_STRATUM && "histology" %in% colnames(clin)) {
  CV_s <- setdiff(CV, "histology")   # histology is constant within stratum and must be removed
  for (hs in c("LUAD", "LUSC")) {
    ii <- which(as.character(clin$histology) == hs)
    if (length(ii) < 50) { log_msg("\n== ", hs, ": n=", length(ii), " too few, skipping"); next }
    log_msg("\n== ", hs, " (n=", length(ii), ", with TSS) ==")
    r <- run_model(ii, hs, USE_TSS, CV_s)
    if (!is.null(r)) res_sub[[hs]] <- r
  }
}

## Summary table
meta_row <- function(r) {
  m <- attr(r, "meta")
  data.frame(stratum = m$tag, n = m$n, never = m$n_never, former = m$n_former,
             current = m$n_current, CpG = nrow(r), df_status = m$dgrp,
             df_resid = m$dres, FDR_05 = m$n_fdr, FDR_05_eff = m$n_sig,
             minP = signif(min(r$P_status, na.rm = TRUE), 3),
             TSS = m$tss, stringsAsFactors = FALSE)
}
summ <- meta_row(res)
if (length(res_sub)) summ <- rbind(summ, do.call(rbind, lapply(res_sub, meta_row)))
utils::write.csv(summ, file.path(RES_DIR, "s04b_stratum_summary.csv"), row.names = FALSE)
log_msg("\n== Summary across three cohorts ==")
for (i in seq_len(nrow(summ))) {
  log_msg(sprintf("  %-5s n=%3d (never=%2d) CpG=%d FDR<0.05=%6d  after-effect=%6d",
                  summ$stratum[i], summ$n[i], summ$never[i], summ$CpG[i],
                  summ$FDR_05[i], summ$FDR_05_eff[i]))
}

## Classic CpGs x three cohorts
all_res <- c(list(all = res), res_sub)
lm_rows <- list()
for (nm in names(all_res)) {
  r <- all_res[[nm]]
  for (cg in CLASSIC) {
    i <- match(cg, r$cpg)
    lm_rows[[length(lm_rows) + 1]] <- data.frame(
      stratum = nm, cpg = cg, in_test = !is.na(i),
      mean_never = if (is.na(i)) NA else r$mean_never[i],
      mean_former = if (is.na(i)) NA else r$mean_former[i],
      mean_current = if (is.na(i)) NA else r$mean_current[i],
      delta_beta = if (is.na(i)) NA else r$delta_beta[i],
      b_current_vs_never = if (is.na(i)) NA else r$b_current_vs_never[i],
      FDR_status = if (is.na(i)) NA else r$FDR_status[i],
      stringsAsFactors = FALSE)
  }
}
lmdf <- do.call(rbind, lm_rows)
lmw <- reshape(lmdf[, c("stratum", "cpg", "FDR_status", "delta_beta")],
               idvar = "cpg", timevar = "stratum", direction = "wide")
names(lmw) <- sub("FDR_status\\.", "FDR_", names(lmw))
names(lmw) <- sub("delta_beta\\.", "db_", names(lmw))
utils::write.csv(lmw, file.path(RES_DIR, "s04b_landmark_by_stratum.csv"), row.names = FALSE)
utils::write.csv(lmdf, file.path(RES_DIR, "s04b_landmark_long.csv"), row.names = FALSE)
log_msg("\n== Classic CpGs (FDR / Δβ by cohort) ==")
log_msg(sprintf("  %-13s %18s %18s %18s", "CpG", "all", "LUAD", "LUSC"))
for (cg in CLASSIC) {
  f <- function(nm) { x <- lmw[lmw$cpg == cg, ]
    v <- x[[paste0("FDR_", nm)]]; if (length(v) == 0) return("     -   ")
    if (is.na(v[1])) "  not tested " else sprintf("%8.3g/%.3f", v[1], x[[paste0("db_", nm)]][1]) }
  log_msg(sprintf("  %-13s %18s %18s %18s", cg, f("all"), f("LUAD"), f("LUSC")))
}

## ---------------------------------------------------------------------------
## 8. Merged table (status vs dose) and smoking score
## ---------------------------------------------------------------------------
sig <- res$FDR_status < FDR_CUT & res$delta_beta >= EFFECT_SCREEN

# Direction composition (dbeta is a range, so use "highest-mean / lowest-mean group" for clarity)
mx3 <- pmax(res$mean_never, res$mean_former, res$mean_current)
lo3 <- pmin(res$mean_never, res$mean_former, res$mean_current)
hi_g <- ifelse(sig & res$mean_never == mx3, "never",
               ifelse(sig & res$mean_former == mx3, "former", ifelse(sig, "current", NA)))
lo_g <- ifelse(sig & res$mean_never == lo3, "never",
               ifelse(sig & res$mean_former == lo3, "former", ifelse(sig, "current", NA)))
ct <- function(x) paste(sprintf("%s=%d", c("never", "former", "current"),
      as.integer(table(factor(x, levels = c("never", "former", "current"))))), collapse = " ")
log_msg("\nDirection composition (merged cohort): highest-mean group ", ct(hi_g), " ; lowest-mean group ", ct(lo_g))
log_msg(sprintf("  'Smoker hypomethylation' accounts for %d/%d = %.1f%%",
                sum(hi_g == "never", na.rm = TRUE), sum(sig, na.rm = TRUE),
                100 * sum(hi_g == "never", na.rm = TRUE) / max(1, sum(sig, na.rm = TRUE))))

f04 <- file.path(RES_DIR, "dose_assoc_cpg.csv")
if (file.exists(f04)) {
  d4 <- utils::read.csv(f04, stringsAsFactors = FALSE, colClasses = c(cpg = "character"))
  cm <- merge(res[, c("cpg", "delta_beta", "F_status", "P_status", "FDR_status",
                      "b_current_vs_never", "n_missing")],
              d4[, c("cpg", "dM_per_py", "F_nonlin", "P_nonlin", "FDR_nonlin")],
              by = "cpg", all = FALSE)
  names(cm)[names(cm) == "delta_beta"] <- "delta_beta_status"
  cm$status_hit <- cm$FDR_status < FDR_CUT
  cm$dose_hit   <- cm$FDR_nonlin < FDR_CUT
  cm <- cm[order(cm$P_status), ]
  utils::write.csv(cm, file.path(RES_DIR, "smoke_vs_dose_cpg.csv"), row.names = FALSE)
  log_msg("Merged table written: smoke_vs_dose_cpg.csv (", nrow(cm), " rows)")
  log_msg("  Overlap (significant status and significant dose nonlinearity) = ",
          sum(cm$status_hit & cm$dose_hit, na.rm = TRUE))
}

utils::write.csv(head(res, 2000)[, c("cpg", "mean_never", "mean_former", "mean_current",
                                     "delta_beta", "P_status", "FDR_status")],
                 file.path(RES_DIR, "smoke_group_means.csv"), row.names = FALSE)

ns_top <- min(500L, sum(sig, na.rm = TRUE))
if (ns_top >= 20) {
  sel <- which(sig)[seq_len(ns_top)]
  top_cg <- res$cpg[sel]
  sgn <- sign(res$db_current_vs_never[sel]); sgn[is.na(sgn) | sgn == 0] <- 1
  Z <- beta[top_cg, , drop = FALSE]
  Z <- (Z - rowMeans(Z)) / apply(Z, 1, stats::sd)
  score <- as.numeric(crossprod(sgn, Z) / length(top_cg))
  saveRDS(list(score = score, samples = colnames(beta), cpg = top_cg, sign = sgn,
               method = "top-N weighted z-score (current-vs-never); v3 merged-cohort TSS+QC"),
          file.path(RES_DIR, "SmokeScore.rds"))
  log_msg(sprintf("Smoking score written: SmokeScore.rds (%d CpGs)", length(top_cg)))
  log_msg("  Group means: ", paste(sprintf("%s=%.3f", names(tapply(score, grp, mean)),
                                    as.numeric(tapply(score, grp, mean))), collapse = " "))
}

## ---------------------------------------------------------------------------
## 9. Figures
## ---------------------------------------------------------------------------
save_fig("fig1b_volcano_status", function() {
  ok <- !is.na(res$P_status) & !is.na(res$delta_beta)
  fdr_ok <- res$FDR_status < FDR_CUT
  # Three-level coloring: both criteria / FDR only / the rest.
  # Using only "both criteria" would create a hard edge at dbeta=0.05, resembling a plotting error.
  col <- ifelse(fdr_ok & res$delta_beta >= EFFECT_SCREEN, "#B2182B",
                ifelse(fdr_ok, "#F2A07B", "#C9C9C9"))
  o <- order(fdr_ok, decreasing = FALSE)   # Grey points drawn first, red points overlaid on top
  graphics::plot(res$delta_beta[ok][o], -log10(res$P_status[ok][o]),
                 pch = 16, cex = 0.35, col = col[ok][o],
                 xlab = expression(Delta * beta ~ "(group range)"),
                 ylab = expression(-log[10] ~ (italic(P)[status])),
                 main = "Smoking status scan (merged, TSS-adjusted, probe-QC)", las = 1)
  graphics::abline(h = -log10(0.05), lty = 2, col = "grey40")
  n_eff <- sum(sig, na.rm = TRUE); n_fdr <- sum(fdr_ok, na.rm = TRUE)
  graphics::legend("topright", bty = "n", pch = 16, cex = 0.78,
                   col = c("#B2182B", "#F2A07B", "#C9C9C9"),
                   legend = c(sprintf("FDR<%.2f & d beta>=%.2f (n=%d)",
                                      FDR_CUT, EFFECT_SCREEN, n_eff),
                              sprintf("FDR<%.2f only (n=%d)", FDR_CUT, n_fdr - n_eff),
                              sprintf("others (n=%d)", sum(ok) - n_fdr)))
})

if (length(res_sub)) {
  save_fig("fig1d_stratum_landmark", function() {
    show <- lmw$cpg[rowSums(!is.na(lmw[, c("FDR_all", "FDR_LUAD", "FDR_LUSC")])) > 0]
    show <- head(show, 9)
    op <- par(mar = c(6.8, 4.6, 3, 1.2))   # Leave room at the bottom for vertical CpG labels
    on.exit(par(op), add = TRUE)
    cols <- c(all = "#7F7F7F", LUAD = "#B2182B", LUSC = "#2166AC")
    vv <- unlist(lmw[, c("FDR_all", "FDR_LUAD", "FDR_LUSC")])
    ylim <- c(max(1e-3, min(vv, na.rm = TRUE) * 0.7), 1.6)
    plot(NA, xlim = c(0.5, length(show) + 0.5), ylim = ylim, log = "y",
         xaxt = "n", xlab = "", ylab = "FDR (status association)",
         main = "Classic smoking CpGs by histological stratum", las = 1)
    graphics::abline(h = FDR_CUT, lty = 2, col = "grey30")
    for (k in seq_along(show)) {
      for (nm in names(cols)) {
        v <- lmw[[paste0("FDR_", nm)]][lmw$cpg == show[k]]
        if (length(v) && !is.na(v[1]) && v[1] > 0) {
          graphics::points(k + (match(nm, names(cols)) - 2) * 0.2, v[1],
                           pch = 16, cex = 1.15, col = cols[nm])
        }
      }
    }
    graphics::axis(1, at = seq_along(show), labels = show, las = 2, cex.axis = 0.72)
    # Legend at bottom-left (top rows are mostly points near 1, so top-right would overlap points)
    graphics::legend("bottomleft", bty = "n", pch = 16, col = cols,
                     legend = names(cols), cex = 0.8, horiz = TRUE)
    graphics::mtext("dashed line: FDR = 0.05", side = 3, line = 0.2,
                    cex = 0.68, col = "grey35")
  })
}

S04B_OUT <- list(merged = summ[1, ], stratum = summ, landmark = lmw,
                 n_cpg = nrow(res), n_imputed_cpg = n_imp, n_dropped_na = n_drop)
log_msg(sprintf("\nS04b v3 completed in %.1f s",
                as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
