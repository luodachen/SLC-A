# =============================================================================
# F6a_external_base_tcga.R  —  The ever-vs-never baseline in TCGA-LUAD
# -----------------------------------------------------------------------------
# Why this step is needed:
#   GSE39279 (CURELUNG) has only smoker yes/no, with no former/current distinction and no pack-year.
#   The main analysis (S04b) is a three-group F test (never/former/current); comparing it directly with the external binary classification
#   would compare two different models with incomparable numbers. So we first run the **same model containing only ever/never** on TCGA-LUAD
#   to obtain a "like-for-like baseline", then compare item by item with the external cohort.
#
# Differences from S04b (must be written into Methods):
#   1. Grouping: three levels → two (ever = former + current)
#   2. Statistic: three-group F test → two-group t test (equivalent to F with two groups)
#   3. Covariates, probe set, missing-data rules, FDR method and effect-size threshold are unchanged
#   4. delta_beta remains |mean_ever − mean_never| (with two levels the range equals the absolute difference)
#
# The order must replicate S04b: **first perform missing-data filtering and imputation on the full sample (769 cases, all histologies),
# then stratify to LUAD**. If missingness were computed on the LUAD subset, the number of testable CpGs would become 291,457,
# which is a different denominator from the main analysis (277,380).
#
# Output:
#   03_results/ext_tcga_base_summary.csv   model-level summary
#   03_results/ext_tcga_base_panel.csv     7-CpG coefficients and FDR
#   03_results/ext_tcga_base_dmp.rds       all-CpG results (for intersection with external data)
# =============================================================================

suppressWarnings(suppressMessages({ library(data.table) }))

ROOT <- normalizePath(if (file.exists("01_data/processed/beta_clean.rds")) "." else "..")
RES  <- file.path(ROOT, "03_results")
say  <- function(...) cat(sprintf(...), "\n", sep = "")

FDR_CUT       <- 0.05
EFFECT_SCREEN <- 0.05
MAX_NA        <- as.integer(Sys.getenv("SLC_S04B_MAXNA", "5"))
TSS_MIN_N     <- 10L

PAN <- c("cg05575921", "cg03636183", "cg21161138", "cg21566642",
         "cg09935388", "cg06126421", "cg01940273")

say("[1/5] Reading clinical and methylation data")
cl <- readRDS(file.path(ROOT, "01_data/processed/clinical_clean.rds"))
for (v in c("age", "cp_epi", "cp_fibro", "cp_immune", "pack_year"))
  if (v %in% names(cl)) cl[[v]] <- suppressWarnings(as.numeric(cl[[v]]))

need <- c("age", "sex", "stage", "histology", "cp_epi", "cp_immune", "tss")
base <- cl[cl$smoke_status %in% c("never", "former", "current") &
             stats::complete.cases(cl[, need]), ]
say("      complete covariates, all histologies: %d (never %d / former %d / current %d)",
    nrow(base), sum(base$smoke_status == "never"),
    sum(base$smoke_status == "former"), sum(base$smoke_status == "current"))

beta <- readRDS(file.path(ROOT, "01_data/processed/beta_clean.rds"))
pk <- readRDS(file.path(ROOT, "01_data/processed/probe_keep_main.rds"))
if (is.logical(pk)) pk <- names(pk)[pk]
cpg <- intersect(rownames(beta), pk)
say("      probe_keep_main ∩ beta: %d", length(cpg))

say("[2/5] Missing-data filtering (on all complete-covariate samples, replicating S04b)")
Yall <- beta[cpg, base$sample_id, drop = FALSE]
na_cnt <- as.integer(rowSums(is.na(Yall)))
say("      CpGs with missing values: %d (%.1f%%), >%d removed: %d",
    sum(na_cnt > 0), 100 * mean(na_cnt > 0), MAX_NA, sum(na_cnt > MAX_NA))
Yall <- Yall[na_cnt <= MAX_NA, , drop = FALSE]
na_cnt <- na_cnt[na_cnt <= MAX_NA]
if (anyNA(Yall)) {
  rm_b <- rowMeans(Yall, na.rm = TRUE)
  pos  <- which(is.na(Yall), arr.ind = TRUE)
  Yall[pos] <- rm_b[pos[, 1]]
}
stopifnot(!anyNA(Yall))
say("      testable CpGs: %d (imputed %d CpGs / %d values)",
    nrow(Yall), sum(na_cnt > 0), sum(na_cnt))
if (nrow(Yall) != 277380)
  say("      !! Note: testable CpGs = %d, different from the main analysis (277,380) (%+d)",
      nrow(Yall), nrow(Yall) - 277380)

say("[3/5] Selecting LUAD and building the design matrix (ever = former + current)")
X <- base[base$histology == "LUAD", ]
X$grp  <- ifelse(X$smoke_status == "never", "never", "ever")
X$ever <- as.integer(X$grp == "ever")
say("      LUAD: %d (never %d / ever %d)", nrow(X), sum(X$ever == 0), sum(X$ever == 1))

tb  <- table(X$tss)
big <- names(tb)[tb >= TSS_MIN_N]
X$tssf <- factor(ifelse(X$tss %in% big, X$tss, "other"))
X$tssf <- stats::relevel(X$tssf, ref = names(sort(table(X$tssf), decreasing = TRUE))[1])
X$sex_m <- as.integer(X$sex == "male")
X$stage_c <- factor(ifelse(X$stage %in% c("I", "IA", "IB"), "I",
                    ifelse(X$stage %in% c("II", "IIA", "IIB"), "II", "III_IV")))
say("      TSS: %d centres with >= %d cases + other (other n=%d)",
    length(big), TSS_MIN_N, sum(X$tssf == "other"))

mm <- stats::model.matrix(~ ever + age + sex_m + stage_c + cp_epi + cp_immune + tssf,
                          data = X)
say("      design matrix %d × %d (rank %d)", nrow(mm), ncol(mm), qr(mm)$rank)
stopifnot(qr(mm)$rank == ncol(mm))

say("[4/5] Bulk OLS (ordinary t tests, not moderated, to keep FDR comparable)")
Yt  <- t(Yall[, X$sample_id, drop = FALSE])
qrX <- qr(mm)
cf  <- qr.coef(qrX, Yt)
res <- qr.resid(qrX, Yt)
rss <- colSums(res^2)
df  <- nrow(mm) - qrX$rank
rm(res); invisible(gc())
XtXinv <- chol2inv(qrX$qr)
j  <- which(colnames(mm) == "ever")
b  <- cf[j, ]
se <- sqrt(XtXinv[j, j] * rss / df)
P  <- 2 * stats::pt(-abs(b / se), df)

m_ev <- colMeans(Yt[X$ever == 1, , drop = FALSE])
m_nv <- colMeans(Yt[X$ever == 0, , drop = FALSE])

dt <- data.table(cpg = colnames(Yt), n_missing = na_cnt,
                 b_ever = as.numeric(b), se = as.numeric(se), P = as.numeric(P),
                 mean_ever = as.numeric(m_ev), mean_never = as.numeric(m_nv))
dt[, db := mean_ever - mean_never]
dt[, abs_db := abs(db)]
dt[, FDR := stats::p.adjust(P, method = "BH")]
setorder(dt, P)

n_fdr  <- sum(dt$FDR < FDR_CUT, na.rm = TRUE)
n_dual <- sum(dt$FDR < FDR_CUT & dt$abs_db >= EFFECT_SCREEN, na.rm = TRUE)
n_hypo <- sum(dt$FDR < FDR_CUT & dt$abs_db >= EFFECT_SCREEN & dt$db < 0, na.rm = TRUE)
say("      FDR<%.2f = %d ; dual criterion = %d ; hypomethylated %d (%.1f%%)",
    FDR_CUT, n_fdr, n_dual, n_hypo, 100 * n_hypo / max(n_dual, 1))
say("      maximum |db| across all CpGs = %.4f (%s, FDR %.3g)", max(dt$abs_db),
    dt$cpg[which.max(dt$abs_db)], dt$FDR[which.max(dt$abs_db)])

s1 <- data.table(
  cohort = "TCGA-LUAD", contrast = "ever vs never",
  n = nrow(X), n_never = sum(X$ever == 0), n_ever = sum(X$ever == 1),
  n_cpg = nrow(dt), n_fdr05 = n_fdr, n_dual = n_dual,
  pct_hypo = round(100 * n_hypo / max(n_dual, 1), 1),
  min_fdr = signif(min(dt$FDR), 3),
  n_fdr_lt_1e3 = sum(dt$FDR < 1e-3, na.rm = TRUE),
  max_abs_db = round(max(dt$abs_db), 4),
  cpg_max_abs_db = dt$cpg[which.max(dt$abs_db)],
  fdr_of_max_abs_db = signif(dt$FDR[which.max(dt$abs_db)], 3),
  max_abs_db_of_dual = if (n_dual > 0)
    round(max(dt[FDR < FDR_CUT & abs_db >= EFFECT_SCREEN, abs_db]), 4) else NA_real_)
print(s1)

say("[5/5] 7-CpG panel")
p <- dt[cpg %in% PAN]
miss <- setdiff(PAN, p$cpg)
if (length(miss)) say("      missing CpGs: %s", paste(miss, collapse = ", "))
print(p[, .(cpg, n_missing, b_ever = round(b_ever, 4), abs_db = round(abs_db, 4),
            P = signif(P, 3), FDR = signif(FDR, 3))], row.names = FALSE)

utils::write.csv(s1, file.path(RES, "ext_tcga_base_summary.csv"), row.names = FALSE)
utils::write.csv(p,  file.path(RES, "ext_tcga_base_panel.csv"),   row.names = FALSE)
saveRDS(as.data.frame(dt), file.path(RES, "ext_tcga_base_dmp.rds"))
say("Wrote 03_results/ext_tcga_base_*")
