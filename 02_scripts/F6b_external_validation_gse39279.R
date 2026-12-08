# =============================================================================
# F6b_external_validation_gse39279.R  —  External cohort GSE39279 (CURELUNG) validation
# -----------------------------------------------------------------------------
# Dataset: GSE39279, Illumina 450K, multicentre NSCLC (Sandoval 2013 JCO)
#   444 tumour samples (339 LUAD + 82 LUSC + 18 LCC + 5 other) + 25 normal lung
#   smoking field only has smoker yes/no (no pack-year, no former/current distinction)
#
# What can and cannot be validated (fixed here before writing into Limitations):
#   ✓ Claim 1: the existence and scale of smoking-related DMPs (like-for-like ever-vs-never comparison with TCGA)
#   ✓ Claim 2: these DMPs can be explained by cell composition (7-CpG score × EpiDISH fractions)
#   ✗ Claim 3: no dose (pack-year) structure — the external cohort has no continuous dose, so this cannot be validated
#   ✗ Centre effects — GEO provides no centre field, so TSS cannot be adjusted for
#
# Comparability handling with TCGA:
#   - Probe set: intersect with the TCGA baseline (cpg column of ext_tcga_base_dmp.rds)
#   - Missing-data rule: remove CpGs with >5 missing values, impute the rest by row means (as in S04b / F6a)
#   - Model: ever + age + sex + stage + cp_epi + cp_immune (TSS term removed)
#   - Criterion: FDR(BH) < 0.05 and |Δβ| ≥ 0.05 (same threshold)
#   - Normalisation: **not performed**. Reason below — within-platform between-group comparison is valid; forcibly mapping to the TCGA
#     distribution would introduce a new, unverifiable degree of freedom. However, a β-distribution comparison (QC) must be reported.
#
# Output (03_results/):
#   ext_gse39279_summary.csv      model-level summary
#   ext_gse39279_qc.csv           β-distribution comparison + composition comparison
#   ext_gse39279_overlap.csv      overlap with TCGA DMPs and sign concordance
#   ext_gse39279_panel.csv        7-CpG coefficients
#   ext_gse39279_panel_comp.csv   panel score × composition (the core of Fig 4B replication)
# =============================================================================

suppressWarnings(suppressMessages({
  library(data.table)
  library(EpiDISH)
}))

ROOT <- normalizePath(if (file.exists("01_data/processed/beta_clean.rds")) "." else "..")
RES  <- file.path(ROOT, "03_results")
EXT  <- file.path(ROOT, "01_data/external/GSE39279")
say  <- function(...) cat(sprintf(...), "\n", sep = "")

FDR_CUT <- 0.05
EFFECT  <- 0.05
MAX_NA  <- 5L
N_ROW_TOTAL  <- 485577L   # actual number of data rows (wc -l 485,656 = 77 header lines + 1 column-name line + 485,577 data rows + 1 end line)

PAN <- c("cg05575921", "cg03636183", "cg21161138", "cg21566642",
         "cg09935388", "cg06126421", "cg01940273")

# ---------------------------------------------------------------------------
# 1. Phenotypes
# ---------------------------------------------------------------------------
say("[1/6] Phenotypes")
ph <- fread(file.path(EXT, "gse39279_pheno.csv"))
setnames(ph, c("nsclc_type", "stage", "smoker", "gender", "curep_code"),
             c("hist", "stage", "smoker", "sex", "patient"))
ph[, is_luad := grepl("adeno", hist, ignore.case = TRUE)]
ph[, is_norm := grepl("normal", hist, ignore.case = TRUE) |
                grepl("normal", tolower(source))]
ph[, grp := fifelse(tolower(smoker) == "yes", "ever",
             fifelse(tolower(smoker) == "no", "never", NA_character_))]
say("      total samples %d ; LUAD %d ; normal lung %d", nrow(ph), sum(ph$is_luad), sum(ph$is_norm))
say("      LUAD smoking status: never %d / ever %d / NA %d",
    sum(ph$is_luad & ph$grp == "never", na.rm = TRUE),
    sum(ph$is_luad & ph$grp == "ever",  na.rm = TRUE),
    sum(ph$is_luad & is.na(ph$grp)))
# Note: the abstract reports 339 LUAD (from the original 490-case multicentre cohort), while GEO actually provides 444 cases,
# of which LUAD 322 + LUSC 122. Assert against the observed data, not literature counts.
stopifnot(nrow(ph) == 444, sum(ph$is_luad) == 322, sum(ph$is_norm) == 0)
ph[, age := suppressWarnings(as.numeric(age))]   # one case has age = "unknown"

# ---------------------------------------------------------------------------
# 2. Read the matrix
# ---------------------------------------------------------------------------
say("[2/6] Reading the series matrix (~2.5 GB uncompressed)")
f <- file.path(EXT, "GSE39279_series_matrix.txt.gz")
con <- gzfile(f, "rt")
skip <- 0L
repeat {
  ln <- readLines(con, n = 1L, warn = FALSE)
  if (!length(ln)) stop("table_begin not found")
  skip <- skip + 1L
  if (startsWith(ln, "!series_matrix_table_begin")) break
}
close(con)
say("      table starts at line %d", skip)

# Reading 485k rows with a single fread() can fail with a segfault (seen with data.table 1.18.x
# under R 4.5.x: 200k rows fine, 480k SIGSEGV), so the file is read in chunks and concatenated.
CHUNK <- 100000L
lst <- vector("list", ceiling(N_ROW_TOTAL / CHUNK))
for (k in seq_along(lst)) {
  st <- if (k == 1L) skip else skip + 1L + (k - 1L) * CHUNK   # when k=1, skip points to the column-name line
  lst[[k]] <- fread(f, skip = st, header = (k == 1L), sep = "\t",
                    na.strings = c("NA", "NaN", "null"), data.table = TRUE,
                    nrows = CHUNK, check.names = FALSE, showProgress = FALSE)
  say("      chunk %d/%d: skip=%d, cumulative %d rows", k, length(lst), st, sum(vapply(lst[seq_len(k)], nrow, 0L)))
}
beta <- rbindlist(lst, use.names = FALSE, fill = TRUE)
rm(lst); invisible(gc())

# Remove any "!series_matrix_table_end" line that may have been read in
bad <- is.na(beta[[1]]) | !nzchar(as.character(beta[[1]])) |
       startsWith(as.character(beta[[1]]), "!")
if (any(bad)) { say("      removed %d non-data rows", sum(bad)); beta <- beta[!bad] }
ch <- which(vapply(beta, is.character, TRUE)); ch <- setdiff(ch, 1L)
if (length(ch)) { for (j in ch) set(beta, j = j, value = as.numeric(beta[[j]]))
                  say("      converted %d character columns to numeric", length(ch)) }
say("      matrix %d × %d (first column %s)", nrow(beta), ncol(beta) - 1, names(beta)[1])
stopifnot(nrow(beta) == N_ROW_TOTAL)
say("      first column NA %d ; 2nd column NA %d ; 3rd column NA %d",
    sum(is.na(beta[[1]])), sum(is.na(beta[[2]])), sum(is.na(beta[[3]])))
cpg_id <- as.character(beta[[1]])
stopifnot(!anyDuplicated(cpg_id))        # no duplicated rows after chunk concatenation
say("      first/last probe: %s / %s; duplicates %d", cpg_id[1], cpg_id[length(cpg_id)],
    sum(duplicated(cpg_id)))
beta <- as.matrix(beta[, 2:ncol(beta), with = FALSE])
rownames(beta) <- cpg_id
colnames(beta) <- sub('"', "", colnames(beta))
rm(cpg_id); invisible(gc())

# ---------------------------------------------------------------------------
# 3. QC: β-distribution comparison (prerequisite for not normalising)
# ---------------------------------------------------------------------------
say("[3/6] β-distribution QC")
q_tcga <- as.data.table(readRDS(file.path(RES, "ext_tcga_base_dmp.rds")))
tcga_cpg <- q_tcga$cpg
cmn <- intersect(rownames(beta), tcga_cpg)
say("      probes shared with the TCGA baseline: %d / TCGA %d / external %d",
    length(cmn), length(tcga_cpg), nrow(beta))

na_samp <- colMeans(is.na(beta[cmn, , drop = FALSE]))   # missing fraction per sample (to detect bad samples)
say("      sample-level missingness: median %.4f ; max %.4f (%s)",
    median(na_samp), max(na_samp), names(which.max(na_samp)))

qc <- data.table(
  cohort = c("TCGA-LUAD", "GSE39279"),
  n_cpg_total = c(length(tcga_cpg), nrow(beta)),
  n_cpg_shared = length(cmn),
  med_beta = c(NA_real_, median(beta[cmn, ], na.rm = TRUE)),
  q25_beta = c(NA_real_, quantile(beta[cmn, ], .25, na.rm = TRUE)),
  q75_beta = c(NA_real_, quantile(beta[cmn, ], .75, na.rm = TRUE)),
  frac_na = c(NA_real_, mean(is.na(beta[cmn, ]))),
  na_samp_median = c(NA_real_, median(na_samp)),
  na_samp_max = c(NA_real_, max(na_samp)))
print(qc)

# ---------------------------------------------------------------------------
# 4. Subset + missing-data filtering + imputation (as in S04b / F6a)
# ---------------------------------------------------------------------------
say("[4/6] Building the design matrix")
X <- ph[is_luad == TRUE & !is.na(grp) & !is.na(age) & !is.na(sex)]
say("      LUAD with status+age+sex: %d (never %d / ever %d)",
    nrow(X), sum(X$grp == "never"), sum(X$grp == "ever"))

X[, stage_c := factor(fcase(stage %in% c("I", "IA", "IB"), "I",
                            stage %in% c("II", "IIA", "IIB"), "II",
                            default = "III_IV"),
                      levels = c("I", "II", "III_IV"))]
X[, ever  := as.integer(grp == "ever")]
X[, sex_m := as.integer(tolower(sex) == "male")]

Y <- beta[cmn, X$gsm, drop = FALSE]
na_cnt <- as.integer(rowSums(is.na(Y)))
say("      CpGs with missing values %d (%.1f%%), >%d removed %d",
    sum(na_cnt > 0), 100 * mean(na_cnt > 0), MAX_NA, sum(na_cnt > MAX_NA))
Y <- Y[na_cnt <= MAX_NA, , drop = FALSE]
na_cnt <- na_cnt[na_cnt <= MAX_NA]
if (anyNA(Y)) {
  rm_b <- rowMeans(Y, na.rm = TRUE)
  pos  <- which(is.na(Y), arr.ind = TRUE)
  Y[pos] <- rm_b[pos[, 1]]
}
stopifnot(!anyNA(Y))
say("      testable CpGs %d", nrow(Y))

# EpiDISH: three solid-tissue compartments (with a solid-tissue reference, the same reference matrix as on the TCGA side)
say("[5/6] EpiDISH three compartments")
ref1 <- EpiDISH::centEpiFibIC.m
cmn2 <- intersect(rownames(ref1), rownames(beta))
say("      IDOL reference probe intersection %d / %d", length(cmn2), nrow(ref1))
f1 <- EpiDISH::epidish(beta.m = beta[cmn2, X$gsm, drop = FALSE],
                       ref.m = ref1[cmn2, , drop = FALSE], method = "RPC")$estF
stopifnot(nrow(f1) == nrow(X))
X[, `:=`(cp_epi = f1[, "Epi"], cp_fibro = f1[, "Fib"], cp_immune = f1[, "IC"])]
print(summary(X[, .(cp_epi, cp_fibro, cp_immune)]))

mm <- model.matrix(~ ever + age + sex_m + stage_c + cp_epi + cp_immune, data = X)
say("      design matrix %d × %d (rank %d)", nrow(mm), ncol(mm), qr(mm)$rank)
stopifnot(qr(mm)$rank == ncol(mm))

# ---------------------------------------------------------------------------
# 6. Bulk OLS
# ---------------------------------------------------------------------------
say("[6/6] Bulk OLS")
Yt  <- t(Y)
rr  <- qr(mm)
cf  <- qr.coef(rr, Yt)
rs  <- qr.resid(rr, Yt)
rss <- colSums(rs^2)
df  <- nrow(mm) - rr$rank
rm(rs); invisible(gc())
XtXinv <- chol2inv(rr$qr)
j  <- which(colnames(mm) == "ever")
b  <- cf[j, ]
se <- sqrt(XtXinv[j, j] * rss / df)
P  <- 2 * pt(-abs(b / se), df)
m_ev <- colMeans(Yt[X$ever == 1, , drop = FALSE])
m_nv <- colMeans(Yt[X$ever == 0, , drop = FALSE])

dt <- data.table(cpg = colnames(Yt), b_ever = as.numeric(b), P = as.numeric(P),
                 mean_ever = as.numeric(m_ev), mean_never = as.numeric(m_nv))
dt[, db := mean_ever - mean_never]
dt[, abs_db := abs(db)]
dt[, FDR := p.adjust(P, method = "BH")]
setorder(dt, P)

n_fdr  <- sum(dt$FDR < FDR_CUT)
n_dual <- sum(dt$FDR < FDR_CUT & dt$abs_db >= EFFECT)
n_hypo <- sum(dt$FDR < FDR_CUT & dt$abs_db >= EFFECT & dt$db < 0)
say("      FDR<%.2f = %d ; dual criterion = %d ; hypomethylated %d (%.1f%%)",
    FDR_CUT, n_fdr, n_dual, n_hypo, 100 * n_hypo / max(n_dual, 1))

pan_missing <- setdiff(PAN, dt$cpg)    # 7-CpG panel members removed by MAX_NA filtering
say("      7-CpG panel members not entering the test: %s",
    if (length(pan_missing)) paste(pan_missing, collapse = ", ") else "none")

# ---- Minimum detectable |delta beta| (the detection floor quoted in the Discussion)
# With only 43 never-smokers the ever-vs-never contrast cannot resolve small effects.
# Two-sided two-sample approximation: MDE = (z_{1-alpha/2} + z_{power}) * SE, where SE is the
# median model SE of the contrast over testable CpGs and alpha is the nominal P at which the
# BH procedure first reaches FDR < 0.05 (i.e. the threshold the hits were actually called at).
p_cut  <- suppressWarnings(max(dt$P[dt$FDR < FDR_CUT], na.rm = TRUE))
if (!is.finite(p_cut)) p_cut <- 0.05
med_se <- stats::median(se, na.rm = TRUE)
mde_80 <- (stats::qnorm(1 - p_cut / 2) + stats::qnorm(0.80)) * med_se
mde_80_bonf <- (stats::qnorm(1 - 0.05 / (2 * nrow(dt))) + stats::qnorm(0.80)) * med_se
s_mde <- data.table(cohort = "GSE39279 (CURELUNG)", contrast = "ever vs never",
                    n_never = sum(X$ever == 0), n_ever = sum(X$ever == 1),
                    n_cpg = nrow(dt),
                    median_se = round(med_se, 5),
                    bh_p_cut = signif(p_cut, 3),
                    power = 0.80,
                    mde_abs_db_bh = round(mde_80, 3),
                    mde_abs_db_bonferroni = round(mde_80_bonf, 3))
print(s_mde)
fwrite(s_mde, file.path(RES, "ext_gse39279_mde.csv"))
say("      detection floor: median SE %.4f ; BH P cut %.2e ; MDE(80%%) %.3f (Bonferroni %.3f)",
    med_se, p_cut, mde_80, mde_80_bonf)

s2 <- data.table(cohort = "GSE39279 (CURELUNG)", contrast = "ever vs never",
                 n = nrow(X), n_never = sum(X$ever == 0), n_ever = sum(X$ever == 1),
                 n_cpg = nrow(dt), n_fdr05 = n_fdr, n_dual = n_dual,
                 pct_hypo = round(100 * n_hypo / max(n_dual, 1), 1),
                 min_fdr = signif(min(dt$FDR), 3),
                 n_fdr_lt_1e3 = sum(dt$FDR < 1e-3),
                 max_abs_db = round(max(dt$abs_db), 4),
                 cpg_max_abs_db = dt$cpg[which.max(dt$abs_db)],
                 fdr_of_max_abs_db = signif(dt$FDR[which.max(dt$abs_db)], 3),
                 max_abs_db_of_dual = if (n_dual > 0)
                   round(max(dt[FDR < FDR_CUT & abs_db >= EFFECT, abs_db]), 4) else NA_real_,
                 pan_in_test = length(intersect(PAN, dt$cpg)),
                 pan_missing = paste(pan_missing, collapse = ";"))
print(s2)

# ---- Overlap and sign concordance (bidirectional, to avoid ambiguity about "which side defines a hit")
tc_dual <- q_tcga[FDR < FDR_CUT & abs_db >= EFFECT]
dt_dual <- dt[FDR < FDR_CUT & abs_db >= EFFECT]

ov <- merge(dt_dual[, .(cpg, b_ext = b_ever, fdr_ext = FDR)],
            tc_dual[, .(cpg, b_tcga = b_ever, fdr_tcga = FDR)], by = "cpg")
ov[, same_sign := sign(b_ext) == sign(b_tcga)]
exp_n <- nrow(dt_dual) * nrow(tc_dual) / nrow(dt)     # expected overlap assuming uniform distribution over testable CpGs
ft <- fisher.test(matrix(c(nrow(ov), nrow(dt_dual) - nrow(ov),
                           nrow(tc_dual) - nrow(ov),
                           nrow(dt) - nrow(dt_dual) - nrow(tc_dual) + nrow(ov)), 2))
o1 <- data.table(
  n_dual_tcga = nrow(tc_dual), n_dual_ext = nrow(dt_dual),
  n_overlap = nrow(ov),
  pct_of_ext_dual = round(100 * nrow(ov) / max(nrow(dt_dual), 1), 1),
  expected_overlap = round(exp_n, 1),
  fold_enrichment = round(nrow(ov) / exp_n, 1),
  fisher_OR = round(unname(ft$estimate), 1),
  fisher_P = ifelse(ft$p.value < 2.2e-16, "<2.2e-16", format(signif(ft$p.value, 3))),
  n_same_sign = sum(ov$same_sign),
  pct_same_sign = round(100 * mean(ov$same_sign), 1),
  r_beta = round(cor(ov$b_ext, ov$b_tcga), 3),
  rho_beta = round(cor(ov$b_ext, ov$b_tcga, method = "spearman"), 3))
print(o1)

# Reverse direction: whether TCGA dual-criterion hits replicate externally
rv <- merge(tc_dual[, .(cpg, b_tcga = b_ever, fdr_tcga = FDR, abs_db_tcga = abs_db)],
            dt[, .(cpg, b_ext = b_ever, fdr_ext = FDR, abs_db_ext = abs_db)], by = "cpg")
rv[, same_sign := sign(b_ext) == sign(b_tcga)]
rv[, repro_dual := fdr_ext < FDR_CUT & abs_db_ext >= EFFECT & same_sign]
rv[, fdr05_samesign := fdr_ext < FDR_CUT & same_sign]
# Attenuation: slope of external effects relative to TCGA (<1 indicates systematic shrinkage, not direction reversal)
att <- unname(coef(lm(b_ext ~ b_tcga, data = rv))[2])
o3 <- data.table(direction = "TCGA dual -> GSE39279",
                 n_tcga_dual_tested = nrow(rv),
                 n_repro_dual_samesign = sum(rv$repro_dual),
                 pct_repro_dual = round(100 * mean(rv$repro_dual), 1),
                 n_fdr05_samesign = sum(rv$fdr05_samesign),
                 pct_fdr05_samesign = round(100 * mean(rv$fdr05_samesign), 1),
                 pct_same_sign_all = round(100 * mean(rv$same_sign), 1),
                 attenuation_slope = round(att, 3),
                 median_abs_db_ext = round(median(rv$abs_db_ext), 4),
                 median_abs_db_tcga = round(median(rv$abs_db_tcga), 4))
print(o3)

# Replication rate stratified by TCGA effect size (answering "why only 8% replicate": power/attenuation or direction reversal)
brk <- c(EFFECT, 0.075, 0.10, 0.15, Inf)
rv[, bin := cut(abs_db_tcga, breaks = brk, right = FALSE,
                labels = c("[0.05,0.075)", "[0.075,0.10)", "[0.10,0.15)", ">=0.15"))]
by_eff <- rv[, .(n = .N,
                 pct_fdr05_samesign = round(100 * mean(fdr05_samesign), 1),
                 pct_repro_dual     = round(100 * mean(repro_dual), 1),
                 median_abs_db_ext  = round(median(abs_db_ext), 4),
                 median_abs_db_tcga = round(median(abs_db_tcga), 4)), by = bin]
setorder(by_eff, bin)
print(by_eff)

# Background: sign concordance for the full external table (not limited to TCGA hits)
ov2 <- merge(dt[, .(cpg, b_ever_ext = b_ever, FDR_ext = FDR)],
             q_tcga[, .(cpg, b_ever_tcga = b_ever, FDR_tcga = FDR)], by = "cpg")
ov2[, same_sign := sign(b_ever_ext) == sign(b_ever_tcga)]
o2 <- data.table(background = "all shared CpG",
                 n = nrow(ov2),
                 pct_same_sign = round(100 * mean(ov2$same_sign), 1),
                 rho_beta = round(cor(ov2$b_ever_ext, ov2$b_ever_tcga, method = "spearman"), 3))
print(o2)

# ---- 7-CpG panel
say("7-CpG panel")
pn <- dt[cpg %in% PAN]
print(pn[, .(cpg, b_ever = round(b_ever, 4), abs_db = round(abs_db, 4),
             P = signif(P, 3), FDR = signif(FDR, 3))], row.names = FALSE)

# ---- Panel score × composition (the core of Fig 4B replication: whether the never group is not weaker than ever)
say("Panel score × composition")
pan_ok <- intersect(PAN, rownames(beta))
say("      available CpGs %d / 7: %s", length(pan_ok),
    paste(setdiff(PAN, pan_ok), collapse = ", "))
M <- beta[pan_ok, X$gsm, drop = FALSE]
if (anyNA(M)) {
  for (i in seq_len(nrow(M))) { v <- M[i, ]; v[is.na(v)] <- mean(v, na.rm = TRUE); M[i, ] <- v }
}
X[, score := colMeans(-M)]
pc <- rbindlist(lapply(c("cp_immune", "cp_epi", "cp_fibro"), function(y) {
  rbindlist(lapply(c("ever", "never"), function(g) {
    z <- X[grp == g]
    ct <- cor.test(z$score, z[[y]])
    data.table(response = y, group = g, n = nrow(z),
               r = round(unname(ct$estimate), 3), P = signif(ct$p.value, 3))
  }))
}))
print(pc)
# Slope interaction (whether the lines can be overlaid)
inter <- rbindlist(lapply(c("cp_immune", "cp_epi", "cp_fibro"), function(y) {
  m <- lm(as.formula(sprintf("score ~ %s * ever", y)), data = X)
  s <- summary(m)$coefficients
  k <- grep(":", rownames(s), value = TRUE)
  data.table(response = y, term = k,
             beta_int = round(s[k, 1], 4), P_int = signif(s[k, 4], 3))
}))
print(inter)

# ---- Write out
kv <- function(block, d1) data.table(
  block = block,
  metric = rep(names(d1), each = nrow(d1)),
  value = as.character(unlist(d1, use.names = FALSE)))
ov_out <- rbind(kv("A. External dual criterion -> TCGA dual criterion", o1),
                kv("B. TCGA dual criterion -> external replication", o3),
                kv("C. Background: all shared CpGs",       o2))

fwrite(qc,  file.path(RES, "ext_gse39279_qc.csv"))
fwrite(s2,  file.path(RES, "ext_gse39279_summary.csv"))
fwrite(ov_out, file.path(RES, "ext_gse39279_overlap.csv"))
fwrite(by_eff, file.path(RES, "ext_gse39279_repro_by_effect.csv"))
fwrite(pn,  file.path(RES, "ext_gse39279_panel.csv"))
fwrite(merge(pc, inter[, .(response, P_int)], by = "response", all.x = TRUE),
       file.path(RES, "ext_gse39279_panel_comp.csv"))
# Sample-level table: needed for Fig 7D and later sensitivity analyses, must be written to disk rather than kept only in memory
fwrite(X[, .(gsm, grp, ever, age, sex, stage = stage_c,
             cp_epi, cp_fibro, cp_immune, score)],
       file.path(RES, "ext_gse39279_samples.csv"))
saveRDS(as.data.frame(dt), file.path(RES, "ext_gse39279_dmp.rds"))
say("Wrote 03_results/ext_gse39279_*")
