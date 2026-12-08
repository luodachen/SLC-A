# =============================================================================
# F6f_blood_reversibility_gse50660.R
#
# Aim
#   In the blood cohort GSE50660 (n = 464, never 179 / former 263 / current 22), answer
#   two questions that cannot be answered in tumour tissue:
#     1. Whether the smoking signature reverts after cessation (reversion) - in TCGA there is no former vs current difference,
#        but that may reflect the tumour tissue failing to "record" cessation rather than true locking;
#     2. In blood, how much signal remains in the same seven-CpG panel after adjusting for leukocyte composition -
#        this is a cross-tissue test of the "composition-driven" explanation.
#
# Pre-specified reading (not to be changed post hoc)
#   R = (β_former − β_never) / (β_current − β_never), computed only at CpGs significant
#   for current vs never (requiring |db_current_vs_never| >= R_EFFECT_FLOOR = 0.02).
#     R ≈ 0 → complete reversion (former returns to the never level)
#     R ≈ 1 → locked (former indistinguishable from current)
#   Verdict: median R < 0.35 → "largely reverted"; > 0.65 → "largely locked"; in between → "partially reverted".
#
# Conventions (strictly consistent with the main analysis)
#   - CpGs with > MAX_NA = 5 missing samples are dropped; remaining missing values are imputed with the CpG mean
#   - modelling is on M values (log2(beta/(1-beta))); Δβ is reported on the beta scale
#   - never is the reference; two indicators: former_vs_never / current_vs_never
#   - BH-FDR is applied separately to each of the three P columns
#   - composition adjustment includes six fractions (seven fractions are closed; the least abundant, Eosino, is dropped)
#
# Inputs
#   01_data/external/GSE50660/GSE50660_beta_matrix.tsv.gz
#   01_data/external/GSE50660/gse50660_pheno.csv
# Outputs
#   03_results/f6f_blood_*.csv
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(EpiDISH)
})

ROOT <- tryCatch({
  of <- sys.frame(1)$ofile
  if (is.null(of) || !nzchar(of)) "." else dirname(of)
}, error = function(e) ".")
ROOT <- normalizePath(file.path(ROOT, ".."), mustWork = FALSE)
if (!dir.exists(file.path(ROOT, "02_scripts"))) ROOT <- normalizePath("..")
EXT  <- file.path(ROOT, "01_data", "external", "GSE50660")
RES  <- file.path(ROOT, "03_results")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

## ---- parameters ------------------------------------------------------------------
MAX_NA          <- 5L          # allowed missing samples per CpG (consistent with S04b / F6b)
FDR_CUT         <- 0.05
EFFECT          <- 0.05        # effect-size floor for the dual criterion (beta scale)
R_EFFECT_FLOOR  <- 0.02        # minimum denominator for computing R
CHUNK           <- 100000L

say <- function(...) cat(sprintf(...), "\n", sep = "")

## ---------------------------------------------------------------------------
## 1. Phenotypes
## ---------------------------------------------------------------------------
say("[1/7] Read phenotypes")
ph <- fread(file.path(EXT, "gse50660_pheno.csv"), data.table = FALSE)
names(ph) <- tolower(names(ph))
say("      %d samples; Smoking: %s", nrow(ph),
    paste(names(table(ph$smoking)), table(ph$smoking), sep = "=", collapse = " "))

grp <- factor(tolower(ph$smoking), levels = c("never", "former", "current"))
stopifnot(!anyNA(grp))
age <- suppressWarnings(as.numeric(ph$age))
sex <- factor(tolower(ph$sex), levels = c("female", "male"))
say("      median age %g (%g–%g); sex: %s", median(age, na.rm = TRUE),
    min(age, na.rm = TRUE), max(age, na.rm = TRUE),
    paste(names(table(sex)), table(sex), sep = "=", collapse = " "))

## ---------------------------------------------------------------------------
## 2. Read the beta matrix in chunks (a single fread of 480,000 rows causes SIGSEGV on this machine)
## ---------------------------------------------------------------------------
say("[2/7] Read beta matrix (chunks of %d rows)", CHUNK)
f <- file.path(EXT, "GSE50660_beta_matrix.tsv.gz")
stopifnot(file.exists(f))

con <- gzfile(f, "rt"); hdr <- readLines(con, n = 1L); close(con)
cols <- strsplit(hdr, "\t", fixed = TRUE)[[1]]
cols <- gsub('"', "", cols)
stopifnot(length(cols) == nrow(ph) + 1L, identical(cols[-1], ph$gsm))

N_TOTAL <- 482739L
nchunk  <- ceiling(N_TOTAL / CHUNK)
lst <- vector("list", nchunk); cpg_all <- character(0)
for (k in seq_len(nchunk)) {
  st <- if (k == 1L) 0L else 1L + (k - 1L) * CHUNK
  x <- fread(f, skip = st, header = (k == 1L), sep = "\t",
             nrows = CHUNK, data.table = FALSE, check.names = FALSE,
             na.strings = c("NA", "NaN", "null"), showProgress = FALSE)
  bad <- is.na(x[[1]]) | !nzchar(x[[1]]) | startsWith(as.character(x[[1]]), "!")
  if (any(bad)) x <- x[!bad, , drop = FALSE]
  if (!nrow(x)) next
  ch <- which(vapply(x, is.character, TRUE)); ch <- setdiff(ch, 1L)
  for (j in ch) x[[j]] <- as.numeric(x[[j]])
  cpg_all <- c(cpg_all, gsub('"', "", as.character(x[[1]])))
  lst[[k]] <- as.matrix(x[, -1, drop = FALSE])
  rm(x); invisible(gc(verbose = FALSE))
  say("      chunk %d/%d read", k, nchunk)
}
beta <- do.call(rbind, lst); rm(lst); invisible(gc(verbose = FALSE))
rownames(beta) <- cpg_all
colnames(beta) <- cols[-1]
say("      matrix %d × %d ; duplicate probes %d ; probe range %s .. %s",
    nrow(beta), ncol(beta), sum(duplicated(cpg_all)), cpg_all[1], cpg_all[length(cpg_all)])
stopifnot(!anyDuplicated(cpg_all), nrow(beta) > 480000L)

## ---------------------------------------------------------------------------
## 3. QC and imputation
## ---------------------------------------------------------------------------
say("[3/7] Missingness handling (threshold %d samples)", MAX_NA)
na_cnt <- as.integer(rowSums(is.na(beta)))
n_drop <- sum(na_cnt > MAX_NA)
say("      CpGs with missing values %d (%.1f%%) ; dropped %d ; imputed %d",
    sum(na_cnt > 0), 100 * mean(na_cnt > 0), n_drop, sum(na_cnt > 0 & na_cnt <= MAX_NA))
beta <- beta[na_cnt <= MAX_NA, , drop = FALSE]
if (anyNA(beta)) {
  cm <- rowMeans(beta, na.rm = TRUE)
  jj <- which(is.na(beta), arr.ind = TRUE)
  beta[jj] <- cm[jj[, 1]]
}
stopifnot(!anyNA(beta))
say("      retained %d CpGs", nrow(beta))

## ---------------------------------------------------------------------------
## 4. Seven leukocyte fractions (EpiDISH)
## ---------------------------------------------------------------------------
say("[4/7] EpiDISH seven-cell deconvolution")
ep <- epidish(beta.m = beta, ref.m = centDHSbloodDMC.m, method = "RPC")
ct <- as.data.frame(ep$estF)
ct$sample <- rownames(ct)
say("      median fractions: %s",
    paste(sprintf("%s=%.3f", names(ct)[1:7],
                  apply(ct[, 1:7], 2, median)), collapse = " "))

# Fractions and smoking status
comp_rows <- list()
for (k in names(ct)[1:7]) {
  m <- lm(ct[[k]] ~ grp + age + sex)
  cf <- summary(m)$coefficients
  comp_rows[[k]] <- data.frame(
    fraction = k,
    mean_never   = mean(ct[[k]][grp == "never"]),
    mean_former  = mean(ct[[k]][grp == "former"]),
    mean_current = mean(ct[[k]][grp == "current"]),
    db_former_vs_never  = cf["grpformer", "Estimate"],
    P_former_vs_never   = cf["grpformer", "Pr(>|t|)"],
    db_current_vs_never = cf["grpcurrent", "Estimate"],
    P_current_vs_never  = cf["grpcurrent", "Pr(>|t|)"],
    stringsAsFactors = FALSE)
}
comp <- do.call(rbind, comp_rows)
comp$FDR_former  <- p.adjust(comp$P_former_vs_never,  "BH")
comp$FDR_current <- p.adjust(comp$P_current_vs_never, "BH")
print(comp, digits = 3)

## ---------------------------------------------------------------------------
## 5. Design matrix
## ---------------------------------------------------------------------------
d <- data.frame(
  former_vs_never  = as.numeric(grp == "former"),
  current_vs_never = as.numeric(grp == "current"),
  age = age,
  male = as.numeric(sex == "male"),
  stringsAsFactors = FALSE)
stopifnot(!anyNA(d))

d0 <- as.matrix(cbind(intercept = 1, d[, c("former_vs_never", "current_vs_never", "age", "male")]))
CT_COV <- c("Neutro", "CD8T", "CD4T", "B", "NK", "Mono")   # seven fractions are closed; six are included
d1 <- as.matrix(cbind(intercept = 1,
                      d[, c("former_vs_never", "current_vs_never", "age", "male")],
                      as.matrix(ct[, CT_COV])))
XtXinv0 <- solve(crossprod(d0)); XtXinv1 <- solve(crossprod(d1))

## ---------------------------------------------------------------------------
## 6. Batch regression (M values)
## ---------------------------------------------------------------------------
say("[6/7] Batch regression: unadjusted vs composition-adjusted")
M <- log2(beta / (1 - beta)); M[!is.finite(M)] <- NA_real_
Yt <- t(M); rm(M); invisible(gc(verbose = FALSE))

fit <- function(X, tag) {
  q  <- qr(X)
  cf <- qr.coef(q, Yt)
  rss <- colSums(qr.resid(q, Yt)^2)
  df  <- nrow(X) - q$rank
  s2  <- rss / df
  inv <- solve(crossprod(X))
  b_f <- as.numeric(cf["former_vs_never", ])
  b_c <- as.numeric(cf["current_vs_never", ])
  b_d <- b_c - b_f
  se_f <- sqrt(inv["former_vs_never",  "former_vs_never"]  * s2)
  se_c <- sqrt(inv["current_vs_never", "current_vs_never"] * s2)
  se_d <- sqrt((inv["current_vs_never", "current_vs_never"] +
                inv["former_vs_never",  "former_vs_never"]  -
                2 * inv["current_vs_never", "former_vs_never"]) * s2)
  out <- data.frame(
    cpg = colnames(Yt),
    b_former  = b_f,
    b_current = b_c,
    b_cur_vs_fmr = b_d,
    P_former  = 2 * pt(-abs(b_f / se_f), df),
    P_current = 2 * pt(-abs(b_c / se_c), df),
    P_cur_vs_fmr = 2 * pt(-abs(b_d / se_d), df),
    stringsAsFactors = FALSE)
  out$FDR_former    <- p.adjust(out$P_former,    "BH")
  out$FDR_current   <- p.adjust(out$P_current,   "BH")
  out$FDR_cur_vs_fmr <- p.adjust(out$P_cur_vs_fmr, "BH")
  say("      [%s] df=%d ; FDR<0.05 → former-vs-never %d ; current-vs-never %d ; current-vs-former %d",
      tag, df, sum(out$FDR_former < FDR_CUT), sum(out$FDR_current < FDR_CUT),
      sum(out$FDR_cur_vs_fmr < FDR_CUT))
  out
}
say("      unadjusted model")
r0 <- fit(d0, "unadj")
say("      composition-adjusted model")
r1 <- fit(d1, "adj")

## ---- 6b. Binary reference model (ever = former + current), same footing as TCGA 6,932 ----
say("      binary reference model (ever vs never)")
d2 <- as.matrix(cbind(intercept = 1,
                      ever = as.numeric(grp != "never"),
                      age = age, male = as.numeric(sex == "male")))
q2 <- qr(d2)
cf2 <- qr.coef(q2, Yt)
rss2 <- colSums(qr.resid(q2, Yt)^2)
df2 <- nrow(d2) - q2$rank
s2_2 <- rss2 / df2
inv2 <- solve(crossprod(d2))
b_ev <- as.numeric(cf2["ever", ])
se_ev <- sqrt(inv2["ever", "ever"] * s2_2)
P_ev <- 2 * pt(-abs(b_ev / se_ev), df2)
binary <- data.table(cpg = colnames(Yt), b_ever = b_ev, P_ever = P_ev,
                     FDR_ever = p.adjust(P_ev, "BH"))
binary[, db_ever := rowMeans(beta[, grp != "never", drop = FALSE]) -
                    rowMeans(beta[, grp == "never",  drop = FALSE])]
say("      [binary] df=%d ; FDR<0.05 = %d ; dual criterion = %d ; hypomethylated %.1f%%",
    df2, sum(binary$FDR_ever < FDR_CUT),
    sum(binary$FDR_ever < FDR_CUT & abs(binary$db_ever) >= EFFECT),
    100 * mean(binary$db_ever[binary$FDR_ever < FDR_CUT & abs(binary$db_ever) >= EFFECT] < 0))
fwrite(binary, file.path(RES, "f6f_blood_binary_ever.csv"))

## Group means (beta scale, used for Δβ)
mg <- function(o) {
  idx <- function(lv) which(grp == lv)
  cbind(never   = rowMeans(beta[, idx("never"),   drop = FALSE]),
        former  = rowMeans(beta[, idx("former"),  drop = FALSE]),
        current = rowMeans(beta[, idx("current"), drop = FALSE]))
}
mu <- mg(); rownames(mu) <- rownames(beta)

add_db <- function(o, tag) {
  j <- match(o$cpg, rownames(mu)); stopifnot(!anyNA(j))
  o$mean_never <- mu[j, "never"]; o$mean_former <- mu[j, "former"]; o$mean_current <- mu[j, "current"]
  o$db_former_vs_never  <- o$mean_former  - o$mean_never
  o$db_current_vs_never <- o$mean_current - o$mean_never
  o$db_current_vs_former <- o$mean_current - o$mean_former
  o$R <- ifelse(abs(o$db_current_vs_never) >= R_EFFECT_FLOOR,
                o$db_former_vs_never / o$db_current_vs_never, NA_real_)
  o$model <- tag
  o[, c("cpg", "model", "b_former", "b_current", "b_cur_vs_fmr",
        "P_former", "P_current", "P_cur_vs_fmr",
        "FDR_former", "FDR_current", "FDR_cur_vs_fmr",
        "mean_never", "mean_former", "mean_current",
        "db_former_vs_never", "db_current_vs_never", "db_current_vs_former", "R")]
}
r0 <- add_db(r0, "unadjusted")
r1 <- add_db(r1, "composition-adjusted")

## DMP counts (dual criterion)
cnt <- function(o, tag) {
  s <- o$FDR_current < FDR_CUT & abs(o$db_current_vs_never) >= EFFECT
  s2 <- o$FDR_former < FDR_CUT & abs(o$db_former_vs_never) >= EFFECT
  data.table(model = tag,
             n_tested = nrow(o),
             n_current_vs_never_fdr05 = sum(o$FDR_current < FDR_CUT),
             n_current_vs_never_dual  = sum(s),
             pct_hypo_current         = round(100 * mean(o$db_current_vs_never[s] < 0), 1),
             med_db_current           = if (any(s)) round(median(abs(o$db_current_vs_never[s])), 4) else NA_real_,
             max_db_current           = if (any(s)) round(max(abs(o$db_current_vs_never[s])), 4) else NA_real_,
             n_former_vs_never_fdr05  = sum(o$FDR_former < FDR_CUT),
             n_former_vs_never_dual   = sum(s2),
             med_abs_R_of_current_hits = round(median(abs(o$R[which(s)]), na.rm = TRUE), 3))
}
counts <- rbind(cnt(r0, "unadjusted"), cnt(r1, "composition-adjusted"))
print(counts)

## Reversion verdict (uses only the unadjusted model's current hit set, pre-specified)
say("\n[7/7] Reversion index R (unadjusted model, current-vs-never dual-criterion CpGs)")
sel <- r0$FDR_current < FDR_CUT & r0$db_current_vs_never <= -EFFECT   # hypomethylation direction
Rv  <- r0$R[sel]; Rv <- Rv[is.finite(Rv)]
say("      %d hits; R computable for %d; median R = %.3f (IQR %.3f–%.3f)",
    sum(sel), length(Rv), median(Rv), quantile(Rv, .25), quantile(Rv, .75))
verdict <- if (median(Rv) < 0.35) "largely reverted" else
           if (median(Rv) > 0.65) "largely locked"          else "partially reverted"
say("      verdict: %s", verdict)

## Whether former is indistinguishable from never / still differs from current
fm <- r0[r0$FDR_former < FDR_CUT & abs(r0$db_former_vs_never) >= EFFECT, ]
say("      former-vs-never dual-criterion CpGs = %d (current: %d)",
    nrow(fm), counts$n_current_vs_never_dual[1])

## Overlap: how many current hits are also former hits
hit_c <- r0$cpg[sel]
hit_f <- fm$cpg
say("      %d current hits, of which %d (%.0f%%) are also former hits",
    length(hit_c), sum(hit_c %in% hit_f), 100 * mean(hit_c %in% hit_f))

## Direct current vs former comparison (the most direct number for "detectable reversion")
np <- sum(r0$FDR_cur_vs_fmr < FDR_CUT)
npd <- sum(r0$FDR_cur_vs_fmr < FDR_CUT & abs(r0$db_current_vs_former) >= EFFECT)
say("      current-vs-former: FDR<0.05 = %d ; dual criterion = %d (min FDR %.3g)",
    np, npd, min(r0$FDR_cur_vs_fmr))
say("      of which hypomethylated (current lower) = %d / %d",
    sum(r0$db_current_vs_former[r0$FDR_cur_vs_fmr < FDR_CUT] < 0), np)

## Attenuation from composition adjustment: compare M-scale regression coefficients, not group means
## (group means are independent of covariates, so comparing them always gives 100% and is uninformative)
b_u <- r0$b_current[match(r0$cpg, r0$cpg)]
b_a <- r1$b_current[match(r0$cpg, r1$cpg)]
ret_all <- median(b_a[sel] / b_u[sel], na.rm = TRUE)
say("      median retention of the current coefficient after composition adjustment %.1f%% (M scale, %d hit CpGs)",
    100 * ret_all, sum(sel))

## Seven-CpG detail table
SEVEN <- c("cg05575921", "cg03636183", "cg21566642", "cg21161138",
           "cg09935388", "cg06126421", "cg01940273")
GENES <- c("AHRR", "F2RL3", "2q37.1", "AHRR", "GFI1", "6p21.33", "2q37.1")
# Tumour side uses the binary reference model (ever vs never), on the same footing as the blood ever model;
# this table has only six CpGs (cg21161138 removed by SNP filtering), with missing values retained as NA
tc <- fread(file.path(RES, "ext_tcga_base_panel.csv"), data.table = FALSE)

pan <- do.call(rbind, lapply(seq_along(SEVEN), function(i) {
  cg <- SEVEN[i]
  a <- r0[r0$cpg == cg, ]; b <- r1[r1$cpg == cg, ]
  data.frame(cpg = cg, gene = GENES[i],
             in_matrix = nrow(a) == 1L,
             db_former_unadj  = if (nrow(a)) a$db_former_vs_never  else NA,
             db_current_unadj = if (nrow(a)) a$db_current_vs_never else NA,
             FDR_former_unadj = if (nrow(a)) a$FDR_former  else NA,
             FDR_current_unadj= if (nrow(a)) a$FDR_current else NA,
             db_current_adj   = if (nrow(b)) b$db_current_vs_never else NA,
             FDR_current_adj  = if (nrow(b)) b$FDR_current else NA,
             b_current_unadj  = if (nrow(a)) a$b_current else NA,
             b_current_adj    = if (nrow(b)) b$b_current else NA,
             R                = if (nrow(a)) a$R else NA,
             ever_db          = binary$db_ever[match(cg, binary$cpg)],
             ever_FDR         = binary$FDR_ever[match(cg, binary$cpg)],
             tcga_db          = tc$abs_db[match(cg, tc$cpg)],
             tcga_db_signed   = tc$db[match(cg, tc$cpg)],
             tcga_FDR         = tc$FDR[match(cg, tc$cpg)],
             stringsAsFactors = FALSE)
}))
pan$coef_retention_pct <- 100 * pan$b_current_adj / pan$b_current_unadj
# Cross-tissue: blood current effect / tumour ever effect (the strongest contrast on both sides; ratios are interpretable only when signs agree)
pan$ratio_blood_current_over_tumour <- pan$db_current_unadj / pan$tcga_db_signed
print(pan, digits = 3)
say("      cross-tissue fold change: median |ratio| = %.2f (range %.2f–%.2f); opposite sign in tumour vs blood %d / %d",
    median(abs(pan$ratio_blood_current_over_tumour), na.rm = TRUE),
    min(abs(pan$ratio_blood_current_over_tumour), na.rm = TRUE),
    max(abs(pan$ratio_blood_current_over_tumour), na.rm = TRUE),
    sum(sign(pan$db_current_unadj) != sign(pan$tcga_db_signed), na.rm = TRUE),
    sum(!is.na(pan$tcga_db_signed)))

## Cross-tissue comparison of the seven-CpG effect sizes in blood / tumour (normal tissue has only panel r on a different footing, so it is not included)
say("      TCGA tumour-side Δβ is included in the tcga_db column above")

## ---------------------------------------------------------------------------
## 8. Write outputs
## ---------------------------------------------------------------------------
fwrite(counts, file.path(RES, "f6f_blood_dmp_counts.csv"))
fwrite(comp,   file.path(RES, "f6f_blood_composition.csv"))
fwrite(pan,    file.path(RES, "f6f_blood_seven_cpg.csv"))
fwrite(r0[, c("cpg", "db_former_vs_never", "db_current_vs_never", "db_current_vs_former",
              "FDR_former", "FDR_current", "FDR_cur_vs_fmr", "R")],
       file.path(RES, "f6f_blood_all_cpg_unadj.csv"))
fwrite(r1[, c("cpg", "db_former_vs_never", "db_current_vs_never", "db_current_vs_former",
              "FDR_former", "FDR_current", "FDR_cur_vs_fmr", "R")],
       file.path(RES, "f6f_blood_all_cpg_adj.csv"))

sm <- data.table(
  n_total = nrow(ph), n_never = sum(grp == "never"),
  n_former = sum(grp == "former"), n_current = sum(grp == "current"),
  n_cpg_total = N_TOTAL, n_cpg_tested = nrow(beta),
  median_R = round(median(Rv), 3), q25_R = round(quantile(Rv, .25), 3),
  q75_R = round(quantile(Rv, .75), 3), n_R = length(Rv),
  verdict = verdict,
  n_former_dual = nrow(fm),
  n_current_dual = counts$n_current_vs_never_dual[1],
  n_current_hits_in_former_hits = sum(hit_c %in% hit_f),
  pct_current_hits_in_former    = round(100 * mean(hit_c %in% hit_f), 1),
  n_cur_vs_fmr_fdr05 = np, n_cur_vs_fmr_dual = npd,
  min_fdr_cur_vs_fmr = signif(min(r0$FDR_cur_vs_fmr), 3),
  n_ever_dual = sum(binary$FDR_ever < FDR_CUT & abs(binary$db_ever) >= EFFECT),
  pct_hypo_ever = round(100 * mean(binary$db_ever[
    binary$FDR_ever < FDR_CUT & abs(binary$db_ever) >= EFFECT] < 0), 1),
  median_coef_retention_after_adj = round(ret_all, 3))
fwrite(sm, file.path(RES, "f6f_blood_summary.csv"))
say("Wrote 03_results/f6f_blood_*")
say("done")
