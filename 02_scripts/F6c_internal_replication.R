# =============================================================================
# F6c_internal_replication.R  —  Leave-one-centre-out + split-half replication
# -----------------------------------------------------------------------------
# Background: the external cohort GSE39279 (882 MB series matrix) cannot be obtained under the current network conditions
#       (~13 KB/s per connection with frequent interruptions, estimated 17 h). Before external data are available,
#       first complete the robustness checks **feasible in this environment**, which is also a standard requirement for 4-point journals.
#
# Two analyses:
#   A. Leave-one-centre-out (LOCO): remove one sequencing centre at a time and re-estimate, using the remaining samples,
#      the ever coefficients of the 6,932 DMPs from the main analysis. Tests "whether the signal is driven by a single centre".
#   B. Split-half: stratified random split by centre × smoking status, half A for discovery, half B for validation
#      (and the reverse). Tests "whether findings reproduce in an independent sample".
#
# These two **are not external validation** (same cohort, same platform) and can only address robustness,
# not replace cross-cohort replication. This must be stated in the manuscript.
#
# Output:
#   03_results/ext_loco.csv
#   03_results/ext_splithalf.csv
# =============================================================================

suppressWarnings(suppressMessages({ library(data.table) }))

ROOT <- normalizePath(if (file.exists("01_data/processed/beta_clean.rds")) "." else "..")
RES  <- file.path(ROOT, "03_results")
say  <- function(...) cat(sprintf(...), "\n", sep = "")

FDR_CUT <- 0.05
EFFECT  <- 0.05
MAX_NA  <- 5L
TSS_MIN_N <- 10L
SEED <- 20261124L

# ---------------------------------------------------------------------------
say("[1/6] Reading data (same specification as F6a)")
cl <- readRDS(file.path(ROOT, "01_data/processed/clinical_clean.rds"))
for (v in c("age", "cp_epi", "cp_fibro", "cp_immune"))
  cl[[v]] <- suppressWarnings(as.numeric(cl[[v]]))

need <- c("age", "sex", "stage", "histology", "cp_epi", "cp_immune", "tss")
base <- cl[cl$smoke_status %in% c("never", "former", "current") &
             stats::complete.cases(cl[, need]), ]
beta <- readRDS(file.path(ROOT, "01_data/processed/beta_clean.rds"))
pk <- readRDS(file.path(ROOT, "01_data/processed/probe_keep_main.rds"))
if (is.logical(pk)) pk <- names(pk)[pk]
cpg <- intersect(rownames(beta), pk)

Yall <- beta[cpg, base$sample_id, drop = FALSE]
na_cnt <- as.integer(rowSums(is.na(Yall)))
Yall <- Yall[na_cnt <= MAX_NA, , drop = FALSE]
na_cnt <- na_cnt[na_cnt <= MAX_NA]
if (anyNA(Yall)) {
  rm_b <- rowMeans(Yall, na.rm = TRUE)
  pos <- which(is.na(Yall), arr.ind = TRUE)
  Yall[pos] <- rm_b[pos[, 1]]
}
say("      testable CpGs %d ; samples %d", nrow(Yall), ncol(Yall))

X <- as.data.table(base[base$histology == "LUAD", ])
X$ever <- as.integer(X$smoke_status != "never")
tb <- table(X$tss); big <- names(tb)[tb >= TSS_MIN_N]
X$tssf <- factor(ifelse(X$tss %in% big, X$tss, "other"))
X$sex_m <- as.integer(X$sex == "male")
X$stage_c <- factor(ifelse(X$stage %in% c("I", "IA", "IB"), "I",
                    ifelse(X$stage %in% c("II", "IIA", "IIB"), "II", "III_IV")))
say("      LUAD %d (never %d / ever %d), %d centre groups",
    nrow(X), sum(X$ever == 0), sum(X$ever == 1), length(unique(X$tssf)))

# Core fitting function: given sample row indices and CpG column indices, return the ever coefficient
fit_ever <- function(rows, Ysub) {
  d <- X[rows, ]
  d$tssf <- droplevels(d$tssf)
  # Drop covariates with only one level (otherwise rank deficiency)
  keep <- c("ever", "age", "sex_m", "stage_c", "cp_epi", "cp_immune", "tssf")
  ok <- vapply(keep, function(v) {
    if (v == "ever" || v == "age" || v == "cp_epi" || v == "cp_immune")
      return(sd(d[[v]]) > 0)
    length(unique(d[[v]])) > 1
  }, logical(1))
  f <- stats::as.formula(paste("~", paste(keep[ok], collapse = " + ")))
  mm <- stats::model.matrix(f, data = d)
  rr <- qr(mm)
  if (rr$rank < ncol(mm)) return(NULL)
  Ys <- t(Ysub[, d$sample_id, drop = FALSE])
  cf <- qr.coef(rr, Ys)
  rs <- qr.resid(rr, Ys)
  rss <- colSums(rs^2)
  df <- nrow(mm) - rr$rank
  XtXinv <- chol2inv(rr$qr)
  j <- which(colnames(mm) == "ever")
  b <- cf[j, ]
  se <- sqrt(XtXinv[j, j] * rss / df)
  P <- 2 * stats::pt(-abs(b / se), df)
  # Effect size under the same specification as the main analysis: raw mean range (with two levels, |mean_ever − mean_never|)
  me <- colMeans(Ys[d$ever == 1, , drop = FALSE])
  mn <- colMeans(Ys[d$ever == 0, , drop = FALSE])
  list(b = as.numeric(b), P = as.numeric(P), db = as.numeric(me - mn),
       cpg = colnames(Ys), n = nrow(d))
}

# ---------------------------------------------------------------------------
say("[2/6] Main model (full sample)")
main <- fit_ever(seq_len(nrow(X)), Yall)
dt <- data.table(cpg = main$cpg, b = main$b, P = main$P, db = main$db)
dt[, FDR := p.adjust(P, "BH")]
dt[, abs_db := abs(db)]          # same effect-size definition as S04b / F6a
dt[, dual := FDR < FDR_CUT & abs_db >= EFFECT]
n_dual <- sum(dt$dual)
say("      FDR<%.2f = %d ; dual criterion = %d ; hypomethylated %.1f%%", FDR_CUT,
    sum(dt$FDR < FDR_CUT), n_dual, 100 * mean(dt$db[dt$dual] < 0))

sig_cpg <- dt[dual == TRUE, cpg]
Ysig <- Yall[sig_cpg, , drop = FALSE]
say("      taking %.0f CpGs forward for validation", length(sig_cpg))

# ---------------------------------------------------------------------------
say("[3/6] Leave-one-centre-out")
loco_pts <- list()
loco <- rbindlist(lapply(sort(unique(X$tssf)), function(cc) {
  rows <- which(X$tssf != cc)
  g <- X[rows, ]
  if (length(unique(g$ever)) < 2 || sum(g$ever == 0) < 10) {
    say("      skipping %-6s (never after removal=%d)", as.character(cc), sum(g$ever == 0))
    return(NULL)
  }
  r <- fit_ever(rows, Ysig)
  if (is.null(r)) return(NULL)
  m <- merge(data.table(cpg = r$cpg, b_out = r$b, P_out = r$P),
             dt[cpg %in% sig_cpg, .(cpg, b_main = b)], by = "cpg")
  loco_pts[[as.character(cc)]] <<- m[, .(centre = as.character(cc), cpg, b_out, b_main)]
  data.table(centre = as.character(cc), n_dropped = sum(X$tssf == cc),
             n_remaining = nrow(g), n_never_remaining = sum(g$ever == 0),
             n_cpg = nrow(m),
             pct_same_sign = round(100 * mean(sign(m$b_out) == sign(m$b_main)), 1),
             r_beta = round(cor(m$b_out, m$b_main), 3),
             pct_P05 = round(100 * mean(m$P_out < 0.05), 1),
             pct_absb_shrunk = round(100 * mean(abs(m$b_out) < abs(m$b_main)), 1))
}))
print(loco)

# ---------------------------------------------------------------------------
say("[4/6] Split-half: single split (discovery→validation) and repeated split-half stability")
# Note: a single "discovery→validation" split is unstable on these data (half A discovers 2, half B 1,440),
# not because of a model error, but because with only ~30 never smokers the cell-composition make-up of the never group flips between the two samples
# (half A never_immune 0.420 > ever 0.408; half B 0.356 < ever 0.401),
# and DMP directions are driven by this ~0.04 composition difference. The primary metric therefore uses **repeated split-half**:
# for the 6,932 CpGs in the main analysis, repeat R random splits and assess sign concordance and correlation of the ever coefficients between halves,
# taking the median and IQR. This procedure does not depend on a "discovery" step and is unaffected by its power fluctuations.
X[, stratum := paste(tssf, ever, sep = "_")]

one_split <- function(seed) {
  set.seed(seed)
  fold <- X[, { idx <- seq_len(.N); rep(c("A","B"), length.out = .N)[sample(idx)] },
            by = stratum]$V1
  ra <- fit_ever(which(fold == "A"), Ysig)
  rb <- fit_ever(which(fold == "B"), Ysig)
  if (is.null(ra) || is.null(rb)) return(NULL)
  m <- merge(data.table(cpg = ra$cpg, ba = ra$b), data.table(cpg = rb$cpg, bb = rb$b),
             by = "cpg")
  data.table(seed = seed, n_cpg = nrow(m),
             pct_same_sign = 100 * mean(sign(m$ba) == sign(m$bb)),
             r_beta = cor(m$ba, m$bb))
}

R_REP <- 50L
say("      %d repeated splits (~%d cases per A/B half)", R_REP, floor(nrow(X) / 2))
rep50 <- rbindlist(lapply(seq_len(R_REP), function(k) one_split(SEED + k)))
sh_rep <- data.table(
  analysis = "repeated split-half",
  n_repeats = nrow(rep50),
  n_cpg = nrow(rep50) > 0 && TRUE,
  pct_same_sign_median = round(median(rep50$pct_same_sign), 1),
  pct_same_sign_q025 = round(quantile(rep50$pct_same_sign, .025), 1),
  pct_same_sign_q975 = round(quantile(rep50$pct_same_sign, .975), 1),
  r_beta_median = round(median(rep50$r_beta), 3),
  r_beta_min = round(min(rep50$r_beta), 3),
  r_beta_max = round(max(rep50$r_beta), 3))
sh_rep[, n_cpg := length(sig_cpg)]
print(sh_rep)

# Single discovery-style split (retained as evidence for "why it cannot be used")
one_way <- function(discovery_fold, label) {
  i_d <- which(X$fold == discovery_fold)
  i_v <- which(X$fold != discovery_fold)
  fd <- fit_ever(i_d, Yall)
  d  <- data.table(cpg = fd$cpg, b = fd$b, P = fd$P, db = fd$db)
  d[, FDR := p.adjust(P, "BH")]; d[, abs_db := abs(db)]
  disc <- d[FDR < FDR_CUT & abs_db >= EFFECT]
  if (!nrow(disc)) return(NULL)
  fv <- fit_ever(i_v, Yall[disc$cpg, , drop = FALSE])
  v  <- data.table(cpg = fv$cpg, b_v = fv$b, P_v = fv$P)
  m  <- merge(disc[, .(cpg, b_d = b, FDR_d = FDR)], v, by = "cpg")
  data.table(analysis = "single split, discovery->validation", direction = label,
             n_discovery = nrow(disc), n_validation = nrow(m),
             pct_same_sign_median = round(100 * mean(sign(m$b_d) == sign(m$b_v)), 1),
             pct_same_sign_q025 = NA_real_, pct_same_sign_q975 = NA_real_,
             r_beta_median = round(cor(m$b_d, m$b_v), 3),
             r_beta_min = NA_real_, r_beta_max = NA_real_, n_cpg = NA_integer_)
}

set.seed(SEED)
X[, fold := { idx <- seq_len(.N); rep(c("A", "B"), length.out = .N)[sample(idx)] },
  by = stratum]
say("      half A %d (never %d, mean immune %.3f vs ever %.3f) / half B %d (never %d, %.3f vs %.3f)",
    sum(X$fold == "A"), sum(X$fold == "A" & X$ever == 0),
    mean(X$cp_immune[X$fold == "A" & X$ever == 0]),
    mean(X$cp_immune[X$fold == "A" & X$ever == 1]),
    sum(X$fold == "B"), sum(X$fold == "B" & X$ever == 0),
    mean(X$cp_immune[X$fold == "B" & X$ever == 0]),
    mean(X$cp_immune[X$fold == "B" & X$ever == 1]))

sh <- rbindlist(list(sh_rep, one_way("A", "discover A -> validate B"),
                     one_way("B", "discover B -> validate A")), fill = TRUE)
print(sh)

fwrite(loco, file.path(RES, "ext_loco.csv"))
fwrite(rbindlist(loco_pts), file.path(RES, "ext_loco_points.csv"))
fwrite(sh,   file.path(RES, "ext_splithalf.csv"))
fwrite(rep50, file.path(RES, "ext_splithalf_repeats.csv"))
say("[6/6] Wrote 03_results/ext_loco.csv / ext_splithalf.csv")
