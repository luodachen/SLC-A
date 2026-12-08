# =============================================================================
# _diag_compartment.R  ·  Which cell compartment carries the 7-CpG score (within tumours)
#
# Purpose (for document 22, §6):
#   Reviewers will ask: "Is the lack of a dose signal in tumours due to dilution by immune/stromal cells?"
#   This script answers two questions:
#     (a) Which cell compartment carries the 7-CpG score within tumours (cp_epi / cp_immune / cp_fibro)
#     (b) Whether the association between the score and pack-year changes before and after adjusting for cell composition
#         —— If a signal appears after adjustment, part of the "flattening" comes from dilution;
#            If no signal remains after adjustment, it reflects epigenetic remodelling within the epithelial compartment itself
#
# Note: The adjacent-normal side and paired differences require rereading the 1.4 GB raw methylation matrix (see S04c §2),
#     this script does not repeat that cost; paired-level evidence is provided by L2 in S04c (tissue×dose interaction).
#
# Output: 03_results/compartment_score_regression.csv
#       03_results/compartment_summary.csv
# =============================================================================

suppressWarnings(suppressMessages({
  ROOT <- normalizePath(if (file.exists("01_data/processed/beta_clean.rds")) "." else "..")
  RES  <- file.path(ROOT, "03_results")
  PROC <- file.path(ROOT, "01_data", "processed")
}))

log_msg <- function(...) cat(sprintf(...), "\n", sep = "")

PAN <- c("cg05575921", "cg03636183", "cg21161138", "cg21566642",
         "cg09935388", "cg06126421", "cg01940273")

log_msg("[1/4] Reading data")
beta <- readRDS(file.path(PROC, "beta_clean.rds"))
cl   <- readRDS(file.path(PROC, "clinical_clean.rds"))
log_msg("      beta: %d x %d | clinical: %d x %d",
        nrow(beta), ncol(beta), nrow(cl), ncol(cl))

pan <- PAN[PAN %in% rownames(beta)]
log_msg("      panel CpGs matched %d/%d", length(pan), length(PAN))
stopifnot(length(pan) >= 5)

log_msg("[2/4] Selecting samples (LUAD, ever-smokers, with pack-year)")
sel <- cl$histology == "LUAD" &
       cl$smoke_status %in% c("former", "current") &
       !is.na(cl$pack_year) &
       cl$sample_id %in% colnames(beta)
sids <- cl$sample_id[which(sel)]
log_msg("      analysable tumour samples %d", length(sids))

M <- beta[pan, sids, drop = FALSE]
keep <- colSums(is.na(M)) <= 1
M <- M[, keep, drop = FALSE]; sids <- sids[keep]
for (i in seq_len(nrow(M))) { v <- M[i, ]; v[is.na(v)] <- mean(v, na.rm = TRUE); M[i, ] <- v }
log_msg("      after missing-data filtering %d", length(sids))

d <- cl[match(sids, cl$sample_id), , drop = FALSE]
d$score <- as.numeric(scale(colMeans(-M)))     # score = mean(-M); higher = more "smoker-like"
d$stage <- factor(d$stage); d$sex <- factor(d$sex)
for (v in c("cp_epi", "cp_immune", "cp_fibro", "cp_neutro", "purity_absolute"))
  d[[v]] <- as.numeric(d[[v]])

# --- (a) Compartment attribution -----------------------------------------------------------
log_msg("[3/4] (a) Compartment attribution")
fit <- function(lab, rhs) {
  m <- lm(as.formula(paste("score ~", rhs)), data = d)
  s <- summary(m); cf <- s$coefficients
  data.frame(model = lab, term = rownames(cf), beta = cf[, 1], se = cf[, 2],
             t = cf[, 3], P = cf[, 4], n = nrow(m$model), r2 = s$r.squared,
             row.names = NULL, stringsAsFactors = FALSE)
}
r_a <- fit("A_cellcomp", "cp_epi + cp_immune + cp_fibro + age + sex + stage")
r_b <- fit("B_cellcomp_py", "cp_epi + cp_immune + cp_fibro + pack_year + age + sex + stage")
r_c <- fit("C_py_only", "pack_year + age + sex + stage")
r_d <- fit("D_py_purity", "pack_year + purity_absolute + age + sex + stage")

res <- rbind(r_a, r_b, r_c, r_d)
utils::write.csv(res, file.path(RES, "compartment_score_regression.csv"), row.names = FALSE)

# --- (b) Pack-year effect before vs after adjustment ---------------------------------------
get_py <- function(r) {
  x <- r[r$term == "pack_year", ]
  if (!nrow(x)) return(c(beta = NA, P = NA))
  c(beta = x$beta[1], P = x$P[1])
}
py_c <- get_py(r_c); py_b <- get_py(r_b); py_d <- get_py(r_d)

summ <- data.frame(
  n = nrow(d),
  r_epi    = cor(d$score, d$cp_epi,    use = "complete.obs"),
  r_immune = cor(d$score, d$cp_immune, use = "complete.obs"),
  r_fibro  = cor(d$score, d$cp_fibro,  use = "complete.obs"),
  r_py     = cor(d$score, d$pack_year, use = "complete.obs"),
  py_beta_crude    = py_c["beta"], py_p_crude    = py_c["P"],
  py_beta_cellcomp = py_b["beta"], py_p_cellcomp = py_b["P"],
  py_beta_purity   = py_d["beta"], py_p_purity   = py_d["P"],
  stringsAsFactors = FALSE
)
utils::write.csv(summ, file.path(RES, "compartment_summary.csv"), row.names = FALSE)

log_msg("[4/4] Done")
cat("\n--- (a) Cell compartments and score ---\n")
print(summ[, c("n", "r_epi", "r_immune", "r_fibro", "r_py")], row.names = FALSE)
cat("\n--- Compartment coefficients (model A) ---\n")
print(res[res$model == "A_cellcomp" & res$term %in% c("cp_epi", "cp_immune", "cp_fibro"),
          c("term", "beta", "P")], row.names = FALSE)
cat("\n--- (b) Pack-year effect: three adjustment sets ---\n")
print(summ[, c("py_beta_crude", "py_p_crude", "py_beta_cellcomp", "py_p_cellcomp",
               "py_beta_purity", "py_p_purity")], row.names = FALSE)

# --- (c) Negative control: correlation of score with cell composition within never smokers ---------------------------
# If r in never smokers is similar to that in ever smokers, the score mainly reflects cell composition rather than exposure.
log_msg("[Extra] (c) Within-never control")
sel_nv <- cl$histology == "LUAD" & cl$smoke_status == "never" &
          cl$sample_id %in% colnames(beta)
nv_id <- cl$sample_id[which(sel_nv)]
Mn <- beta[pan, nv_id, drop = FALSE]
keepn <- colSums(is.na(Mn)) <= 1
Mn <- Mn[, keepn, drop = FALSE]; nv_id <- nv_id[keepn]
for (i in seq_len(nrow(Mn))) { v <- Mn[i, ]; v[is.na(v)] <- mean(v, na.rm = TRUE); Mn[i, ] <- v }
dn <- cl[match(nv_id, cl$sample_id), , drop = FALSE]
dn$score <- as.numeric(scale(colMeans(-Mn)))
for (v in c("cp_epi", "cp_immune", "cp_fibro")) dn[[v]] <- as.numeric(dn[[v]])

nov <- data.frame(
  group = c("ever", "never"),
  n     = c(nrow(d), nrow(dn)),
  r_epi    = c(summ$r_epi,    cor(dn$score, dn$cp_epi,    use = "complete.obs")),
  r_immune = c(summ$r_immune, cor(dn$score, dn$cp_immune, use = "complete.obs")),
  r_fibro  = c(summ$r_fibro,  cor(dn$score, dn$cp_fibro,  use = "complete.obs")),
  stringsAsFactors = FALSE
)
utils::write.csv(nov, file.path(RES, "compartment_never_control.csv"), row.names = FALSE)
cat("\n--- (c) Within-never control (if similar to ever, the score is a function of composition, not exposure) ---\n")
print(nov, row.names = FALSE)
