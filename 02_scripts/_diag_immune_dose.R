# =============================================================================
# _diag_immune_dose.R  ·  Does smoking reshape the immune cell composition of LUAD tumours
#
# Purpose (for the ICI interface in document 22):
#   If "no dose signal in the tumour-cell epigenetic imprint" (S04 + _diag_compartment) but "a dose signal in immune composition",
#   then the effect of smoking on ICI efficacy must mechanistically act through the microenvironment rather than the intrinsic epigenetic state of tumour cells.
#   This control is the bridge linking the methylation module to the main ICI line of enquiry.
#
# Exposure: smoke_status (never/former/current, F test 2 df + two 1 df contrasts)
#       pack_year (continuous, within ever smokers)
# Response: EpiDISH three compartments (epi/fibro/immune) + seven immune subsets
# Covariates: age + sex + stage (main); + tss fixed effects (sensitivity)
#
# Output: 03_results/immune_dose_assoc.csv
#       03_results/immune_dose_summary.csv
# =============================================================================

suppressWarnings(suppressMessages({
  ROOT <- normalizePath(if (file.exists("01_data/processed/clinical_clean.rds")) "." else "..")
  RES  <- file.path(ROOT, "03_results")
  PROC <- file.path(ROOT, "01_data", "processed")
}))
log_msg <- function(...) cat(sprintf(...), "\n", sep = "")

cl <- readRDS(file.path(PROC, "clinical_clean.rds"))

RESP <- c("cp_epi", "cp_fibro", "cp_immune",
          "cp_cd8t", "cp_cd4t", "cp_b_lymph", "cp_nk",
          "cp_mono", "cp_neutro", "cp_eosino")

d <- cl[cl$histology == "LUAD" & !is.na(cl$smoke_status), ]
d$smoke_status <- factor(d$smoke_status, levels = c("never", "former", "current"))
d$sex <- factor(d$sex); d$stage <- factor(d$stage)
for (v in RESP) d[[v]] <- as.numeric(d[[v]])
log_msg("LUAD n=%d | never=%d former=%d current=%d",
        nrow(d), sum(d$smoke_status == "never"),
        sum(d$smoke_status == "former"), sum(d$smoke_status == "current"))

# --- Common fitting function -----------------------------------------------------------
fit_resp <- function(y, rhs, data) {
  f <- as.formula(paste(y, "~", rhs))
  m <- lm(f, data = data)
  a <- anova(m)
  # Overall F for the three-category variable (2 df)
  frow <- a["smoke_status", ]
  out <- data.frame(response = y, term = rownames(summary(m)$coefficients),
                    beta = summary(m)$coefficients[, 1],
                    se = summary(m)$coefficients[, 2],
                    P = summary(m)$coefficients[, 4],
                    row.names = NULL, stringsAsFactors = FALSE)
  attr(out, "overall") <- c(F = frow[["F value"]], P = frow[["Pr(>F)"]], df = frow[["Df"]])
  out
}

# --- (1) Three-category status ---------------------------------------------------------
log_msg("[1/3] Status model (never as reference)")
res1 <- list(); ov1 <- list()
for (y in RESP) {
  r <- fit_resp(y, "smoke_status + age + sex + stage", d)
  res1[[y]] <- r
  ov <- attr(r, "overall")
  ov1[[y]] <- data.frame(response = y, model = "status_overall",
                         F = as.numeric(ov["F"]), P = as.numeric(ov["P"]),
                         df = as.numeric(ov["df"]), stringsAsFactors = FALSE)
}
res1 <- do.call(rbind, res1); ov1 <- do.call(rbind, ov1)

# --- (2) Dose (continuous, within ever smokers) ------------------------------------------------
log_msg("[2/3] Dose model (ever smokers)")
de <- d[d$smoke_status %in% c("former", "current") & !is.na(d$pack_year), ]
log_msg("    ever with pack-year: %d", nrow(de))
res2 <- list()
for (y in RESP) {
  m <- lm(as.formula(paste(y, "~ pack_year + age + sex + stage")), data = de)
  cf <- summary(m)$coefficients
  res2[[y]] <- data.frame(response = y, term = rownames(cf),
                          beta = cf[, 1], se = cf[, 2], P = cf[, 4],
                          n = nrow(m$model), row.names = NULL, stringsAsFactors = FALSE)
}
res2 <- do.call(rbind, res2)

# --- (3) Adding TSS fixed effects (sensitivity) ------------------------------------------
log_msg("[3/3] Adding centre fixed effects (sensitivity)")
big <- names(which(table(d$tss) >= 10))
d$tss_f <- factor(ifelse(d$tss %in% big, as.character(d$tss), "other"))
de$tss_f <- d$tss_f[match(de$sample_id, d$sample_id)]
res3 <- list()
for (y in RESP) {
  m <- lm(as.formula(paste(y, "~ pack_year + age + sex + stage + tss_f")), data = de)
  cf <- summary(m)$coefficients
  res3[[y]] <- data.frame(response = y, term = rownames(cf),
                          beta = cf[, 1], se = cf[, 2], P = cf[, 4],
                          n = nrow(m$model), row.names = NULL, stringsAsFactors = FALSE)
}
res3 <- do.call(rbind, res3)

# --- Summary and BH --------------------------------------------------------------
pick <- function(r, term, lab, n = NA_integer_) {
  x <- r[r$term == term, , drop = FALSE]
  if (!nrow(x)) return(NULL)
  data.frame(response = x$response, beta = x$beta, se = x$se, P = x$P,
             n = if ("n" %in% names(x)) x$n else n,
             model = lab, stringsAsFactors = FALSE)
}
summ <- rbind(
  pick(res2, "pack_year", "dose"),
  pick(res3, "pack_year", "dose_tss"),
  pick(res1, "smoke_statuscurrent", "status_current_vs_never", nrow(d)),
  pick(res1, "smoke_statusformer", "status_former_vs_never", nrow(d)),
  data.frame(response = ov1$response, beta = NA_real_, se = NA_real_,
             P = ov1$P, n = nrow(d), model = "status_overall_2df",
             stringsAsFactors = FALSE)
)
summ$FDR <- ave(summ$P, summ$model, FUN = function(p) p.adjust(p, "BH"))

allres <- rbind(transform(res1, model = "status")[, c("model","response","term","beta","se","P")],
                transform(res2, model = "dose")[,   c("model","response","term","beta","se","P")],
                transform(res3, model = "dose_tss")[, c("model","response","term","beta","se","P")])
utils::write.csv(allres, file.path(RES, "immune_dose_assoc.csv"), row.names = FALSE)
utils::write.csv(summ, file.path(RES, "immune_dose_summary.csv"), row.names = FALSE)

cat("\n===== Dose (within ever smokers, per +10 pack-years) =====\n")
x <- summ[summ$model == "dose", ]
x$per10 <- x$beta * 10
print(x[order(x$P), c("response", "per10", "P", "FDR", "n")], row.names = FALSE)

cat("\n===== Overall status (2 df F, never/former/current) =====\n")
y <- summ[summ$model == "status_overall_2df", ]
print(y[order(y$P), c("response", "P", "FDR")], row.names = FALSE)

cat("\n===== After adding centre fixed effects (dose) =====\n")
z <- summ[summ$model == "dose_tss", ]
print(z[order(z$P), c("response", "beta", "P", "FDR", "n")], row.names = FALSE)
