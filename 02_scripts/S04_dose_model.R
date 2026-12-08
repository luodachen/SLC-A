# =============================================================================
# Script          : S04_dose_model.R          [Dose model: Step3 of the analysis workflow]
# Purpose         : Per-CpG dose-response modelling of pack-years with a formal
#                   non-linearity test, reporting linear effects, F tests and FDR.
#                 Per-CpG dose-response modelling of pack-years with a formal
#                 non-linearity test (linear vs restricted cubic spline).
# Input          : 01_data/processed/beta_clean.rds, clinical_clean.rds
#                 03_results/tcga_inventory/E_analysis_ready_samples.csv
#                   (admission whitelist from S01; fall back to full inclusion if missing, optional)
# Output         : 03_results/dose_assoc_cpg.csv
#                 03_results/dose_assoc_gene.csv (if probe annotation is available)
#                 03_results/s04_admission.csv (attrition, for the flow diagram)
#                 03_results/ready_vs_clinical_packyear.csv (cross-specification differences, only when needed)
#                 03_results/samples_dropped_duplicate_case.csv (duplicate tumours, only when needed)
#                 04_figures/fig1_volcano_nonlinear.{png,pdf}
#                 06_logs/S04_sessionInfo.txt
# Run            : Rscript S04_dose_model.R      (any working directory; paths resolved automatically)
#                Environment variables:
#                  SLC_READY_CSV=<path>  Point at another table E
#                  SLC_NO_READY=1        Disable the whitelist and fall back to the legacy logic
#                  SLC_PLATFORM_UPPER=1  Also count cases with undetermined platform as usable (upper-bound specification)
#                  SLC_AVAIL_MIN=0.65    Gate 0 threshold
# Specs          : 450k CpGs x 300 samples, 16 GB RAM, 2-4 h
# -----------------------------------------------------------------------------
# Model (verbatim correspondence with Section 2.3 of the protocol)
#   M0: M ~ age + sex + stage + histology + purity + cellprops        (null model)
#   M1: M0 + pack_year                                                 (linear)
#   M2: M0 + rcs(pack_year, knots = 5 quantiles)                        (spline)
#   F_nonlinear = F test for M1 vs M2  => P_nonlinear
#   F_overall   = F test for M0 vs M2  => P_overall
#
# Why not limma for the primary test:
#   The F test here is a nested-model comparison; limma's empirical Bayes shrinkage targets
#   single-coefficient t tests, with no standard implementation for multi-df F tests. This script
#   computes the RSS for all CpGs at once via an orthogonal QR basis, ~100x faster than lm()+anova().
#   The nested-model F test has no standard limma analogue; the QR-based batch
#   RSS computation is algebraically identical to a per-CpG lm()+anova() loop
#   but ~100x faster.
# =============================================================================

# If the configuration has not been loaded, locate and source S00_config.R automatically
# (Non-ASCII directory names make --file= unreliable under the C locale; search both paths)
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
  if (!nzchar(.cf)) stop("Cannot locate S00_config.R; run from 02_scripts/ or ",
                         "the project root")
  source(.cf)
}

t_start <- Sys.time()
log_rule("S04 dose model (Step3)")

# -----------------------------------------------------------------------------
# 1. Load
# -----------------------------------------------------------------------------
f_beta <- if (SMOKE_TEST) "beta_clean_synth.rds" else "beta_clean.rds"
f_clin <- if (SMOKE_TEST) "clinical_clean_synth.rds" else "clinical_clean.rds"
dat  <- read_input(file.path(DATA_DIR, f_beta), file.path(DATA_DIR, f_clin))
beta <- dat$beta
clin <- dat$clin

n_raw <- nrow(clin)
adm <- data.frame(step = "samples in beta matrix", n = ncol(beta),
                  note = "Number of columns in the input matrix equals the number of samples", stringsAsFactors = FALSE)
add_adm <- function(step, n, note = "") {
  adm <<- rbind(adm, data.frame(step = step, n = as.integer(n), note = note,
                                stringsAsFactors = FALSE))
}

# -----------------------------------------------------------------------------
# 1b. Admission list from table E (S01)
# -----------------------------------------------------------------------------
# * Why table E is read again in S04 *
#   S01 has already adjudicated platform usability and pack-year plausibility; the conclusions
#   are in E_analysis_ready_samples.csv. If S04 ignored this table and re-derived eligibility
#   using pack_year > 0, the two specifications would diverge: cases flagged implausible by S01
#   (e.g., pack-year = 1900) would leak back into the dose model, and the n in the S01 report
#   would disagree with the paper's flow diagram — reviewers would spot the mismatch.
#   S01 already adjudicated platform and pack-year quality; re-deriving that
#   here would let "implausible" cases leak back in and make the sample size in
#   the flow diagram disagree with the analysis.
#
# * Table E is not a substitute for the clinical table *
#   It contains only platform/group/pack-year/cessation stratum, not sex, stage, histology, purity
#   or cell fractions. Covariates must still come from clinical_clean.rds; table E is a whitelist only.
#   Table E is a whitelist only — it carries no covariates (sex, stage,
#   histology, purity, cell fractions), which still come from clinical_clean.
#
# * Three fallback conditions, any of which reverts to the legacy full-cohort logic *
#   1) Smoke test (synthetic data has no TCGA barcodes) / 2) SLC_NO_READY=1 set
#   3) Table E missing, unreadable, incomplete, or matching < 50% of beta column names
#   Fall back to the legacy path when: smoke test, SLC_NO_READY=1, or table E
#   is missing/unreadable/incomplete, or matches < 50% of the beta columns.
READY_CSV <- Sys.getenv("SLC_READY_CSV",
                        unset = file.path(RES_DIR, "tcga_inventory",
                                          "E_analysis_ready_samples.csv"))
USE_READY <- (!SMOKE_TEST || identical(Sys.getenv("SLC_FORCE_READY"), "1")) &&
  !identical(Sys.getenv("SLC_NO_READY"), "1") &&
  isTRUE(file.exists(READY_CSV))

# Lenient parsing of logical columns: read.csv may yield TRUE/FALSE, "TRUE", "T", or 1/0
as_flag <- function(v) {
  if (is.logical(v)) return(!is.na(v) & v)
  s <- toupper(trimws(as.character(v)))
  s %in% c("TRUE", "T", "1", "YES", "Y")
}

# Extract the 12-character case ID (TCGA-XX-XXXX) from sample_id / barcode
# TCGA case barcode is exactly 12 characters; anything longer is a sample-level
# barcode (aliquot/slide), so the first 12 characters identify the patient.
tcga_case <- function(x) {
  s <- toupper(trimws(as.character(x)))
  out <- rep(NA_character_, length(s))
  hit <- grepl("^TCGA-[0-9A-Z]{2}-[0-9A-Z]{4}", s)
  out[hit] <- substr(s[hit], 1L, 12L)
  out
}

ready <- NULL
if (USE_READY) {
  ready <- tryCatch(
    utils::read.csv(READY_CSV, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL, warning = function(w) NULL)

  if (!is.null(ready) && nrow(ready) >= 1L && ncol(ready) >= 3L) {
    # A BOM-prefixed CSV on Windows turns the first column into "ï..case"; clean column names first
    names(ready)[1] <- gsub("[^[:alnum:]_.]", "", names(ready)[1])
    miss <- setdiff(c("case", "platform_usable", "pack_year_flag"), names(ready))
    if (length(miss)) {
      log_msg("!! Table E misses columns: ", paste(miss, collapse = ", "),
              " — ignoring table E and falling back")
      ready <- NULL
    }
  } else {
    log_msg("!! Table E is empty or unreadable — falling back")
    ready <- NULL
  }
}

log_msg(if (!is.null(ready)) paste0("Admission list: ", basename(READY_CSV),
                                    " (", nrow(ready), " cases, from S01)")
        else if (SMOKE_TEST) "Admission list: smoke test, table E skipped (full synthetic cohort)"
        else if (identical(Sys.getenv("SLC_NO_READY"), "1")) "Admission list: explicitly disabled via SLC_NO_READY=1"
        else paste0("Admission list: ", READY_CSV, " not found; falling back to full inclusion"))

# --- Gate 0: pack-year availability (must be computed before any filtering) ---
# The gate measures the proportion of ever-smokers with pack_year > 0. Filtering on
# pack_year > 0 before measuring would make that proportion identically 100%, so the
# 65% gate could never fail; the count is therefore taken on the unfiltered cohort.
#
# Specification: denominator = ever-smokers, numerator = those with usable pack-years (> 0).
# Never-smokers have pack-year = 0 by definition and would dilute the true missingness,
# so they are not part of the denominator.
AVAIL_MIN <- suppressWarnings(as.numeric(Sys.getenv("SLC_AVAIL_MIN", unset = "0.65")))
if (!is.finite(AVAIL_MIN)) AVAIL_MIN <- 0.65

if (!is.null(ready) && "smoke_group" %in% names(ready)) {
  sg_e     <- tolower(trimws(as.character(ready$smoke_group)))
  ever_e   <- sg_e %in% c("former", "current")
  flag_ok_e <- tolower(trimws(as.character(ready$pack_year_flag))) == "ok"
  plat_ok_e <- as_flag(ready$platform_usable)
  avail_num <- sum(ever_e & flag_ok_e)
  avail_den <- sum(ever_e)
  avail_use <- if (sum(ever_e & plat_ok_e) > 0)
    sum(ever_e & plat_ok_e & flag_ok_e) / sum(ever_e & plat_ok_e) else NA_real_
} else {
  py0    <- suppressWarnings(as.numeric(clin$pack_year))
  ever_c <- clin$smoke_status %in% c("former", "current")
  avail_num <- sum(ever_c & !is.na(py0) & py0 > 0)
  avail_den <- sum(ever_c)
  avail_use <- NA_real_
}
avail <- if (avail_den > 0) avail_num / avail_den else NA_real_

log_msg(sprintf(paste0("Gate 0 — pack-year availability (ever-smokers, pre-filter)",
                       " = %.1f%% = %d / %d (threshold %.0f%%)"),
                100 * avail, avail_num, avail_den, 100 * AVAIL_MIN))
if (!is.na(avail_use)) {
  log_msg(sprintf("    Availability among platform-usable cases: %.1f%%",
                  100 * avail_use))
}
if (!is.na(avail) && avail < AVAIL_MIN) {
  log_msg("!! Gate failed: pack-year availability below threshold; revisit the protocol (binary exposure or TRACERx)")
  log_msg("!! GATE FAILED: pack-year availability below threshold; revisit study design")
}

# -----------------------------------------------------------------------------
# 1c. Apply the whitelist
# -----------------------------------------------------------------------------
if (!is.null(ready)) {
  # --- Whitelist: platform usable and pack-year flagged ok --------------------
  # SLC_PLATFORM_UPPER=1 enables the upper-bound specification: cases with undetermined
  # platform are included (naming irregularities, not missing samples; n can be raised).
  if (identical(Sys.getenv("SLC_PLATFORM_UPPER"), "1") && "platforms" %in% names(ready)) {
    p <- toupper(trimws(as.character(ready$platforms)))
    undet <- !is.na(p) & nzchar(p) & !grepl("HM450|EPIC|HM27", p)
    log_msg("Upper-bound platform mode enabled: adding ",
            sum(undet), " cases with undetermined platform")
    plat_ok_e <- plat_ok_e | undet
  }
  ready_case <- toupper(trimws(as.character(ready$case)))
  # Keep only one row per duplicated case, so match() cannot pick a different row and shift pack-years
  keep_row <- !duplicated(ready_case)
  if (sum(keep_row) < length(keep_row)) {
    log_msg("  Note: table E has ", sum(!keep_row), " duplicated case rows; keeping the first row")
    ready <- ready[keep_row, , drop = FALSE]
    ready_case <- ready_case[keep_row]
    flag_ok_e <- flag_ok_e[keep_row]
    plat_ok_e <- plat_ok_e[keep_row]
  }
  wl <- unique(ready_case[plat_ok_e & flag_ok_e & !is.na(ready_case)])
  log_msg("Whitelisted cases = ", length(wl),
          " (platform_usable & pack_year_flag=ok)")

  # --- Map beta columns onto case barcodes -----------------------------------
  cand_col <- intersect(c("case", "patient", "patient_id",
                          "bcr_patient_barcode", "submitter_id"), names(clin))
  case_vec <- rep(NA_character_, nrow(clin))
  map_by <- "none"
  for (cc in cand_col) {
    v <- toupper(trimws(as.character(clin[[cc]])))
    if (sum(!is.na(v) & nzchar(v)) >= 0.9 * nrow(clin)) {
      case_vec <- v; map_by <- cc; break
    }
  }
  if (identical(map_by, "none")) {
    case_vec <- tcga_case(clin$sample_id)
    if (any(!is.na(case_vec))) {
      map_by <- "sample_id[1:12]"
    } else {
      # When identifiers are not TCGA barcodes (SRA IDs, in-house IDs, synthetic data),
      # compare the full sample_id with table E's case column; this works whenever both use the same scheme.
      # Non-TCGA identifiers: compare the full sample_id against table E's case
      # column, which works whenever both sides use the same numbering scheme.
      case_vec <- toupper(trimws(as.character(clin$sample_id)))
      if (any(nzchar(case_vec))) map_by <- "sample_id[full]"
    }
  }
  match_rate <- if (all(is.na(case_vec))) 0 else mean(case_vec %in% ready_case, na.rm = TRUE)
  log_msg(sprintf("Case mapping: using %s, matched table E %.1f%% (%d / %d)",
                  map_by, 100 * match_rate,
                  sum(case_vec %in% ready_case, na.rm = TRUE), nrow(clin)))

  # * A low match rate means wrong barcode format, not a small cohort *
  #   The only correct action is to fall back with a warning, never continue with zero samples.
  #   A low match rate means the barcode format differs, not that the cohort is
  #   small. Fall back loudly instead of carrying zero samples forward.
  if (!is.finite(match_rate) || match_rate < 0.5) {
    log_msg("!! Match rate < 50%, diagnosed as a barcode layout mismatch")
    log_msg("!! Falling back to the legacy filter; no samples have been modified")
    log_msg("!! If the barcodes are correct, use SLC_READY_CSV=<path> to point at the right table E")
    ready <- NULL
  }
}

if (!is.null(ready)) {
  add_adm("mapped to table E", sum(case_vec %in% ready_case), basename(READY_CSV))
  in_wl <- !is.na(case_vec) & case_vec %in% wl
  add_adm("platform & pack-year ok", sum(in_wl), "Whitelist")
  log_msg("Removed by whitelist: ", nrow(clin) - sum(in_wl), " cases")

  beta <- beta[, in_wl, drop = FALSE]
  clin <- clin[in_wl, , drop = FALSE]
  case_vec <- case_vec[in_wl]

  # --- Multiple tumour samples per case: keep one by sample_id order -----------
  # * Failing to de-duplicate creates pseudo-replication *
  #   Two tumours from one patient treated as independent observations systematically understate
  #   the SE; on 450K arrays this pushes borderline CpGs past FDR. Which sample is kept does not
  #   affect conclusions (same origin), but the rule must be fixed or n will differ across runs.
  #   Duplicate tumours from one patient would be treated as independent
  #   observations, understating the SE genome-wide. Keep one per case by a
  #   fixed rule so n is reproducible.
  if (anyDuplicated(case_vec)) {
    ord <- order(clin$sample_id)
    first_idx <- ord[!duplicated(case_vec[ord])]
    drop_idx <- setdiff(seq_len(nrow(clin)), first_idx)
    dup_tab <- data.frame(
      case = case_vec[drop_idx],
      sample_dropped = clin$sample_id[drop_idx],
      sample_kept = clin$sample_id[match(case_vec[drop_idx], case_vec[first_idx])],
      stringsAsFactors = FALSE)
    utils::write.csv(dup_tab, file.path(RES_DIR, "samples_dropped_duplicate_case.csv"),
                     row.names = FALSE)
    log_msg("!! ", length(drop_idx), " samples from duplicate tumours of included cases were dropped (smallest sample_id kept)")
    log_msg("!! duplicate tumours dropped: ", length(drop_idx),
            " (detail -> samples_dropped_duplicate_case.csv)")
    beta <- beta[, first_idx, drop = FALSE]
    clin <- clin[first_idx, , drop = FALSE]
    case_vec <- case_vec[first_idx]
  }
  add_adm("after case de-duplication", nrow(clin), "One sample per case")

  # --- Cross-check of the two pack-year derivations ---------------------------
  # S01 derived pack-years from raw fields (never=0, implausible values intercepted), while
  # clinical_clean's pack_year comes from cleaning; different sources must be reported: silently
  # adopting either would decouple the Methods exposure definition from the data actually modelled.
  # Two independent derivations of pack-years must be reconciled explicitly;
  # silently taking either one breaks the link between Methods and the model.
  if ("pack_year" %in% names(ready)) {
    py_c <- suppressWarnings(as.numeric(clin$pack_year))
    py_e <- suppressWarnings(as.numeric(ready$pack_year[match(case_vec, ready_case)]))
  } else {
    py_c <- py_e <- rep(NA_real_, nrow(clin))
    log_msg("  Note: table E has no pack_year column; cross-check skipped")
  }
  both <- !is.na(py_c) & !is.na(py_e)
  if (any(both)) {
    dd <- abs(py_c[both] - py_e[both])
    n_diff <- sum(dd > 0.05)
    log_msg(sprintf("Pack-year cross-check: %d comparable cases, %d discordant (%.1f%%), median absolute difference %.2f pack-years",
                    sum(both), n_diff, 100 * n_diff / sum(both),
                    if (n_diff > 0) stats::median(dd) else 0))
    if (n_diff / sum(both) > 0.20) {
      log_msg("!! Discordance > 20%: S01's derived values and clinical_clean$pack_year come from different sources")
      log_msg("!! The primary analysis still uses clinical_clean$pack_year (consistent with S05/S06), but resolve manually before writing Methods")
      log_msg("!! >20% disagreement: reconcile manually before writing the Methods")
    }
    if (n_diff > 0) {
      cc <- data.frame(case = case_vec[both], sample_id = clin$sample_id[both],
                       pack_year_clinical = round(py_c[both], 3),
                       pack_year_S01 = round(py_e[both], 3),
                       abs_diff = round(dd, 3), stringsAsFactors = FALSE)
      cc <- cc[order(-cc$abs_diff), ]
      utils::write.csv(cc, file.path(RES_DIR, "ready_vs_clinical_packyear.csv"),
                       row.names = FALSE)
      log_msg("  Detail -> ready_vs_clinical_packyear.csv")
    }
  }
}

# -----------------------------------------------------------------------------
# 1d. Exposure and covariate filter
# -----------------------------------------------------------------------------
# The dose model includes ever-smokers only (never-smokers have pack_year = 0, causing zero inflation)
# Dose model restricted to ever-smokers; never-smokers create a spike at 0.
keep <- clin$smoke_status %in% c("former", "current") &
  !is.na(clin$pack_year) & clin$pack_year > 0
add_adm("ever-smoker with pack-year", sum(keep), "Exposure available")

# Complete covariates
# * Use covars_usable() rather than COVARS directly *
#   In real data some covariate columns may be entirely NA (e.g., airway basal-cell fraction
#   needs a lung-specific reference matrix). complete.cases(COVARS) would then drop all samples,
#   looking like "bad data" when the variable was simply not measured; this function drops columns.
# Drop unusable covariate COLUMNS rather than every sample: an all-NA column
# would otherwise wipe out the whole cohort and masquerade as bad data.
CV <- covars_usable(clin, tag = "S04")
cov_ok <- stats::complete.cases(clin[, CV, drop = FALSE])
add_adm("complete covariates", sum(keep & cov_ok), paste(CV, collapse = ","))
keep <- keep & cov_ok

log_msg("Samples: loaded = ", n_raw,
        " ; analysed = ", sum(keep),
        " ; excluded = ", sum(!keep))
if (sum(keep) < 60) {
  log_msg("!! Fewer than 60 ever-smokers")
  if (!is.null(ready)) {
    log_msg("!! With table E a small n usually reflects strict filtering; try SLC_PLATFORM_UPPER=1 for the upper bound")
    log_msg("!! With table E the shortfall is usually the whitelist; try SLC_PLATFORM_UPPER=1")
  }
  stop("Too few ever-smokers (n < 60) to fit the model")
}

beta <- beta[, keep, drop = FALSE]
clin <- clin[keep, , drop = FALSE]
add_adm("analysed", nrow(clin), "Entered the dose model")

# Persist the attrition table: it directly supplies the paper's flow diagram and reviewer checks
# Write the attrition table — it is the flow diagram in tabular form.
utils::write.csv(adm, file.path(RES_DIR, "s04_admission.csv"), row.names = FALSE)
log_msg("Attrition written: s04_admission.csv (", nrow(adm), " steps)")
for (i in seq_len(nrow(adm))) {
  log_msg(sprintf("  %-32s %6d  %s", adm$step[i], adm$n[i], adm$note[i]))
}

# -----------------------------------------------------------------------------
# 2. Design matrices
# -----------------------------------------------------------------------------
py <- as.numeric(clin$pack_year)
Yt <- if (USE_MVALUES) t(beta2m(beta)) else t(beta)   # samples x CpGs
n  <- nrow(Yt)
log_msg("Modelling scale: ", if (USE_MVALUES) "M-value" else "beta-value",
        " ; n = ", n, " ; CpG = ", ncol(Yt))

# Covariate matrix: build_covariates() automatically drops columns collinear with the intercept
# Typically the six cell proportions sum to 1 (see S00_config.R)
# build_covariates() drops columns that are perfectly collinear with the
# intercept — typically the cell proportions, which sum to 1.
X0 <- build_covariates(clin, vars = CV, tag = "S04")
X1 <- cbind(X0, pack_year = py)

# RCS knots at pack-year quantiles; de-duplicate discrete ties and keep at least three
# Knots at pack-year quantiles; de-duplicate in case of discrete ties.
kn <- unname(stats::quantile(py, probs = RCS_KNOTS_Q, na.rm = TRUE))
kn <- sort(unique(round(kn, 4)))
if (length(kn) < 3) {
  kn <- unname(stats::quantile(py, probs = c(0.1, 0.5, 0.9)))
  kn <- sort(unique(kn))
}
if (length(kn) < 3) stop("pack_year too discrete for RCS spline construction")
B_rcs <- rcs_basis(py, kn)
colnames(B_rcs) <- paste0("rcs", seq_len(ncol(B_rcs)))
X2 <- cbind(X0, B_rcs)

log_msg("RCS knots (pack-years): ", paste(round(kn, 1), collapse = ", "))
log_msg(sprintf("Design columns: M0=%d, M1=%d, M2=%d (nonlinearity df=%d)",
                ncol(X0), ncol(X1), ncol(X2), ncol(X2) - ncol(X1)))

pr0 <- qr_prep(X0); pr1 <- qr_prep(X1); pr2 <- qr_prep(X2)
df_res <- n - pr2$rank
if (df_res < 10) stop("Insufficient residual degrees of freedom")

# Degrees of freedom for the non-linearity and overall tests
df_nonlin <- pr2$rank - pr1$rank
df_overall <- pr2$rank - pr0$rank

# -----------------------------------------------------------------------------
# 3. Chunked computation
# -----------------------------------------------------------------------------
grid_py <- seq(0, stats::quantile(py, 0.95), length.out = 20)   # prediction grid
Xg <- cbind(1, rcs_basis(grid_py, kn))                          # grid design (intercept + spline only)

res_list <- vector("list", 0)
big <- chunk_idx(ncol(Yt), CHUNK_SIZE)
log_msg("Number of chunks = ", length(big))

for (bi in seq_along(big)) {
  cols <- big[[bi]]
  Y <- Yt[, cols, drop = FALSE]

  rss0 <- qr_rss(pr0, Y)
  rss1 <- qr_rss(pr1, Y)
  rss2 <- qr_rss(pr2, Y)
  rss2[rss2 <= 0] <- NA_real_

  F_ov <- ((rss0 - rss2) / df_overall) / (rss2 / df_res)
  F_li <- ((rss0 - rss1) / (pr1$rank - pr0$rank)) / (rss1 / (n - pr1$rank))
  F_nl <- ((rss1 - rss2) / df_nonlin) / (rss2 / df_res)

  P_ov <- stats::pf(F_ov, df_overall, df_res, lower.tail = FALSE)
  P_li <- stats::pf(F_li, pr1$rank - pr0$rank, n - pr1$rank, lower.tail = FALSE)
  P_nl <- stats::pf(F_nl, df_nonlin, df_res, lower.tail = FALSE)

  # pack-year coefficient from the linear model (M-value per pack-year)
  cf1 <- qr.coef(qr(X1), Y)
  dM_per_py <- cf1["pack_year", ]

  # M-value range of the fitted spline over the observed range, converted to beta scale
  # Range of the fitted spline over the observed range, mapped to beta scale.
  cf2 <- qr.coef(qr(X2), Y)
  cf_g <- cf2[c(1, (ncol(X2) - ncol(B_rcs) + 1):ncol(X2)), , drop = FALSE]
  predM <- Xg %*% cf_g
  predB <- m2beta(predM)
  # If NA/NaN appears, return NA rather than letting range() emit -Inf and corrupt downstream gates
  # Return NA rather than letting range() emit -Inf and poison downstream gates.
  delta_beta <- apply(predB, 2, function(v) {
    if (anyNA(v)) return(NA_real_)
    d <- diff(range(v))
    if (is.finite(d)) d else NA_real_
  })

  res_list[[bi]] <- data.frame(
    cpg = colnames(Y),
    dM_per_py = as.numeric(dM_per_py),
    delta_beta = as.numeric(delta_beta),
    F_overall = as.numeric(F_ov), P_overall = as.numeric(P_ov),
    F_linear  = as.numeric(F_li), P_linear  = as.numeric(P_li),
    F_nonlin  = as.numeric(F_nl), P_nonlin  = as.numeric(P_nl),
    stringsAsFactors = FALSE
  )
  log_msg(sprintf("  chunk %d/%d done (%.0fs)", bi, length(big),
                  as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
}

res <- do.call(rbind, res_list)
res$FDR_overall <- stats::p.adjust(res$P_overall, method = "BH")
res$FDR_linear  <- stats::p.adjust(res$P_linear,  method = "BH")
res$FDR_nonlin  <- stats::p.adjust(res$P_nonlin,  method = "BH")
res <- res[order(res$P_nonlin), ]

# -----------------------------------------------------------------------------
# 4. Gate for H1
# -----------------------------------------------------------------------------
sig_nonlin <- res$FDR_nonlin < FDR_CUT & res$delta_beta >= EFFECT_SCREEN
n_sig <- sum(sig_nonlin, na.rm = TRUE)
log_msg(sprintf("CpGs with FDR(nonlinear) < %.2f and Δβ >= %.2f: count = %d (threshold %d)",
                FDR_CUT, EFFECT_SCREEN, n_sig, NONLIN_FDR_MIN))
h1_pass <- n_sig >= NONLIN_FDR_MIN
log_msg(if (h1_pass) "==> H1 PASSED: non-linearity detected"
        else "==> H1 FAILED: follow pre-specified fallback (linear model or revised direction)")

# -----------------------------------------------------------------------------
# 5. Write outputs
# -----------------------------------------------------------------------------
out_csv <- file.path(RES_DIR, "dose_assoc_cpg.csv")
utils::write.csv(res, out_csv, row.names = FALSE)
log_msg("Written: ", basename(out_csv), " (", nrow(res), " rows)")

# Gene-level summary requires probe annotation; if absent, warn but do not fail.
# Gene-level roll-up requires probe annotation; warn (not fail) if absent.
anno_f <- file.path(EXT_DIR, "probe_annotation.csv")
if (file.exists(anno_f)) {
  anno <- utils::read.csv(anno_f, stringsAsFactors = FALSE)
  if (all(c("cpg", "gene") %in% names(anno))) {
    mg <- merge(res, anno[, c("cpg", "gene")], by = "cpg")
    gene_tab <- do.call(rbind, lapply(split(mg, mg$gene), function(d) {
      data.frame(gene = d$gene[1],
                 n_cpg = nrow(d),
                 min_P_nonlin = min(d$P_nonlin, na.rm = TRUE),
                 max_delta_beta = max(d$delta_beta, na.rm = TRUE),
                 mean_dM_per_py = mean(d$dM_per_py, na.rm = TRUE))
    }))
    gene_tab$FDR_gene <- stats::p.adjust(gene_tab$min_P_nonlin, method = "BH")
    gene_tab <- gene_tab[order(gene_tab$FDR_gene), ]
    utils::write.csv(gene_tab, file.path(RES_DIR, "dose_assoc_gene.csv"), row.names = FALSE)
    log_msg("Written: dose_assoc_gene.csv (", nrow(gene_tab), " genes)")
  }
} else {
  log_msg("Note: probe_annotation.csv not found; gene-level summary skipped (not an error)")
  log_msg("       gene-level table skipped; this is not an error")
}

# Compact table for direct reading by Step4 / Step5
saveRDS(res, file.path(RES_DIR, "dose_assoc_cpg.rds"))
# Also persist the analysed sample list so S05/S06 use the same samples (no sample drift)
# Persist the analysed sample list so S05/S06 use exactly the same samples.
saveRDS(clin$sample_id, file.path(RES_DIR, "samples_ever.rds"))

# -----------------------------------------------------------------------------
# 6. Volcano plot (P_nonlin vs Δβ)
# -----------------------------------------------------------------------------
if (requireNamespace("grDevices", quietly = TRUE)) {
  sig_plot <- sig_nonlin; sig_plot[is.na(sig_plot)] <- FALSE
  save_fig("fig1_volcano_nonlinear", function() {
    y <- -log10(pmax(res$P_nonlin, 1e-300))
    col <- ifelse(sig_plot, "#B2182B", "grey72")
    plot(res$delta_beta, y, pch = 16, cex = 0.42, col = col,
         xlab = expression("Max |"*Delta*beta*"| over pack-year range"),
         ylab = expression(-log[10](italic(P)[nonlinear])),
         main = "Non-linearity scan")
    abline(h = -log10(0.05), lty = 2, col = "grey30")
    legend("topleft", bty = "n", pch = 16, cex = 0.75,
           col = c("#B2182B", "grey72", NA), lty = c(NA, NA, 2),
           legend = c(sprintf("FDR<0.05 & |d beta|>=%.2f (n=%d)", EFFECT_SCREEN, n_sig),
                      sprintf("others (n=%d)", nrow(res) - n_sig),
                      "P = 0.05 (uncorrected)"))
  })
}

# -----------------------------------------------------------------------------
# 7. Smoke test: compare against ground truth
# -----------------------------------------------------------------------------
truth_f <- file.path(DATA_DIR, "truth_synth.rds")
if (SMOKE_TEST && file.exists(truth_f)) {
  truth <- readRDS(truth_f)
  m <- merge(res, truth, by = "cpg")
  tp <- sum(m$class == "dose_breakpoint" & sig_nonlin[match(m$cpg, res$cpg)])
  log_msg("---- Truth recovery ----")
  log_msg(sprintf("Implanted breakpoint CpGs = %d, classified as non-linear = %d (recall = %.1f%%)",
                  sum(truth$class == "dose_breakpoint"), tp,
                  100 * tp / max(1, sum(truth$class == "dose_breakpoint"))))
  noise_pass <- sum(m$class == "noise" & m$FDR_nonlin < FDR_CUT & m$delta_beta >= EFFECT_SCREEN)
  log_msg(sprintf("False-positive noise CpGs = %d / %d (FPR = %.2f%%)",
                  noise_pass, sum(truth$class == "noise"),
                  100 * noise_pass / max(1, sum(truth$class == "noise"))))
}

log_msg(sprintf("S04 completed in %.1f s", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
dump_session("S04")

# Objects returned to the driver
S04_OUT <- list(n_cpg = nrow(res), n_sig = n_sig, h1_pass = h1_pass,
                knots = kn, n_samples = n)
