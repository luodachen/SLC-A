# =============================================================================
# S90_export_supplementary.R  ·  Supplementary Tables export (T2)
#
# Only performs "formatting and trimming"; no new statistics are generated:
#   all values are read from the raw outputs in 03_results/ (or aggregated directly from f3_dose_params.csv),
#   to ensure the supplementary material, main text and figures share one source, with no two sets of definitions.
#
# Inputs: 03_results/f3_dose_params.csv (296,765 × 20)
#       03_results/{f3_summary,f3_spline_sensitivity,f3_status_contrasts}.csv
#       03_results/{l2b_lambda_summary,l2b_permutation_summary}.csv
#       03_results/f1_table1_balance.csv
#         03_results/fig4b_sens_panels.csv (T1 output)
#       03_results/immune_dose_summary.csv
#         01_data/processed/probe_annotation.csv (annotation columns only)
# Outputs: 05_manuscript/supplementary/TableS*.csv + TableS1f_full.csv.gz
# =============================================================================

suppressWarnings(suppressMessages({
  ROOT <- normalizePath(if (file.exists("01_data/processed/beta_clean.rds")) "." else "..")
  RES  <- file.path(ROOT, "03_results")
  PROC <- file.path(ROOT, "01_data", "processed")
  OUT  <- file.path(ROOT, "05_manuscript", "supplementary")
  dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
}))
suppressWarnings(suppressMessages(library(data.table)))

say <- function(...) cat(sprintf(...), "\n", sep = "")
rd  <- function(f) fread(file.path(RES, f), showProgress = FALSE)

# Consistent numeric formatting: P/FDR keep significant digits to avoid noisy output such as 1.2345678901234e-07
sig <- function(x, k = 3) signif(x, k)

# ---- 1. Main dose table ----------------------------------------------------
say("[1/5] Reading dose parameter table")
dp <- fread(file.path(RES, "f3_dose_params.csv"), showProgress = FALSE)
say("      %s rows × %d columns", format(nrow(dp), big.mark = ","), ncol(dp))

ann <- fread(file.path(PROC, "probe_annotation.csv"),
             select = c("cpg", "chr", "pos", "gene", "region_class", "cgi_relation"),
             showProgress = FALSE)
dp <- merge(ann, dp, by = "cpg", all.y = TRUE, sort = FALSE)
say("      %s rows after annotation merge, %d unannotated",
    format(nrow(dp), big.mark = ","), sum(is.na(dp$chr)))

# FDR<0.05 in any model; and the "dual criterion" (FDR<0.05 and |Δβ|≥0.05)
FDRC <- c("FDR_cont", "FDR_spline", "FDR_nonlin", "FDR_quart", "FDR_med")
dp[, min_FDR_any := do.call(pmin, c(.SD, na.rm = TRUE)), .SDcols = FDRC]
dp[, n_models_FDR05 := rowSums(.SD < 0.05, na.rm = TRUE), .SDcols = FDRC]
dp[, abs_dbeta := abs(dbeta_per10)]
dp[, direction := fifelse(dbeta_per10 < 0, "hypomethylated", "hypermethylated")]

# ---- 1a Model-level summary ------------------------------------------------
s1a <- rd("f3_summary.csv")
# n_dual is NA in the source table for the quartile and median dichotomisations (F3 did not explicitly compute the intersection).
# When n_fdr05 = 0 the dual-criterion count must be 0 (empty set, empty intersection), so it is filled with 0 by definition here,
# and the README notes that this is a derived value rather than a new computation.
s1a[, n_dual := fifelse(is.na(n_dual) & n_fdr05 == 0, 0L, as.integer(n_dual))]
s1a[, `:=`(n_cpg_tested = nrow(dp),
           effect_floor = 0.05)]
s1a <- s1a[, .(parameterisation, df, n_cpg_tested, n_fdr05, n_dual,
               min_fdr = sig(min_fdr, 3), min_p = sig(min_p, 3), effect_floor)]
fwrite(s1a, file.path(OUT, "TableS1a_model_level_summary.csv"))
say("[1a] %d parameterisations", nrow(s1a))

# ---- 1b Spline sensitivity -------------------------------------------------
s1b <- rd("f3_spline_sensitivity.csv")
fwrite(s1b, file.path(OUT, "TableS1b_spline_sensitivity.csv"))

# ---- 1c Status contrasts ---------------------------------------------------
s1c <- rd("f3_status_contrasts.csv")
fwrite(s1c, file.path(OUT, "TableS1c_status_contrasts.csv"))

# ---- 1d Sites reaching FDR<0.05 (underlying table for "269/293 sites" in the main text)--------------------
s1d <- dp[n_models_FDR05 > 0]
setorder(s1d, min_FDR_any)
s1d_out <- s1d[, .(cpg, gene, chr, pos, region_class, cgi_relation,
                    dbeta_per10 = sig(dbeta_per10, 3), direction,
                    abs_dbeta = sig(abs_dbeta, 3),
                    P_cont = sig(P_cont), FDR_cont = sig(FDR_cont),
                    P_spline = sig(P_spline), FDR_spline = sig(FDR_spline),
                    P_nonlin = sig(P_nonlin), FDR_nonlin = sig(FDR_nonlin),
                    P_quart = sig(P_quart), FDR_quart = sig(FDR_quart),
                    P_med = sig(P_med), FDR_med = sig(FDR_med),
                    min_FDR = sig(min_FDR_any), n_models = n_models_FDR05)]
fwrite(s1d_out, file.path(OUT, "TableS1d_cpg_fdr05_any_model.csv"))
say("[1d] FDR<0.05 (any model): %d sites; of which %d meet the dual criterion",
    nrow(s1d), sum(s1d$abs_dbeta >= 0.05))

# ---- 1e Effect-size stratified distribution (underlying table for "286/293 in the lowest bin")------------------------
brks <- c(0, 0.005, 0.010, 0.015, 0.020, 0.025, 0.030, 0.035, 0.050, Inf)
lab  <- c("0-0.005", "0.005-0.010", "0.010-0.015", "0.015-0.020",
          "0.020-0.025", "0.025-0.030", "0.030-0.035", "0.035-0.050", ">=0.050")
dp[, bin := cut(abs_dbeta, breaks = brks, labels = lab, right = FALSE)]
s1e <- dp[, .(n_cpg = .N,
              n_fdr05_cont   = sum(FDR_cont   < 0.05, na.rm = TRUE),
              n_fdr05_spline = sum(FDR_spline < 0.05, na.rm = TRUE),
              n_fdr05_nonlin = sum(FDR_nonlin < 0.05, na.rm = TRUE),
              n_fdr05_any    = sum(n_models_FDR05 > 0),
              n_dual         = sum(n_models_FDR05 > 0 & abs_dbeta >= 0.05)),
          by = bin]
# Empty bins must be retained (that "|Δβ| ≥ 0.035 contains none" is itself a finding and must not be silently dropped)
s1e <- merge(data.table(bin = factor(lab, levels = lab)), s1e, by = "bin", all.x = TRUE)
for (v in c("n_cpg", "n_fdr05_cont", "n_fdr05_spline", "n_fdr05_nonlin",
            "n_fdr05_any", "n_dual")) set(s1e, which(is.na(s1e[[v]])), v, 0L)
setorder(s1e, bin)
s1e[, pct_of_tested := round(100 * n_cpg / nrow(dp), 2)]
fwrite(s1e, file.path(OUT, "TableS1e_effect_size_distribution.csv"))
print(s1e)

# ---- 1f Full table (compressed) -------------------------------------------
say("[1f] Exporting full table (gzip)")
full <- dp[, .(cpg, gene, chr, pos, region_class, cgi_relation,
               F_cont, F_spline, F_nonlin, F_quart, F_med,
               slope_per_py = sig(slope_per_py, 4),
               dbeta_per10 = sig(dbeta_per10, 4), direction,
               P_cont = sig(P_cont), FDR_cont = sig(FDR_cont),
               P_spline = sig(P_spline), FDR_spline = sig(FDR_spline),
               P_nonlin = sig(P_nonlin), FDR_nonlin = sig(FDR_nonlin),
               P_quart = sig(P_quart), FDR_quart = sig(FDR_quart),
               P_med = sig(P_med), FDR_med = sig(FDR_med),
               P_nonlin_wins = sig(P_nonlin_wins), FDR_nonlin_wins = sig(FDR_nonlin_wins),
               min_FDR_any = sig(min_FDR_any), n_models_FDR05)]
# fwrite accepts only file paths (not gzfile connections), so write to a temporary file first and then compress it as a binary stream
tmpcsv <- tempfile(fileext = ".csv")
fwrite(full, tmpcsv)
dest <- file.path(OUT, "TableS1f_dose_response_full.csv.gz")
inp <- file(tmpcsv, "rb"); outp <- gzfile(dest, "wb")
repeat {
  buf <- readBin(inp, "raw", 4e6)
  if (!length(buf)) break
  writeBin(buf, outp)
}
close(inp); close(outp); unlink(tmpcsv)
say("      %.1f MB", file.info(dest)$size / 1e6)

# ---- 2. λ attribution by stratum ------------------------------------------
say("[2/5] λ attribution and permutation null distribution")
s2a <- rd("l2b_lambda_summary.csv")
num2 <- c("lambda", "prop_p05", "prop_p01", "med_abs_r", "min_p")
s2a[, (num2) := lapply(.SD, sig, 3), .SDcols = num2]
fwrite(s2a, file.path(OUT, "TableS2a_lambda_by_model.csv"))

s2b <- rd("l2b_permutation_summary.csv")
num2b <- c("observed", "q10", "q50", "q90", "min", "max", "emp_P")
s2b[, (num2b) := lapply(.SD, sig, 3), .SDcols = num2b]
fwrite(s2b, file.path(OUT, "TableS2b_permutation_null.csv"))

# ---- 3. Table 1 ------------------------------------------------------------
say("[3/5] Table 1")
t1 <- rd("f1_table1_balance.csv")
# Precision is set by variable type and cannot be uniform:
#   proportions (composition fractions) collapse to "0.1 ± 0.0" with one decimal, so two are required;
#   pack-years are integers (raw data are integer pack-years); binary variables are given as percentages.
dec <- ifelse(grepl("fraction", t1$variable, ignore.case = TRUE), 2,
       ifelse(grepl("pack", t1$variable, ignore.case = TRUE), 0, 1))
fmt <- function(v, sd, type, d) {
  v <- as.numeric(v); sd <- as.numeric(sd)
  out <- sprintf("%.*f", d, v)                     # binary: point estimate only
  isc <- type != "bin" & !is.na(sd) & !is.na(v)
  out[isc] <- sprintf("%.*f \u00b1 %.*f", d[isc], v[isc], d[isc], sd[isc])
  out
}
t1[, `:=`(never   = fmt(never_val,   never_sd,   type, dec),
          former  = fmt(former_val,  former_sd,  type, dec),
          current = fmt(current_val, current_sd, type, dec))]
# never pack-years are 0 by definition; writing "0.0 ± 0.0" would be misread as an observed value, so label it 0 directly
# The n for the pack-year row differs from other rows (217/82, because some ever smokers lack quantitative pack-years) and must be flagged in place,
# otherwise readers would check 258/101 against the main text's 299 and wrongly conclude that the numbers "do not match"
prow <- grepl("pack", t1$variable, ignore.case = TRUE)
t1[prow & as.numeric(never_val) == 0, never := "0"]
t1[prow, former  := sprintf("%s (n=%d)",  former,  former_n)]
t1[prow, current := sprintf("%s (n=%d)",  current, current_n)]
s3 <- data.table(variable = c("N", t1$variable),
                 never    = c(as.character(t1$never_n[1]),   t1$never),
                 former   = c(as.character(t1$former_n[1]),  t1$former),
                 current  = c(as.character(t1$current_n[1]), t1$current),
                 smd_former_vs_never  = c("", round(t1$smd_former, 3)),
                 smd_current_vs_never = c("", round(t1$smd_current, 3)))
fwrite(s3, file.path(OUT, "TableS3_cohort_characteristics.csv"))
print(s3)

# ---- 4. Panel composition sensitivity (T1) --------------------------------
say("[4/5] Panel sensitivity")
s4 <- rd("fig4b_sens_panels.csv")
s4[, `:=`(r = round(r, 3), P = sig(P, 3))]
fwrite(s4, file.path(OUT, "TableS4_panel_composition_sensitivity.csv"))

# ---- 5. Immune composition vs dose (underlying table for the null result) --
say("[5/5] Immune composition vs dose")
s5 <- rd("immune_dose_summary.csv")
s5[, `:=`(beta = sig(beta, 3), se = sig(se, 3), P = sig(P, 3), FDR = sig(FDR, 3))]
fwrite(s5, file.path(OUT, "TableS5_immune_composition_vs_dose.csv"))

# ---- 6. External cohort GSE39279 (F6b output) ------------------------------
say("[6/6] External cohort GSE39279")
ext_files <- c("ext_gse39279_summary.csv", "ext_gse39279_qc.csv",
               "ext_gse39279_overlap.csv", "ext_gse39279_panel.csv",
               "ext_gse39279_panel_comp.csv", "ext_gse39279_repro_by_effect.csv")
have_ext <- file.exists(file.path(RES, ext_files))
say("      %d / %d available", sum(have_ext), length(ext_files))
if (all(have_ext)) {
  fwrite(rd("ext_gse39279_summary.csv"),
         file.path(OUT, "TableS6a_external_cohort_and_model.csv"))
  fwrite(rd("ext_gse39279_qc.csv"),
         file.path(OUT, "TableS6b_external_qc.csv"))
  fwrite(rd("ext_gse39279_overlap.csv"),
         file.path(OUT, "TableS6c_external_overlap.csv"))

  # Seven CpGs side by side (TCGA vs GSE39279) — only column renaming and merging, no new statistics
  pn_ext  <- rd("ext_gse39279_panel.csv")
  pn_tcga <- rd("ext_tcga_base_panel.csv")
  pn <- merge(pn_tcga[, .(cpg, b_ever_tcga = b_ever, fdr_tcga = FDR,
                          abs_db_tcga = abs_db)],
              pn_ext[, .(cpg, b_ever_ext = b_ever, fdr_ext = FDR,
                         abs_db_ext = abs_db)],
              by = "cpg", all = TRUE)
  pn[, same_sign := sign(b_ever_tcga) == sign(b_ever_ext)]
  # The ratio is meaningful only outside small effects: when |β_TCGA| < 0.005 the ratio is unstable and is set to NA
  pn[, ratio := fifelse(abs(b_ever_tcga) < 0.005, NA_real_,
                        round(b_ever_ext / b_ever_tcga, 3))]
  setnames(pn, c("b_ever_tcga", "fdr_tcga", "abs_db_tcga",
                 "b_ever_ext", "fdr_ext", "abs_db_ext"),
               c("beta_TCGA", "FDR_TCGA", "abs_dbeta_TCGA",
                 "beta_GSE39279", "FDR_GSE39279", "abs_dbeta_GSE39279"))
  fwrite(pn, file.path(OUT, "TableS6d_external_seven_cpg.csv"))

  fwrite(rd("ext_gse39279_panel_comp.csv"),
         file.path(OUT, "TableS6e_external_panel_composition.csv"))
  fwrite(rd("ext_gse39279_repro_by_effect.csv"),
         file.path(OUT, "TableS6f_external_replication_by_effect.csv"))

  say("      7 CpGs with concordant sign %d / %d", sum(pn$same_sign, na.rm = TRUE), nrow(pn))
}

# ---- S7 Blood cohort GSE50660 (cessation reversion + composition attribution) ----------------------------
say("[S7] Blood cohort")
s7_files <- c("f6f_blood_summary.csv", "f6f_blood_composition.csv",
              "f6f_blood_seven_cpg.csv", "f6f_blood_dmp_counts.csv")
have_s7 <- file.exists(file.path(RES, s7_files))
say("      %d / %d available", sum(have_s7), length(s7_files))
if (all(have_s7)) {
  fwrite(rd("f6f_blood_summary.csv"),
         file.path(OUT, "TableS7a_blood_cohort_and_reversion.csv"))
  fwrite(rd("f6f_blood_composition.csv"),
         file.path(OUT, "TableS7b_blood_leukocyte_fractions.csv"))
  fwrite(rd("f6f_blood_dmp_counts.csv"),
         file.path(OUT, "TableS7c_blood_dmp_counts.csv"))

  # Seven CpGs: blood (current vs never, including the ever model) and tumour (TCGA binary) side by side
  pb <- rd("f6f_blood_seven_cpg.csv")
  pb <- pb[, .(cpg, gene,
               db_current_blood = db_current_unadj, FDR_current_blood = FDR_current_unadj,
               db_ever_blood = ever_db, FDR_ever_blood = ever_FDR,
               R_reversion = R,
               retained_pct = coef_retention_pct,
               db_ever_tumour = tcga_db_signed, FDR_tumour = tcga_FDR,
               ratio_blood_current_over_tumour = ratio_blood_current_over_tumour)]
  fwrite(pb, file.path(OUT, "TableS7d_blood_vs_tumour_seven_cpg.csv"))
  say("      Blood 7 CpGs: same sign as tumour %d / %d (3 opposite signs expected, see Fig. S1A); median retention coefficient %.1f%%",
      sum(sign(pb$db_current_blood) == sign(pb$db_ever_tumour), na.rm = TRUE),
      sum(!is.na(pb$db_ever_tumour)), median(pb$retained_pct))
}

# ---- Final checks ----------------------------------------------------------
say("\n=== Self-check ===")
stopifnot(sum(s1d_out$n_models > 0) == nrow(s1d_out))
say("S1d rows %d; S1e total %d (should equal %d)", nrow(s1d_out),
    sum(s1e$n_cpg), nrow(dp))
stopifnot(sum(s1e$n_cpg) == nrow(dp))
say("Sites meeting dual criterion %d (should be 0)", sum(s1d$abs_dbeta >= 0.05 & s1d$n_models_FDR05 > 0))
say("Output directory: %s", OUT)
print(sort(list.files(OUT)))
