# =============================================================================
# File   : lib_pack_year.R
# Purpose: pack-year derivation and unit-consistency validation -- the single implementation used throughout the project.
#                 The single implementation of pack-year derivation used by every
#                 script that touches the primary exposure.
# Sourced by:
#   - S00_config.R (reached indirectly by S02 and all analysis scripts)
#   - S01_inventory_tcga.R (deliberately independent of S00, so it sources this file directly)
# -----------------------------------------------------------------------------
# ★ Why a standalone file instead of putting it in S00 or writing two copies ★
#   S01 is designed as a self-contained script (base R only; it runs under Rscript on any machine),
#   so it cannot source S00_config.R (which would pull in the whole path/logging dependency stack).
#   But this derivation rule must exist once: GDC cigarettes_per_day is recorded
#   in inconsistent units (observed range 0.008-13.15, versus 5-60 cigarettes/day
#   for real smokers), which scales derived pack-years by ~10-fold and fails
#   silently -- 36 recorded pack-years with years=36 and cig=1.97 gives 3.55 from
#   the formula, well inside a plausible range, so no absurdity check catches it.
#   Two copies of the rule would eventually diverge, hence this file.
# =============================================================================

# Derive pack-years and run a unit-consistency check on (cig/20)*years
# Derive pack-years with a unit-consistency check.
#
# Arguments
#   py_direct  recorded pack-years (numeric; NA when missing)
#   cig        cigarettes_per_day component (numeric)
#   yrs        years_smoked component (numeric)
#   case_ids   optional case IDs shown in the trace
#   say        optional printer (silent by default)
#   ratio_lo/hi acceptable median ratio window
#   min_pairs  minimum comparable pairs required for the check
#   force_env  escape-hatch environment variable name for diagnostics
#
# Returns
#   list(py_num, py_src, dry, state, med_ratio, n_pair, ratio, i_rej, py_direct)
#     state ∈ not_needed / unchecked / accepted / rejected / forced
#     py_src ∈ none / direct / derived / derived_unverified / derived_rejected
derive_pack_year <- function(py_direct, cig, yrs, case_ids = NULL, say = NULL,
                             ratio_lo = 0.70, ratio_hi = 1.40, min_pairs = 5L,
                             force_env = "SLC_PY_DERIVE") {
  if (is.null(say)) say <- function(...) invisible(NULL)
  n <- length(py_direct)
  # Derivation is meaningful only when both components are positive; zero or negative values are data errors, not "never smoked"
  dry <- ifelse(!is.na(cig) & !is.na(yrs) & cig > 0 & yrs > 0, (cig / 20) * yrs,
                NA_real_)

  chk_pair <- !is.na(py_direct) & !is.na(dry) & py_direct > 0
  n_pair <- sum(chk_pair)
  ratio <- if (n_pair > 0L) dry[chk_pair] / py_direct[chk_pair] else numeric(0)

  med_ratio <- NA_real_
  state <- "not_needed"
  if (any(!is.na(dry))) {
    state <- "unchecked"
    if (n_pair >= min_pairs) {
      med_ratio <- stats::median(ratio, na.rm = TRUE)
      state <- if (is.finite(med_ratio) && med_ratio >= ratio_lo &&
                   med_ratio <= ratio_hi) "accepted" else "rejected"
    }
  }
  # Temporary escape hatch: force derivation for diagnostics only; never set in a production run.
  # Escape hatch for diagnostics only; never set it in a production run.
  if (state == "rejected" && identical(Sys.getenv(force_env), "force")) {
    say("  !! ", force_env, "=force: unit check bypassed, derivation forced (diagnostics only)")
    say("     sanity check bypassed on purpose; diagnostics only")
    state <- "forced"
  }

  ok <- state %in% c("accepted", "unchecked", "forced")
  py_derived <- if (ok) dry else rep(NA_real_, n)

  py_num <- ifelse(!is.na(py_direct), py_direct, py_derived)
  py_src <- rep("none", n)
  if (any(!is.na(py_derived))) {
    py_src[!is.na(py_derived)] <-
      if (state == "unchecked") "derived_unverified" else "derived"
  }
  py_src[!is.na(py_direct)] <- "direct"
  # Tag rejected derivation candidates separately so table E can explain why these subjects have no pack-year.
  # Rejected candidates get their own tag so table E explains the missing values.
  i_rej <- is.na(py_direct) & !is.na(dry) & !ok
  py_src[i_rej] <- "derived_rejected"

  # The full decision trace must be printed: it directly determines which column
  # is taken as the primary exposure; hiding it in the code makes the result unauditable.
  # exposure column, so hiding it makes the result unauditable.
  say("")
  say("--- pack-year derivation sanity check ---")
  say("  Comparable cases (recorded value and both components available) = ", n_pair, " cases")
  if (n_pair > 0L) {
    q <- as.numeric(stats::quantile(ratio, c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE))
    say(sprintf("  Ratio derived/direct: median %.3f  IQR %.3f–%.3f  range %.3f–%.3f",
                q[3], q[2], q[4], q[1], q[5]))
    say(sprintf("  Criterion: median ratio must lie in %.2f–%.2f", ratio_lo, ratio_hi))
    for (j in utils::head(which(chk_pair), 3L)) {
      id <- if (is.null(case_ids)) paste0("#", j) else as.character(case_ids[j])
      say(sprintf("    Case %s: recorded %.1f | derived %.2f (cig %.2f × %.0f years) | ratio %.3f",
                  id, py_direct[j], dry[j], cig[j], yrs[j], dry[j] / py_direct[j]))
    }
  }
  if (state == "accepted") {
    say("  Conclusion: units are consistent, derivation allowed")
  } else if (state == "rejected") {
    say(sprintf("  !! Conclusion: units do not reconcile (median ratio %.3f, too far from 1); derivation disabled", med_ratio))
    say("  !! DERIVATION DISABLED: units do not reconcile; primary exposure uses")
    say("     recorded values only. ", sum(i_rej),
        " cases could have been derived; now treated as missing.")
    say("     To force-enable (diagnostics only), set environment variable ", force_env, "=force")
  } else if (state == "unchecked") {
    say("  ?? Fewer than ", min_pairs, " comparable cases; units cannot be verified; derivation retained for now,",
        "with source label derived_unverified")
    say("  ?? Manually spot-check 10 cases, comparing (cig/20)×years with recorded pack-year")
    say("     Too few pairs to verify units; derivation kept but flagged.")
  } else if (state == "forced") {
    say("  Conclusion: unit check forcibly bypassed and derivation enabled (results must not be published)")
  } else {
    say("  No cigarettes_per_day / years_smoked components in the data; nothing to derive")
    say("  No cig/day or years-smoked components present; nothing to derive.")
  }

  list(py_num = py_num, py_src = py_src, dry = dry, state = state,
       med_ratio = med_ratio, n_pair = n_pair, ratio = ratio,
       i_rej = i_rej, py_direct = py_direct)
}
