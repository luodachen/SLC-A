# =============================================================================
# Script : S04e_subset_correlations.R
# Purpose: Persist the subset correlations quoted in Methods (purity paragraph)
#          and in Limitations, so that the comparison between the 81
#          purity-annotated tumours and the whole tumour cohort is a code output
#          rather than a number computed once by hand.
#
# Why a separate, light script
#   S04d already writes 03_results/panel_purity_samples.csv, which carries the
#   panel score, pack-years and the covariates of every tumour and adjacent
#   sample. The subset questions asked here need nothing else, so they are
#   answered from that table: no methylation matrix is read, and the estimates
#   cannot drift from the ones in panel_purity_sensitivity.csv.
#
# Questions
#   (1) whole tumour cohort            : score ~ pack_year + age + sex + cohort
#   (2) LUAD stratum only              : same model, cohort dropped (constant)
#   (3) the 81 tumours with ABSOLUTE   : same model, before and after purity
#       purity (all of them LUAD)
#
#   (1) and (2) test whether the higher tumour correlation among the 81
#   purity-annotated tumours (r = 0.26) is a property of the subset or of the
#   LUAD stratum; it is the subset.
#
# Inputs
#   03_results/panel_purity_samples.csv
#
# Outputs
#   03_results/panel_subset_correlations.csv
#   06_logs/S04e_subset_correlations.log
#
# Run (from 02_scripts):
#   Rscript S04e_subset_correlations.R
# =============================================================================

suppressWarnings(suppressMessages({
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
  if (!nzchar(.cf)) stop("cannot locate S00_config.R")
  source(.cf)
}))

t_start <- Sys.time()
log_rule("S04e subset correlations of the seven-CpG panel")
sayf <- function(fmt, ...) log_msg(sprintf(fmt, ...))

## Identical to fit_term() in S04d: partial correlation on the correlation
## scale, with covariates that are constant inside a subset dropped and logged.
fit_term <- function(y, d, rhs, term = "pack_year") {
  vars <- attr(stats::terms(stats::as.formula(paste("~", rhs))), "term.labels")
  keep <- vapply(vars, function(v) {
    if (!v %in% names(d)) return(FALSE)
    x <- d[[v]]
    if (is.numeric(x)) return(stats::sd(x, na.rm = TRUE) > 0)
    nlevels(droplevels(factor(x))) > 1
  }, logical(1))
  if (any(!keep)) sayf("    (dropped constant covariate(s): %s)",
                       paste(vars[!keep], collapse = ", "))
  rhs2 <- paste(vars[keep], collapse = " + ")
  if (!term %in% vars[keep]) stop("term ", term, " is constant in this subset")
  X <- stats::model.matrix(stats::as.formula(paste("~", rhs2)), data = d)
  if (qr(X)$rank < ncol(X)) stop("rank-deficient design: ", rhs2)
  fit <- stats::lm.fit(X, y)
  dfr <- nrow(X) - fit$rank
  XtXinv <- solve(crossprod(X))
  j <- match(term, colnames(X))
  b <- fit$coefficients[j]
  se <- sqrt(XtXinv[j, j] * sum(fit$residuals^2) / dfr)
  tst <- b / se
  list(beta = unname(b), se = unname(se), df = dfr, rhs = rhs2,
       P = unname(2 * stats::pt(-abs(tst), df = dfr)),
       r = unname(sign(tst) * sqrt(tst^2 / (tst^2 + dfr))))
}

## ---------------------------------------------------------------------------
log_rule("1. inputs")
sp <- file.path(RES_DIR, "panel_purity_samples.csv")
if (!file.exists(sp)) stop("run S04d first: ", sp)
x <- utils::read.csv(sp, stringsAsFactors = FALSE)
tum <- x[x$tissue == "tumour", , drop = FALSE]
sayf("  tumours: %d ; with ABSOLUTE purity: %d", nrow(tum),
     sum(!is.na(tum$purity_absolute)))
stopifnot(nrow(tum) == 605L)

## ---------------------------------------------------------------------------
log_rule("2. models")

fit_all <- fit_term(tum$score, tum, "pack_year + age + sex + cohort")
sayf("  (1) all tumours  n = %d ; r = %+.3f ; P = %.4f", nrow(tum), fit_all$r, fit_all$P)

lu <- tum[tum$cohort == "LUAD", , drop = FALSE]
fit_lu <- fit_term(lu$score, lu, "pack_year + age + sex + cohort")
sayf("  (2) LUAD only     n = %d ; r = %+.3f ; P = %.4f", nrow(lu), fit_lu$r, fit_lu$P)

pu <- tum[!is.na(tum$purity_absolute), , drop = FALSE]
fit_pu <- fit_term(pu$score, pu, "pack_year + age + sex + cohort")
fit_pu_p <- fit_term(pu$score, pu, "pack_year + age + sex + cohort + purity_absolute")
sayf("  (3) 81 with purity n = %d ; r = %+.3f (P = %.4f) ; + purity r = %+.3f (P = %.4f)",
     nrow(pu), fit_pu$r, fit_pu$P, fit_pu_p$r, fit_pu_p$P)

## The whole-cohort estimate is the reference the subset is judged against.
stopifnot(abs(fit_all$r - 0.0685945722382875) < 1e-6)
stopifnot(abs(fit_pu$r - 0.259286131162262) < 1e-6)

## ---------------------------------------------------------------------------
log_rule("3. output")
out <- data.frame(
  item = c("tumour_all_n", "tumour_all_r", "tumour_all_P",
           "tumour_luad_n", "tumour_luad_r", "tumour_luad_P",
           "tumour_purity_n", "tumour_purity_r_unadj", "tumour_purity_r_with_purity"),
  value = c(nrow(tum), fit_all$r, fit_all$P,
            nrow(lu), fit_lu$r, fit_lu$P,
            nrow(pu), fit_pu$r, fit_pu_p$r),
  stringsAsFactors = FALSE
)
utils::write.csv(out, file.path(RES_DIR, "panel_subset_correlations.csv"), row.names = FALSE)
sayf("  wrote panel_subset_correlations.csv")
sayf("  elapsed %.1f s", as.numeric(difftime(Sys.time(), t_start, units = "secs")))
log_msg("done")
