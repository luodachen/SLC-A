# =============================================================================
# Script : S00_config.R
# Purpose: project-level config, path resolution, dependency probing and shared
#          helper functions.
# Sourced by: S04_dose_model.R, S05_threshold.R, S06_reversibility.R
# Run    : not run standalone; source()d by upstream scripts
# -----------------------------------------------------------------------------
# Design principles:
#   1) Depends only on base R + stats + grDevices + graphics, so the pipeline runs
#      on a bare R installation.
#   2) Optional CRAN/Bioconductor packages (segmented, WGCNA, diptest, pROC, rms)
#      are used when available and degrade gracefully otherwise; the chosen path
#      is always logged, for the Methods section.
# =============================================================================

options(stringsAsFactors = FALSE, warn = 1)

# -----------------------------------------------------------------------------
# 1. Path resolution
# -----------------------------------------------------------------------------
# ★ Why this is written so verbosely ★
#   The project directory names contain Chinese characters. When Rscript is launched from Git Bash, the shell passes LC_ALL=C.UTF-8,
#   which Windows R does not recognize; it falls back to the C locale, so the --file= entry in commandArgs()
#   is garbled and normalizePath() fails with "unable to translate ... to UTF-8".
#   Path resolution must therefore have layered fallbacks and cannot rely on --file alone.
#   The directory names contain Chinese. When launched from Git Bash, R falls back
#   to the C locale and the --file= path becomes untranslatable. Resolution must
#   therefore degrade gracefully instead of relying on --file alone.
#
# Resolution order:
#   SLC_A_ROOT environment variable -> inferred from --file= -> walk upwards from the working directory to find 02_scripts/
.slc_try_normalize <- function(p) {
  tryCatch(normalizePath(p, winslash = "/", mustWork = FALSE),
           error = function(e) "", warning = function(w) "")
}
#   Passing a garbled path to file.exists()/basename() throws ("file name conversion problem");
#   all filesystem calls are wrapped.
.slc_safe <- function(expr, default) tryCatch(expr, error = function(e) default)
.slc_exists <- function(p) isTRUE(.slc_safe(file.exists(p), FALSE))
.slc_base <- function(p) .slc_safe(basename(p), "")

.slc_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) {
    d <- .slc_try_normalize(dirname(sub("^--file=", "", f[1])))
    if (nzchar(d) && identical(.slc_base(d), "02_scripts")) return(d)
  }
  ""                                   # let the caller fall back
}

# Walk upwards from start until a directory containing 02_scripts/ is found: that is the project root
# Walk upwards until a directory containing 02_scripts/ is found.
slc_find_root <- function(start = getwd(), depth = 5) {
  d <- .slc_try_normalize(start)
  if (!nzchar(d)) d <- getwd()
  for (i in seq_len(depth)) {
    if (.slc_exists(file.path(d, "02_scripts", "S00_config.R"))) return(d)
    nd <- .slc_safe(dirname(d), "")
    if (!nzchar(nd) || identical(nd, d)) break
    d <- nd
  }
  ""
}

PROJ_ROOT <- Sys.getenv("SLC_A_ROOT", unset = "")
if (!nzchar(PROJ_ROOT)) {
  sd <- .slc_script_dir()
  if (nzchar(sd)) {
    PROJ_ROOT <- dirname(sd)
  } else {
    PROJ_ROOT <- slc_find_root(getwd())
  }
}
if (!nzchar(PROJ_ROOT)) {
  stop("Unable to locate the project root. Set SLC_A_ROOT or run from the 02_scripts/ directory.\n",
       "Cannot locate the project root. Set SLC_A_ROOT or run from 02_scripts/.",
       call. = FALSE)
}
PROJ_ROOT <- .slc_try_normalize(PROJ_ROOT)
if (!nzchar(PROJ_ROOT)) PROJ_ROOT <- Sys.getenv("SLC_A_ROOT")

# ★ locale sanity check ★
#   When Rscript is called directly from Git Bash, the shell passes LC_ALL=C.UTF-8, which Windows R
#   rejects and falls back to the C locale; R then cannot convert UTF-8 Chinese paths to the native
#   encoding, so readRDS()/file.exists() throw opaque errors such as "unable to translate ... to native encoding".
#   Rather than leave the user staring at a gzfile error, fail fast here with an actionable fix.
# Under the C locale Windows R cannot map UTF-8 paths to the native codepage, so
# every file operation on a Chinese path fails with an opaque message. Fail fast
# with an actionable one instead.
.slc_path_nonascii <- isTRUE(tryCatch(
  grepl("[^\x01-\x7F]", PROJ_ROOT, useBytes = TRUE), error = function(e) FALSE))
if (.slc_path_nonascii && !isTRUE(l10n_info()[["UTF-8"]])) {
  stop(paste0(
    "\n",
    "===============================================================\n",
    "The current R session locale cannot handle non-ASCII paths\n",
    "  LC_CTYPE = ", Sys.getlocale("LC_CTYPE"), "\n",
    "  Project path = ", PROJ_ROOT, "\n",
    "---------------------------------------------------------------\n",
    "Solutions (pick one):\n",
    "  1) Git Bash : bash run_smoke_test.sh\n",
    "  2) cmd.exe  : run_smoke_test.cmd\n",
    "  3) RStudio  : simply source/run it (RStudio uses the system locale)\n",
    "  4) Manual   : env -u LC_ALL -u LC_CTYPE -u LANG Rscript <script>\n",
    "Cause: Git Bash exports LC_ALL=C.UTF-8, which Windows R rejects; it falls back\n",
    "       to the C locale, where Chinese paths are unreadable and unwritable.\n",
    "Cause: Git Bash exports LC_ALL=C.UTF-8, which Windows R rejects; it falls back\n",
    "       to the C locale, where Chinese paths are unreadable and unwritable.\n",
    "===============================================================\n"), call. = FALSE)
}

DATA_DIR <- file.path(PROJ_ROOT, "01_data", "processed")
EXT_DIR  <- file.path(PROJ_ROOT, "01_data", "external")
RES_DIR  <- file.path(PROJ_ROOT, "03_results")
FIG_DIR  <- file.path(PROJ_ROOT, "04_figures")
LOG_DIR  <- file.path(PROJ_ROOT, "06_logs")

for (d in c(DATA_DIR, EXT_DIR, RES_DIR, FIG_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# -----------------------------------------------------------------------------
# 2. Run mode and global parameters
# -----------------------------------------------------------------------------
# Synthetic-data smoke-test switch
SMOKE_TEST <- identical(Sys.getenv("SLC_SMOKE", unset = "0"), "1")

SEED            <- 20261120     # single random seed used project-wide
FDR_CUT         <- 0.05         # BH-FDR threshold
EFFECT_SCREEN   <- 0.05         # Δβ screening threshold (beta scale)
EFFECT_REPORT   <- 0.10         # Δβ reporting threshold
NONLIN_FDR_MIN  <- 100          # gate for H1: minimum number of nonlinear CpGs

# RCS knot quantiles
# Based on Step 3 of the analysis workflow: 5 knots => 4 basis columns => df = 3 for the nonlinearity test
RCS_KNOTS_Q <- c(0.05, 0.275, 0.50, 0.725, 0.95)

# Breakpoint settings
TOP_N_NONLIN  <- 200            # Step 4: take the top N nonlinear CpGs
DEDUP_R       <- 0.90           # de-duplication correlation cutoff
BP_PSI_INIT   <- c(20, 40)      # initial psi values for segmented
BP_BOOT_B     <- 1000           # number of bootstrap replicates
BP_CI_WIDTH   <- 15             # gate: CI width in pack-years
BP_SAME_SIDE  <- 0.70           # gate: same-direction fraction

# Reversibility thresholds
RF_REV_MAIN   <- 0.30           # primary analysis: residual fraction < 0.30 => Reversible
RF_LOCK_MAIN  <- 0.70           # primary analysis: residual fraction > 0.70 => Locked
RF_SENS       <- list(c(0.25, 0.75), c(0.40, 0.60))   # two threshold sets for the sensitivity analysis
MIN_DEN       <- 0.05           # lower bound on |μ_current − μ_never|; below this R is unstable
USE_MVALUES   <- TRUE           # model on M-values (recommended)
SAVE_PDF      <- TRUE           # also write pdf (for submission)

# Incremental value (Step 7; used by S08)
INC_HORIZON   <- 36             # primary endpoint: 3-year OS (months)
INC_HORIZON_S <- 60             # sensitivity analysis: 5-year OS
INC_R_MAX     <- 0.80           # collinearity gate: stop if any r > 0.80
INC_AUC_MIN   <- 0.02           # ΔAUC decision gate (H3)
HANDOFF_R_MAX <- 0.80           # S06->S07 hand-off QC: maximum allowed correlation between score and pack-years
                                # Hand-off QC: max cor(score, pack-years) allowed
# Single-cell anchoring (Step 8; used by S09)
ANCHOR_FDR    <- 0.05           # FDR threshold for cell-type enrichment
ANCHOR_EPI_MIN <- 0.60          # gate: lower bound on epithelial-dominance fraction for Locked genes
ANCHOR_PERM_B <- if (SMOKE_TEST) 500L else 2000L   # number of stratified permutations
ANCHOR_MIN_EXPR <- 2.0          # lower "detectable" bound for a gene (log2 scale)

INC_BOOT_B    <- if (SMOKE_TEST) 300L else 1000L   # number of bootstrap replicates
INC_POWER_N   <- c(250L, 500L, 1000L, 2000L)       # sample-size grid for the power curve
INC_POWER_B   <- if (SMOKE_TEST) 100L else 300L    # simulations per sample size

# Two kinds of persistence (new in the B pattern; used by S10)
#
# The criterion uses a "decay ratio" rather than an absolute slope: DR = b_hi / b_lo
#   b_lo = dose slope below the breakpoint; b_hi = dose slope above the breakpoint
#   small DR => the high-dose segment has already flattened => saturation
#   large DR => the dose effect still advances at high doses => locking
# A ratio is used rather than an absolute value because per-CpG effect scales differ by an order
# of magnitude; an absolute cutoff would label every weak CpG "saturated" (the observed 90th percentile of dM_per_py is only 0.0026).
# Ratio (not absolute slope) because per-CpG effect scales differ by an order
# of magnitude; an absolute cut-off would label every weak CpG "saturated".
SUBTYPE_ENABLE   <- TRUE
SUBTYPE_DR_CUT   <- 0.50      # primary analysis: DR <= 0.50 => Saturation; > 0.50 => Locking
SUBTYPE_DR_SENS  <- c(0.40, 0.60)   # two threshold sets for the sensitivity analysis
SUBTYPE_DR_MIN_B <- 0.005     # lower bound on |b_lo| (M-values per pack-year); below this the ratio is unstable => Uncertain
SUBTYPE_P_HI     <- 0.05      # Wald P threshold for b_hi; DR met but P not met => Uncertain
SUBTYPE_MIN_N    <- 30L       # warn if either class has fewer than this many CpGs (no conclusion drawn)
SUBTYPE_FIG_N    <- 3L        # number of representative CpGs plotted per class

# -----------------------------------------------------------------------------
# 2c. CellDMC (Step 9 / S11) / cell-type-specific DMC settings
# -----------------------------------------------------------------------------
# Covariates: do NOT reuse COVARS. COVARS contains the six cp_* cell fractions, while the CellDMC design
# matrix already includes nine fractions; the two sets are highly collinear and would absorb the cell-type-specific effects.
# Covariates: do NOT reuse COVARS here. It contains the six cp_* fractions, which
# are collinear with the fraction matrix CellDMC already conditions on.
CELDMC_COVARS    <- c("age", "sex", "stage", "histology")
CELDMC_PCUT      <- 0.05      # adjP threshold for calling a single CpG a DMC
CELDMC_FDR       <- 0.05      # FDR threshold for the enrichment test
CELDMC_OR_NULL   <- 1.50      # upper OR bound for the negative control (Saturation): above this, "localization expected"
CELDMC_VALID_N   <- 3000L     # number of CpGs for EpiDISH cross-validation (row-wise lm is slow on Windows)
CELDMC_VALID_R   <- 0.995     # acceptable agreement between the two methods (Pearson)
CELDMC_MIN_SD    <- 0.01      # drop low-variance CpGs outright (real analyses must also remove sex chromosomes)
CELDMC_MAX_MISS  <- 0.05      # upper bound on missingness

# -----------------------------------------------------------------------------
# 3. Covariate set (consistent with §2.3 of the project protocol)
# -----------------------------------------------------------------------------
COVARS <- c("age", "sex", "stage", "histology", "purity",
            "cp_basal", "cp_ciliated", "cp_fibro", "cp_endo",
            "cp_immune", "cp_neutro")

# -----------------------------------------------------------------------------
# 4. Logging
# -----------------------------------------------------------------------------
LOG_FILE <- file.path(LOG_DIR, sprintf("%s_%s.log",
                                       if (SMOKE_TEST) "SMOKE" else "MAIN",
                                       format(Sys.time(), "%Y%m%d")))

log_msg <- function(...) {
  msg <- paste0(..., collapse = "")
  line <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), msg)
  cat(line, "\n", sep = "")
  cat(line, "\n", file = LOG_FILE, append = TRUE, sep = "")
  invisible(NULL)
}

log_rule <- function(txt = "") {
  log_msg(strrep("-", 62))
  if (nzchar(txt)) log_msg(txt)
}

# -----------------------------------------------------------------------------
# 5. Dependency probing
# -----------------------------------------------------------------------------
have <- function(pkg) {
  suppressWarnings(requireNamespace(pkg, quietly = TRUE))
}

# Record which implementation path was actually used (to be stated in Methods)
DEP_STATUS <- list(
  segmented  = have("segmented"),    # breakpoint models (including the Davies test)
  WGCNA      = have("WGCNA"),        # module detection (alternative described in S06)
  diptest    = have("diptest"),      # Hartigan dip test
  survival   = have("survival"),     # Cox / C-index for Step 7 (ships with R)
  pROC       = have("pROC"),         # use ci.auc for cross-checking if available, otherwise implement locally
  rms        = have("rms")           # use rms::validate for bootstrap calibration if available
)

log_rule("R environment")
log_msg("R version      : ", R.version.string)
log_msg("PROJ_ROOT      : ", PROJ_ROOT)
log_msg("SMOKE_TEST     : ", SMOKE_TEST)
for (k in names(DEP_STATUS)) {
  log_msg(sprintf("  pkg %-11s: %s", k,
                  if (isTRUE(DEP_STATUS[[k]])) "available" else "MISSING -> fallback"))
}

# -----------------------------------------------------------------------------
# 6. Shared helpers
# -----------------------------------------------------------------------------

# --- 6.1 beta <-> M value conversion -----------------------------------------
# M = log2(beta/(1-beta)); beta values must be clipped before the logit to avoid +-Inf
# M = log2(beta/(1-beta)); clipping is mandatory to avoid +-Inf.
EPS_BETA <- 1e-6
beta2m <- function(b) {
  b <- pmin(pmax(b, EPS_BETA), 1 - EPS_BETA)
  log2(b / (1 - b))
}
m2beta <- function(m) 1 / (1 + 2^(-m))

# --- 6.2 Harrell restricted cubic spline basis ----------------------------------
# Spans the same function space as rms::rcs(x, knots) (numerically different without knot scaling, but equivalent up to linear combination)
# Spans the same space as rms::rcs(); coefficients differ but fitted values match.
#
# ★ Formula details ★
#   k knots produce k-1 columns: column 1 is x itself, and the remaining k-2 are spline terms; the i-th
#   spline term corresponds to knot t_i, i = 1..k-2. Normalization uses the two "reference" knots t_{k-1} and t_k.
#   If the loop is written with i = k-1, the last column is identically zero (t_i coincides with t_{k-1},
#   so the three terms cancel), the design matrix becomes rank-deficient, qr.coef() returns NA, and all downstream predictions become NaN.
#   A k-knot RCS yields k-1 columns: x plus k-2 spline terms indexed i = 1..k-2.
#   Looping to k-1 makes the last column identically zero (t_i coincides with
#   t_{k-1}), giving a rank-deficient design and NA coefficients.
rcs_basis <- function(x, knots) {
  k <- length(knots)
  stopifnot(k >= 3)
  tk <- knots[k]; t1 <- knots[1]; tkm1 <- knots[k - 1]
  p3 <- function(u) ifelse(u > 0, u^3, 0)
  B <- matrix(NA_real_, nrow = length(x), ncol = k - 1)
  B[, 1] <- x                                   # linear term
  for (i in seq_len(k - 2)) {                   # k-2 spline terms in total
    ti <- knots[i]
    B[, i + 1] <- (p3(x - ti)
                   - p3(x - tkm1) * (tk - ti) / (tk - tkm1)
                   + p3(x - tk) * (tkm1 - ti) / (tk - tkm1)) / (tk - t1)^2
  }
  unname(B)
}

# --- 6.3 Vectorised least squares: residual sum of squares for all CpGs at once ------
# Vectorised least squares: residual sum of squares for ALL CpGs at once.
# Principle: RSS = ||Y - Q Q' Y||^2, where Q is an orthonormal basis of the design matrix
# Using the QR orthonormal basis avoids looping over CpGs (100x faster than lm()).
qr_prep <- function(X) {
  q <- qr(X)
  Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  list(Q = Q, rank = q$rank, n = nrow(X))
}

qr_rss <- function(pr, Y) {
  colSums((Y - pr$Q %*% crossprod(pr$Q, Y))^2)
}

# --- 6.4 Row-wise variance ----------------------------------------------------------
# ★ Must divide by n-1 (sample variance), not n ★
#   The SE of a t-test uses the sample variance; using the population variance (divide by n) makes p-values systematically too small,
#   enough to push a batch of borderline results across the FDR line in a scan of 450,000 CpGs. The first version was wrong;
#   it was caught by cross-checking against t.test() in S00_selftest.R.
#   Must divide by n-1. Using n makes every t-test slightly anti-conservative —
#   enough to push borderline CpGs across the FDR threshold at genome-wide scale.
row_var <- function(A) {
  nn <- ncol(A)
  if (nn < 2) return(rep(NA_real_, nrow(A)))
  m <- rowMeans(A)
  rowMeans((A - m)^2) * nn / (nn - 1)
}

# --- 6.5 Vectorised Welch two-sample t-test -----------------------------------------
# ★ Input orientation must be "features × samples" (CpGs in rows, samples in columns) ★
#   If "samples × features" is passed by mistake, R only issues a recycling warning and returns meaningless results.
#   Inputs MUST be features x samples (CpGs in rows). Passing a transposed
#   matrix yields only a recycling warning and silently wrong numbers.
welch_t <- function(A, B) {
  stopifnot(is.matrix(A), is.matrix(B), nrow(A) == nrow(B))
  nA <- ncol(A); nB <- ncol(B)
  mA <- rowMeans(A); mB <- rowMeans(B)
  vA <- row_var(A); vB <- row_var(B)
  se <- sqrt(vA / nA + vB / nB)
  se[se <= 0] <- NA_real_
  tst <- (mA - mB) / se
  dfree <- (vA / nA + vB / nB)^2 /
    ((vA / nA)^2 / (nA - 1) + (vB / nB)^2 / (nB - 1))
  pval <- 2 * stats::pt(-abs(tst), df = dfree)
  list(diff = mA - mB, t = tst, p = pval, df = dfree)
}

# --- 6.6 Chunked loop ---------------------------------------------------------------
#   Modeling the full 450K-CpG matrix at once exhausts memory, so the loop is chunked by CpG
# Chunking keeps peak memory bounded for the full 450K probe matrix.
chunk_idx <- function(n, size) {
  if (size >= n) return(list(seq_len(n)))
  unname(split(seq_len(n), ceiling(seq_len(n) / size)))
}

CHUNK_SIZE <- if (SMOKE_TEST) 5000L else 20000L

# --- 6.7 Figures: save png (300 dpi) + pdf ------------------------------------------
# Unified typography and margins. A 6-inch-wide, 300-dpi figure is about 17 cm wide when inserted 1:1 in Word;
# titles longer than ~55 characters get clipped, hence the short main titles below.
# Unified typography. At 6 in / 300 dpi a title longer than ~55 characters gets
# clipped, which is why every figure below uses a short main title.
FIG_W <- 6; FIG_H <- 4.2
save_fig <- function(name, plot_fun, w = FIG_W, h = FIG_H) {
  draw <- function() {
    op <- par(mar = c(4.4, 4.5, 2.6, 1.3), mgp = c(2.5, 0.7, 0),
              cex.main = 0.95, cex.lab = 0.92, cex.axis = 0.85)
    on.exit(par(op), add = TRUE)
    plot_fun()
  }
  grDevices::png(file.path(FIG_DIR, paste0(name, ".png")),
                 width = w * 300, height = h * 300, res = 300)
  try(draw(), silent = FALSE); grDevices::dev.off()

  if (SAVE_PDF) {
    grDevices::pdf(file.path(FIG_DIR, paste0(name, ".pdf")),
                   width = w, height = h, useDingbats = FALSE)
    try(draw(), silent = FALSE); grDevices::dev.off()
  }
  log_msg("  figure saved: ", name, " (.png", if (SAVE_PDF) " + .pdf" else "", ")")
  invisible(NULL)
}

# --- 6.8 Dump sessionInfo -------------------------------------------------------------
dump_session <- function(tag) {
  f <- file.path(LOG_DIR, sprintf("%s_sessionInfo.txt", tag))
  utils::capture.output(utils::sessionInfo(), file = f)
  log_msg("  sessionInfo -> ", basename(f))
  invisible(NULL)
}

# --- 6.9 Covariate design matrix with collinearity guard -------------------------------
# ★ This is the most subtle trap in methylation analysis ★
#   The six cell-type proportions sum to 1 and are perfectly collinear with the intercept, so the design matrix is rank-deficient; qr.coef()
#   then returns NA for the aliased columns, turning predictions into NaN. This function detects the rank with pivoted QR,
#   drops the redundant columns automatically and logs the action, so downstream coefficient extraction is always safe.
# The 6 cell-type proportions sum to 1 and are perfectly collinear with the
# intercept. A rank-deficient design makes qr.coef() return NA for the aliased
# column, silently turning every prediction into NaN. This helper detects the
# rank via pivoted QR and drops the redundant columns explicitly.
build_covariates <- function(df, vars = COVARS, tag = "") {
  X <- stats::model.matrix(~ ., data = df[, vars, drop = FALSE])
  q <- qr(X)
  if (q$rank < ncol(X)) {
    keep <- q$pivot[seq_len(q$rank)]
    dropped <- setdiff(seq_len(ncol(X)), keep)
    log_msg(sprintf("!! Collinear covariates (%s): rank %d < %d columns; dropped automatically / collinear covariates dropped: %s",
                    if (nzchar(tag)) tag else "build_covariates",
                    q$rank, ncol(X), paste(colnames(X)[dropped], collapse = ", ")))
    X <- X[, keep, drop = FALSE]
  }
  X
}

# --- 6.9b Usable covariate gate --------------------------------------------------------
# ★ Why not simply complete.cases(clin[, COVARS])? ★
#   COVARS contains names fixed by the protocol. In real data some columns cannot be produced at all (e.g. airway basal
#   or ciliated cell fractions require a lung-specific reference matrix, while available references cover only Epi/Fib/IC),
#   so the whole column is NA. Plain complete.cases does not report a "missing column"; it drops ALL samples
#   as missing, leaving n = 0 and looking like "bad data", when the real problem is an unmeasured covariate.
#   Here columns are dropped explicitly by missingness rate and logged, distinguishing "too few samples" from "variable not measured".
# Missing covariate columns must be dropped explicitly. complete.cases() on an
# all-NA column silently removes every sample instead of reporting a missing
# variable, which looks like "bad data" but is really "unmeasured covariate".
COVARS_MAX_NA <- 0.20     # per-column missingness cap

covars_usable <- function(df, vars = COVARS, max_na = COVARS_MAX_NA, tag = "") {
  tag2 <- if (nzchar(tag)) tag else "covars"
  miss <- setdiff(vars, names(df))
  if (length(miss)) {
    log_msg(sprintf("!! Covariate column(s) missing (%s): %s", tag2, paste(miss, collapse = ", ")))
  }
  keep <- intersect(vars, names(df))
  if (!length(keep)) {
    log_msg("!! No usable covariate; model degenerates to intercept only / no covariate available")
    return(character(0))
  }
  na_rate <- vapply(keep, function(v) mean(is.na(df[[v]])), numeric(1))
  # Factor/character columns also need at least two levels, otherwise model.matrix produces a zero-column dummy set
  lvl_ok <- vapply(keep, function(v) {
    if (is.factor(df[[v]]) || is.character(df[[v]])) {
      length(unique(stats::na.omit(df[[v]]))) >= 2L
    } else TRUE
  }, logical(1))
  drop <- keep[na_rate > max_na | !lvl_ok]
  keep <- setdiff(keep, drop)
  if (length(drop)) {
    why <- vapply(drop, function(v) {
      bits <- c(if (na_rate[[v]] > max_na) sprintf("missing %.0f%%", 100 * na_rate[[v]]),
                if (!lvl_ok[[v]]) "single level")
      paste(bits, collapse = "/")
    }, character(1))
    log_msg(sprintf("!! Covariates dropped (%s): %s", tag2,
                    paste(sprintf("%s(%s)", drop, why), collapse = ", ")))
  }
  log_msg(sprintf("  Covariates actually used (%s): %s", tag2,
                  if (length(keep)) paste(keep, collapse = ", ") else "none"))
  keep
}

# --- 6.10 Safe input loading -----------------------------------------------------------
read_input <- function(beta_file, clin_file) {
  if (!file.exists(beta_file)) stop("Beta matrix not found: ", beta_file)
  if (!file.exists(clin_file)) stop("Clinical table not found: ", clin_file)
  beta <- readRDS(beta_file)
  clin <- readRDS(clin_file)
  if (!is.matrix(beta)) beta <- as.matrix(beta)
  if (is.data.frame(clin)) clin <- as.data.frame(clin)
  # Sample alignment: beta colnames are authoritative
  if (!all(colnames(beta) %in% clin$sample_id)) {
    stop("Clinical table is missing samples present in the beta matrix")
  }
  clin <- clin[match(colnames(beta), clin$sample_id), , drop = FALSE]
  rownames(clin) <- clin$sample_id
  list(beta = beta, clin = clin)
}

# --- 6.10b Pack-year derivation and unit-consistency check -----------------------------
# ★ Why this must have only one implementation ★
#   pack-years = (cigarettes/day / 20) x years holds only if cig/day is truly in "cigarettes/day".
#   GDC's cigarettes_per_day has an observed range of 0.008-13.15, while real smokers are at
#   5-60 cigarettes/day, so the unit is broken; applying the formula gives values ~10x too small, silently.
#   One case with 36 recorded pack-years, years=36 and cig=1.97 gave 3.55 from the formula, well inside a plausible range,
#   so no absurdity check could catch it.
#   This rule once came close to diverging because it was written twice; it was therefore extracted into lib_pack_year.R,
#   shared by S01 (standalone script) and S02/S00 (full pipeline).
#   The implementation lives in lib_pack_year.R so the standalone S01 and the
#   full pipeline share one copy instead of drifting apart.
# Kept in one place on purpose: the same rule implemented twice had already
# started to diverge. GDC's cig/day is off by ~10x and fails silently.
#
# Validation: compute ratio = derived/recorded using only cases with both the recorded value and both components available.
#   · median ratio in [ratio_lo, ratio_hi] -> units consistent, derivation allowed
#   · otherwise                             -> derivation disabled, all set to NA, recorded values used only
#   · comparable pairs < min_pairs          -> cannot decide; derivation retained but labeled derived_unverified
# Never rescale derived values with the ratio: that would fit an externally unvalidatable constant to the primary exposure.
# Load the implementation
# Use source() rather than copying: two copies inevitably diverge, and this rule fails silently when wrong.
.lib_py <- file.path(PROJ_ROOT, "02_scripts", "lib_pack_year.R")
if (!file.exists(.lib_py)) .lib_py <- file.path(getwd(), "02_scripts", "lib_pack_year.R")
if (!file.exists(.lib_py)) {
  stop("Cannot locate lib_pack_year.R (expected in the same directory as S00_config.R)",
       "cannot locate lib_pack_year.R next to S00_config.R", call. = FALSE)
}
source(.lib_py, encoding = "UTF-8")
if (!exists("derive_pack_year", mode = "function")) {
  stop("lib_pack_year.R did not provide derive_pack_year() / lib did not define the function",
       call. = FALSE)
}

# --- 6.10c Synthetic-vs-real file selection --------------------------------------------
# ★ Why not "whichever exists is used" ★
#   Once real data arrives, beta_clean.rds and beta_clean_synth.rds both exist.
#   Preferring the real file makes the smoke test pair a synthetic clinical table with the 828-case real matrix,
#   producing a "0 overlapping samples" error that points at the wrong cause.
#   Once real data exists both files are present; preferring the real one makes
#   the smoke test pair a synthetic table with the real matrix and fail with
#   "0 overlapping samples", which points at the wrong cause.
#   Rule: in smoke mode prefer *_synth first; in production prefer real first; return NA if neither exists.
ds_path <- function(...) {
  fs <- c(...)
  fs <- fs[!is.na(fs) & nzchar(fs)]
  is_synth <- grepl("_synth\\.", basename(fs))
  ord <- if (SMOKE_TEST) c(fs[is_synth], fs[!is_synth]) else c(fs[!is_synth], fs[is_synth])
  hit <- ord[file.exists(ord)]
  if (!length(hit)) NA_character_ else hit[1]
}

# --- 6.11 Discrimination and reclassification metrics ------------------------------------
# These live in the config rather than S08 so S00_selftest.R can cross-check them (errors are invisible on the
# surface: an AUC off by 0.01 or a flipped NRI sign raises no error).
# Kept in the config so the self-test can validate them against reference
# implementations — a wrong AUC or a flipped NRI sign would otherwise pass
# silently.

# AUROC (Mann-Whitney form, with proper tie handling)
# AUROC via the Mann-Whitney statistic, with proper tie handling.
auc_fun <- function(y, p) {
  ok <- is.finite(p) & !is.na(y)
  y <- y[ok]; p <- p[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 1 || n0 < 1) return(NA_real_)
  r <- rank(p, ties.method = "average")
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Likelihood-ratio test for nested models: compute the deviance difference directly, without parsing anova() column names
# LR test from the deviance difference; avoids parsing anova() output.
lrt_fun <- function(m0, m1) {
  dev <- m0$deviance - m1$deviance
  df <- m0$df.residual - m1$df.residual
  list(chi = max(dev, 0), df = df,
       p = stats::pchisq(max(dev, 0), df = df, lower.tail = FALSE))
}

# Continuous NRI (Pencina 2008):
#   NRI = [P(up|event) − P(down|event)] + [P(down|nonevent) − P(up|nonevent)]
# Note: up/down refer to the direction of change in predicted probability, not to movement between risk strata.
# Continuous (category-free) NRI per Pencina 2008.
nri_cont <- function(y, p0, p1) {
  dd <- p1 - p0
  ev <- y == 1; ne <- y == 0
  up_ev <- mean(dd[ev] > 0); dn_ev <- mean(dd[ev] < 0)
  up_ne <- mean(dd[ne] > 0); dn_ne <- mean(dd[ne] < 0)
  c(nri = (up_ev - dn_ev) + (dn_ne - up_ne),
    nri_ev = up_ev - dn_ev,
    nri_ne = dn_ne - up_ne,
    frac_up = mean(dd > 0))
}

# Categorical NRI: net movement across risk strata given fixed cut-points
# Categorical NRI given fixed risk strata.
nri_cat <- function(y, p0, p1, cuts) {
  b0 <- cut(p0, breaks = c(-Inf, cuts, Inf), labels = FALSE)
  b1 <- cut(p1, breaks = c(-Inf, cuts, Inf), labels = FALSE)
  ev <- y == 1; ne <- y == 0
  up <- b1 > b0; dn <- b1 < b0
  c(nri = (mean(up[ev]) - mean(dn[ev])) + (mean(dn[ne]) - mean(up[ne])),
    nri_ev = mean(up[ev]) - mean(dn[ev]),
    nri_ne = mean(dn[ne]) - mean(up[ne]),
    moved = mean(up | dn))
}

# IDI: integrated discrimination improvement (difference in discrimination slopes)
idi_fun <- function(y, p0, p1) {
  ev <- y == 1; ne <- y == 0
  (mean(p1[ev]) - mean(p1[ne])) - (mean(p0[ev]) - mean(p0[ne]))
}

# --- 6.12 Wilson CI and gene-level majority rule -----------------------------------------
# Shared by Step 8 (S09) and the self-test so the numbers can be cross-checked against one implementation.
# Shared with S09 and the self-test so the numbers can be cross-checked.
# z uses qnorm(0.975) rather than 1.96 so the Wilson interval matches prop.test() digit for digit,
# allowing a strict cross-check in the self-test (1.96 starts to diverge at the 4th decimal place).
wilson_ci <- function(k, n, z = stats::qnorm(0.975)) {
  if (n <= 0) return(c(NA_real_, NA_real_))
  p <- k / n
  d <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / d
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  c(max(0, ctr - hw), min(1, ctr + hw))
}

# Aggregate CpG-level calls to gene level: take the mode over non-noise CpGs; ties are deliberately left unassigned (return NA).
# Picking an arbitrary class on a tie creates spurious gene-level signals; better to drop the gene and report it honestly.
# Majority vote over non-noise CpGs; ties are left unassigned on purpose.
gene_majority <- function(cls, gene, drop = "noise", min_n = 1L) {
  ok <- !is.na(cls) & !is.na(gene)
  if (!is.null(drop)) ok <- ok & !(cls %in% drop)
  cls <- cls[ok]; gene <- gene[ok]
  if (!length(cls)) return(stats::setNames(character(0), character(0)))
  out <- tapply(cls, gene, function(v) {
    if (length(v) < min_n) return(NA_character_)
    t <- table(v)
    if (sum(t == max(t)) > 1L) return(NA_character_)   # tie
    names(t)[which.max(t)]
  })
  out[!is.na(out)]
}

# Tau specificity index: 0 = equal expression across cell types, 1 = expression in a single cell type only
tau_specificity <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 2) return(NA_real_)
  m <- max(v)
  if (m <= 0) return(NA_real_)
  sum(1 - v / m) / (length(v) - 1)
}

log_msg("S00_config.R loaded")
