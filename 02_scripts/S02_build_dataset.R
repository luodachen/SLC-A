# =============================================================================
# Script : S02_build_dataset.R        [Real-data cleaning: Xena -> analysis-ready data]
# Purpose: clean the raw TCGA-LUAD / LUSC files downloaded from UCSC Xena into two
#          R objects directly readable by downstream scripts (S04-S11):
#            beta_clean.rds      CpG x sample beta-value matrix
#            clinical_clean.rds  one row per sample clinical table (with six covariate classes)
#                 Clean raw Xena files into the two objects every downstream
#                 script expects: a CpG × sample beta matrix and a one-row-per-
#                 sample clinical table with the covariates S04 needs.
# Input : <XENA_DIR>/TCGA-LUAD.clinical.tsv.gz        (GDC clinical, 16-char IDs)
#                 <XENA_DIR>/TCGA-LUSC.clinical.tsv.gz
#                 <XENA_DIR>/LUAD_clinicalMatrix             (Xena clinical, includes smoking status)
#                 <XENA_DIR>/LUSC_clinicalMatrix
#                 <XENA_DIR>/TCGA-LUAD.methylation450.tsv.gz (CpG x samples)
#                 <XENA_DIR>/TCGA-LUSC.methylation450.tsv.gz
# Output: 01_data/processed/beta_clean.rds
#                 01_data/processed/clinical_clean.rds
#                 01_data/external/mixture_fractions.csv      (three EpiDISH fractions)
#                 03_results/s02_admission.csv                (admission/exclusion flow)
#                 03_results/s02_variable_map.csv             (source table of each field)
#                 03_results/s02_dropped.csv                  (dropped samples and reasons)
#                 03_results/s02_purity_check.csv             (ABSOLUTE vs proxy purity)
#                 06_logs/S02_sessionInfo.txt
# Run   : Rscript S02_build_dataset.R
#                Environment variables:
#                  SLC_XENA_DIR=<dir>     data directory (default ../../xena)
#                  SLC_S02_COHORTS=LUAD,LUSC   run only selected cohorts
#                  SLC_S02_SKIP_MATRIX=1  clinical part only (seconds), do not read the 3 GB matrix
#                  SLC_S02_MAX_SAMPLE=0   maximum samples per cohort (for debugging, 0=all)
#                  SLC_S02_OVERWRITE=1    overwrite existing outputs
# Specs : the two matrices total 3.0 GB (compressed), peak memory about 6 GB, 8-15 min
# -----------------------------------------------------------------------------
# Design principles
#
# 1) **The two clinical tables are complementary, not duplicates.**
#    GDC clinical.tsv has the components (pack_years / cigarettes_per_day / years_smoked)
#    but no smoking status; Xena clinicalMatrix has tobacco_smoking_history (coded 1-5)
#    but no components. Take the direct exposure value from GDC and the status from Xena.
#    The two clinical tables are complementary: GDC carries the dose components,
#    Xena carries the smoking-status code. Neither alone is sufficient.
#
# 2) **Do not derive pack-years.** GDC's cigarettes_per_day unit is broken (observed range
#    0.008-13.15, real smokers 5-60 cigarettes/day); (cig/20)*years gives values about 10x too small.
#    The shared derive_pack_year() performs the unit-consistency check and disables derivation
#    wholesale; it is called directly here and the decision trace is printed to the log.
#    wrong by ~10x. The shared helper adjudicates and disables it wholesale.
#
# 3) **A never smoker's pack-year is 0, not missing.** Removing it as missing would leave the
#    dose model without a zero anchor and prevent the never/former/current split in S06.
#    Never smokers have pack-year 0 by definition; treating it as missing would
#    delete the zero anchor of the dose model.
#
# 4) **All sample IDs follow the methylation column names (16 chars).** GDC clinical is 16 chars
#    and matches directly; Xena clinicalMatrix is 15 chars and must be truncated to the case ID.
#    Sample IDs follow the methylation column names (16 chars). GDC matches
#    directly; the Xena matrix is 15 chars and must be truncated to the case id.
#
# 5) **Deconvolution uses only the three classes the available reference supports.** EpiDISH's
#    solid-tissue reference has Epi / Fib / IC; airway basal, ciliated and endothelial cells have
#    no matching reference matrix. Better to omit a column than to substitute other cells. Missing
#    columns are dropped explicitly by S00's covars_usable() and logged, instead of inserting an all-NA
#    column that would make complete.cases() remove every sample.
#    Missing airway subtypes are dropped explicitly downstream, never faked.
# =============================================================================

# -----------------------------------------------------------------------------
# 0. Load config
# -----------------------------------------------------------------------------
if (!exists("SMOKE_TEST")) {
  .args <- commandArgs(trailingOnly = FALSE)
  .f <- grep("^--file=", .args, value = TRUE)
  .dirs <- c(if (length(.f)) dirname(sub("^--file=", "", .f[1])) else NULL, getwd())
  .cf <- ""
  for (.p in .dirs) {
    for (.q in c(file.path(.p, "S00_config.R"),
                 file.path(.p, "02_scripts", "S00_config.R"))) {
      if (!nzchar(.cf) && isTRUE(tryCatch(file.exists(.q), error = function(e) FALSE))) .cf <- .q
    }
  }
  if (!nzchar(.cf)) stop("Cannot locate S00_config.R")
  source(.cf)
}

t_start <- Sys.time()
log_rule("S02 build analysis dataset")

if (SMOKE_TEST) {
  log_msg("!! With SLC_SMOKE=1, S02 still reads real data (synthetic data bypasses this chain)")
  log_msg("!! S02 always reads real data; synthetic data bypasses this step")
}

# -----------------------------------------------------------------------------
# 1. Locate the data directory
# -----------------------------------------------------------------------------
# Default location: <project>/../../xena
find_xena_dir <- function() {
  cand <- Sys.getenv("SLC_XENA_DIR", unset = "")
  if (nzchar(cand)) return(cand)
  cands <- c(file.path(PROJ_ROOT, "..", "..", "xena"),
             file.path(PROJ_ROOT, "01_data", "raw", "xena"))
  for (p in cands) {
    p <- tryCatch(normalizePath(p, winslash = "/", mustWork = FALSE),
                  error = function(e) "")
    if (nzchar(p) && dir.exists(p)) return(p)
  }
  ""
}
XENA_DIR <- find_xena_dir()

COHORTS <- Sys.getenv("SLC_S02_COHORTS", unset = "LUAD,LUSC")
COHORTS <- trimws(strsplit(COHORTS, ",")[[1]])
COHORTS <- COHORTS[nzchar(COHORTS)]

SKIP_MATRIX  <- identical(Sys.getenv("SLC_S02_SKIP_MATRIX"), "1")
OVERWRITE    <- identical(Sys.getenv("SLC_S02_OVERWRITE"), "1")
MAX_SAMPLE   <- suppressWarnings(as.integer(Sys.getenv("SLC_S02_MAX_SAMPLE", unset = "0")))
if (is.na(MAX_SAMPLE)) MAX_SAMPLE <- 0L

f_beta_out <- file.path(DATA_DIR, "beta_clean.rds")
f_clin_out <- file.path(DATA_DIR, "clinical_clean.rds")

log_msg("XENA_DIR = ", if (nzchar(XENA_DIR)) XENA_DIR else "(not found)")
log_msg("Cohorts = ", paste(COHORTS, collapse = ", "),
        " ; skip matrix = ", SKIP_MATRIX)

# File manifest: stop on any missing item rather than proceeding with a half-built dataset
# File manifest: stop on any missing piece rather than proceeding half-built.
need <- c(rbind(sprintf("TCGA-%s.clinical.tsv.gz", COHORTS),
                sprintf("%s_clinicalMatrix", COHORTS),
                sprintf("TCGA-%s.methylation450.tsv.gz", COHORTS)))
need <- as.vector(need)
missing <- need[!file.exists(file.path(XENA_DIR, need))]
if (length(missing) || !nzchar(XENA_DIR)) {
  # ★ Exit gracefully rather than throwing an error ★
  #   When the dataset is not on this machine, an error makes the whole pipeline (and any batch
  #   caller) look broken. Give clear instructions for adding the data and exit with code 0, as S01 does.
  log_msg("!! Missing input files:")
  if (!nzchar(XENA_DIR)) log_msg("   Data directory not found; set SLC_XENA_DIR")
  for (m in missing) log_msg("   ", m)
  log_msg("Place the Xena data in ", file.path(PROJ_ROOT, "..", "..", "xena"), " or set SLC_XENA_DIR")
  log_msg("Put the Xena files there, or set SLC_XENA_DIR. Exit 0")
} else {
  for (p in c(f_beta_out, f_clin_out)) {
    if (file.exists(p) && !OVERWRITE) {
      stop("Output already exists: ", basename(p),
           "\n  Set SLC_S02_OVERWRITE=1 to overwrite")
    }
  }

  # ---------------------------------------------------------------------------
  # 2. Helpers
  # ---------------------------------------------------------------------------
  # Numeric coercion: GDC encodes missing values as the text "NA", Xena as an empty string, and some fields as "--"
  # Numeric coercion; both tables encode missing as text, not as NA.
  num <- function(x) {
    if (is.numeric(x)) return(as.numeric(x))
    x <- trimws(as.character(x))
    x[x %in% c("", "NA", "--", "not reported", "Not Reported", "unknown", "Unknown")] <- NA
    suppressWarnings(as.numeric(x))
  }
  chr <- function(x) {
    x <- trimws(as.character(x))
    x[x %in% c("", "NA", "--", "not reported", "Not Reported")] <- NA
    x
  }

  # Collapse stage: Stage IA / IB / IIA ... -> I / II / III / IV
  # Stage strings carry sub-stages; the model only needs the four-level factor.
  collapse_stage <- function(x) {
    s <- toupper(trimws(as.character(x)))
    s <- sub("^STAGE[[:space:]]*", "", s)
    s <- sub("^([IV]+)[A-C]?.*$", "\\1", s)     # IA/IB→I, IIIA→III, IV→IV
    out <- ifelse(s %in% c("I", "II", "III", "IV"), s, NA_character_)
    factor(out, levels = c("I", "II", "III", "IV"))
  }

  # Smoking-status code -> never / former / current
  # ★ Code 5 is also former (quit duration unknown); missing it misclassifies a batch of former smokers ★
  # ★ Verified in the data: code 1 has all pack-years NA; code 2 has median pack-year 46-50
  #   and 0% of quit-years present -- exactly 1=never / 2=current / 3|4|5=former. ★
  # Code 5 is also "former, duration unknown"; dropping it silently loses cases.
  # Verified against the data: code 1 carries no pack-years, code 2 has none of
  # the quit-year fields, which pins down 1/2/3-5 as never/current/former.
  map_smoke <- function(code) {
    s <- trimws(as.character(code))
    out <- rep(NA_character_, length(s))
    out[s == "1"] <- "never"
    out[s == "2"] <- "current"
    out[s %in% c("3", "4", "5")] <- "former"
    factor(out, levels = c("never", "former", "current"))
  }

  # TCGA barcode: first 12 chars are the case ID, positions 14-15 the sample type (01 primary tumour)
  # First 12 chars identify the patient; positions 14-15 are the sample type.
  case12 <- function(x) {
    s <- toupper(trimws(as.character(x)))
    ifelse(nchar(s) >= 12L, substr(s, 1L, 12L), NA_character_)
  }
  stype <- function(x) {
    s <- toupper(trimws(as.character(x)))
    ifelse(nchar(s) >= 15L, substr(s, 14L, 15L), NA_character_)
  }

  read_tsv_gz <- function(f) {
    utils::read.delim(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE,
                      quote = "", na.strings = c("NA"))
  }

  # Methylation header: read only line 1 to get all sample column names (no data, seconds)
  # Read only line 1 — enough for sample lists, avoids parsing 486k rows.
  meth_header <- function(f) {
    con <- gzfile(f, "r"); on.exit(close(con))
    h <- readLines(con, n = 1L, warn = FALSE)
    v <- strsplit(h, "\t", fixed = TRUE)[[1]]
    list(first = v[1], samples = v[-1])
  }

  # Read a subset of samples from the methylation matrix (CpG x samples)
  # ★ Use fread(select=) to parse only the needed columns ★
  #   Read the header first to get column indices, then subset by index, instead of loading the whole
  #   500 MB table and slicing it afterward.
  # full parse would triple peak memory for no reason.
  read_meth <- function(f, samples) {
    hdr <- meth_header(f)
    idx <- match(samples, hdr$samples)
    keep <- which(!is.na(idx))
    if (!length(keep)) stop("No overlapping sample between the methylation matrix and clinical table: ", basename(f))
    # ★ Must use idx[keep] + 1 here, not keep + 1 ★
    #   idx holds the FILE column of each requested sample; keep holds its position in the request vector.
    #   They coincide only when the request order matches the header exactly; here the request is a subset of
    #   primary tumours with adjacent-normal samples in between. Using keep+1 would read those adjacent
    #   normals and other patients, and the column names would be overwritten with the requested names,
    #   so everything would look normal -- one of the hardest misalignments to detect.
    #   position in the requested vector. They coincide only when the request
    #   is in header order, which it is not here.
    sel <- c(1L, idx[keep] + 1L)
    log_msg("  Reading ", basename(f), " : ", length(keep), " / ", length(samples), " samples")
    if (have("data.table")) {
      dt <- data.table::fread(f, sep = "\t", header = TRUE, select = sel,
                              data.table = FALSE, showProgress = FALSE,
                              na.strings = c("NA", ""), verbose = FALSE)
    } else {
      dt <- utils::read.delim(f, check.names = FALSE, stringsAsFactors = FALSE,
                              quote = "", na.strings = c("NA", ""), colClasses =
                                c("character", rep("numeric", length(sel) - 1L)))
      dt <- dt[, sel, drop = FALSE]
    }
    m <- as.matrix(dt[, -1, drop = FALSE])
    storage.mode(m) <- "double"
    rownames(m) <- as.character(dt[[1]])
    # Column names use the requested names, in the same order as sel
    colnames(m) <- samples[keep]
    # Guard assertion: column count and names must be exactly the requested samples
    # Guard: the matrix must carry exactly the requested samples.
    stopifnot(ncol(m) == length(keep), !anyNA(colnames(m)),
              identical(colnames(m), samples[keep]))
    # De-duplicate: keep the first occurrence of repeated probes (a few 450K matrices have duplicates)
    if (anyDuplicated(rownames(m))) {
      dup <- sum(duplicated(rownames(m)))
      log_msg("  !! ", dup, " duplicated probes dropped (first occurrence kept)")
      m <- m[!duplicated(rownames(m)), , drop = FALSE]
    }
    m
  }

  # Attrition accumulator
  ADM <- data.frame(cohort = character(0), step = character(0),
                    n = integer(0), note = character(0), stringsAsFactors = FALSE)
  add_adm <- function(co, step, n, note = "") {
    ADM <<- rbind(ADM, data.frame(cohort = co, step = step, n = as.integer(n),
                                  note = note, stringsAsFactors = FALSE))
  }
  # Provenance of every column we ship
  VMAP <- data.frame(field = character(0), source = character(0),
                     note = character(0), stringsAsFactors = FALSE)
  add_map <- function(field, source, note = "") {
    VMAP <<- rbind(VMAP, data.frame(field = field, source = source, note = note,
                                    stringsAsFactors = FALSE))
  }

  # ---------------------------------------------------------------------------
  # 3. Per-cohort clinical assembly
  # ---------------------------------------------------------------------------
  clin_list <- list()
  drop_list <- list()

  for (co in COHORTS) {
    log_rule(paste0("Cohort ", co))

    # --- 3.1 GDC clinical ------------------------------------------------------
    gd <- read_tsv_gz(file.path(XENA_DIR, sprintf("TCGA-%s.clinical.tsv.gz", co)))
    log_msg("GDC clinical: ", nrow(gd), " rows x ", ncol(gd), " columns")

    # ★ Filter by sample type first, before anything else ★
    #   The methylation matrix contains adjacent-normal (-11) and recurrent (-02) samples. Adjacent-normal
    #   methylation differs from tumour by an order of magnitude and would erase the dose effect; recurrent
    #   tumours are not from the same time point as the primary tumour.
    if (!"sample_type.samples" %in% names(gd))
      stop("GDC table is missing the sample_type.samples column")
    tab_type <- table(gd$sample_type.samples, useNA = "ifany")
    log_msg("Sample type:",
            paste(sprintf("%s=%d", names(tab_type), as.integer(tab_type)), collapse = ", "))
    gd <- gd[!is.na(gd$sample_type.samples) & gd$sample_type.samples == "Primary Tumor", ,
             drop = FALSE]
    log_msg("Primary tumour only: ", nrow(gd))

    # --- 3.2 Xena clinical (smoking status) -------------------------------------
    xc <- read.delim(file.path(XENA_DIR, sprintf("%s_clinicalMatrix", co)),
                     check.names = FALSE, stringsAsFactors = FALSE, quote = "")
    xc$case <- case12(xc$sampleID)
    xc$stype <- stype(xc$sampleID)
    # If a patient has both -01 and -11, keep only -01; a patient may have several -01 rows, dedupe by case
    # Both tumour and adjacent-normal rows exist; keep tumour rows only.
    xc <- xc[xc$stype == "01", , drop = FALSE]
    xc <- xc[!duplicated(xc$case), , drop = FALSE]
    log_msg("Xena clinicalMatrix: primary tumours ", nrow(xc), " cases")

    # --- 3.3 Methylation header -> available samples ----------------------------
    hdr <- meth_header(file.path(XENA_DIR, sprintf("TCGA-%s.methylation450.tsv.gz", co)))
    ms <- hdr$samples
    ms_case <- case12(ms); ms_type <- stype(ms)
    log_msg("Methylation columns: ", length(ms),
            " (-01 tumour ", sum(ms_type == "01"), " ; other ", sum(ms_type != "01"), ")")
    ms_tum <- ms[!is.na(ms_type) & ms_type == "01"]

    add_adm(co, "Methylation samples (all)", length(ms))
    add_adm(co, "Of which primary tumour", length(ms_tum))

    # --- 3.4 Intersection: methylation ∩ GDC primary tumours --------------------
    # GDC samples and methylation column names are both 16 chars and can be matched directly
    # Both are 16-char barcodes, so a direct equality match is correct here.
    gd$case <- case12(gd$sample)
    hit <- ms_tum[ms_tum %in% gd$sample]
    n_meth_only <- length(setdiff(ms_tum, gd$sample))
    log_msg("Methylation primary tumours ∩ GDC primary tumours = ", length(hit),
            " ; methylation-only = ", n_meth_only, " (no clinical data, dropped)")
    add_adm(co, "∩ GDC clinical", length(hit))

    if (!length(hit)) {
      log_msg("!! No overlap for this cohort; skipping")
      next
    }
    if (MAX_SAMPLE > 0L && length(hit) > MAX_SAMPLE) {
      log_msg("Debug subsample: ", MAX_SAMPLE, " cases")
      set.seed(SEED)
      hit <- sort(sample(hit, MAX_SAMPLE))
    }

    gd <- gd[gd$sample %in% hit, , drop = FALSE]
    rownames(gd) <- NULL

    # --- 3.5 Patient-level de-duplication ---------------------------------------
    # 12% of patients have two primary tumour samples (-01A / -01B). Treating the same patient as two
    # independent observations systematically underestimates standard errors. Rule: prefer a sample with
    # a pack-year value, then sort by sample ID.
    # standard errors are systematically too small.
    gd$py_tmp <- num(gd$pack_years_smoked.exposures)
    ord <- order(gd$case, is.na(gd$py_tmp), gd$sample)
    gd <- gd[ord, , drop = FALSE]
    dup_case <- duplicated(gd$case)
    if (any(dup_case)) {
      drop_list[[co]] <- data.frame(
        cohort = co, sample_id = gd$sample[dup_case], case = gd$case[dup_case],
        reason = "same patient, another aliquot kept",
        stringsAsFactors = FALSE)
      log_msg("Patient-level de-duplication: ", sum(dup_case), " duplicate samples removed")
    }
    gd <- gd[!dup_case, , drop = FALSE]
    # ★ Rebuild hit after de-duplication ★
    #   If a patient has -01A and -01B in methylation, both are in hit; after de-duplication only one
    #   remains, and the other becomes an orphan that cannot be matched, yielding NA rows when gd is indexed by hit.
    #   Rebuild the sample list after de-duplication, otherwise the discarded
    #   aliquot leaves an NA row when gd is reordered by hit.
    hit <- hit[hit %in% gd$sample]
    add_adm(co, "One sample per patient", nrow(gd))

    # --- 3.6 Assemble the main table -------------------------------------------
    gd <- gd[match(hit, gd$sample), , drop = FALSE]
    stopifnot(!anyNA(gd$sample))

    xm <- xc[match(gd$case, xc$case), , drop = FALSE]

    d <- data.frame(
      sample_id   = gd$sample,                       # 16 chars; equals the methylation column name
      case        = gd$case,
      cohort      = co,
      stringsAsFactors = FALSE)

    # --- Smoking status (from Xena codes) ---
    d$smoke_status <- map_smoke(xm$tobacco_smoking_history)
    n_st_miss <- sum(is.na(d$smoke_status))
    if (n_st_miss) log_msg("  Missing smoking status: ", n_st_miss,
                           " cases (code missing or [Discrepancy])")
    add_adm(co, "With smoking status", sum(!is.na(d$smoke_status)))

    # --- pack-year (from GDC recorded values; derivation uses the shared check) ---
    d_py <- derive_pack_year(
      py_direct = num(gd$pack_years_smoked.exposures),
      cig       = num(gd$cigarettes_per_day.exposures),
      yrs       = num(gd$years_smoked.exposures),
      case_ids  = gd$sample,
      say       = log_msg
    )
    d$pack_year_raw <- d_py$py_direct          # recorded value, kept for audit
    d$pack_year     <- d_py$py_num
    d$pack_year_src <- d_py$py_src

    # A never smoker's pack-year is 0 by definition, not missing
    i_never <- !is.na(d$smoke_status) & d$smoke_status == "never" & is.na(d$pack_year)
    d$pack_year[i_never] <- 0
    d$pack_year_src[i_never] <- "never_zero"
    if (any(i_never)) log_msg("  Never smokers set to 0: ", sum(i_never))

    # Implausible values: set to NA but keep the raw-value column; never use silently
    # Absurd values are set to NA (not used) while the raw value stays auditable.
    d$pack_year_flag <- ifelse(is.na(d$pack_year), "missing", "ok")
    i_bad <- !is.na(d$pack_year) & (d$pack_year < 0 | d$pack_year > 200)
    if (any(i_bad)) {
      log_msg("  !! ", sum(i_bad), " implausible pack-years set to NA (raw values kept in pack_year_raw)")
      d$pack_year[i_bad] <- NA_real_
      d$pack_year_flag[i_bad] <- "implausible"
    }
    # pack-year = 0 in current/former smokers is a recording contradiction, not true zero exposure
    i_z <- !is.na(d$smoke_status) & d$smoke_status %in% c("former", "current") &
      !is.na(d$pack_year) & d$pack_year == 0 & d$pack_year_src == "direct"
    if (any(i_z)) {
      log_msg("  !! ", sum(i_z), " current/former smokers with recorded pack-year = 0; treated as contradictory and set to NA")
      d$pack_year[i_z] <- NA_real_
      d$pack_year_flag[i_z] <- "implausible"
    }
    add_adm(co, "Analysable exposure (ever smoker with pack-year)",
            sum(d$pack_year_flag == "ok" & d$smoke_status %in% c("former", "current")))

    # --- Age / sex / stage / histology ---
    d$age  <- num(gd$age_at_index.demographic)
    # Fallback: some cases lack age_at_index but have days_to_birth (negative)
    if ("days_to_birth.demographic" %in% names(gd)) {
      alt <- num(gd$days_to_birth.demographic)
      i_alt <- is.na(d$age) & !is.na(alt)
      if (any(i_alt)) {
        d$age[i_alt] <- abs(alt[i_alt]) / 365.25
        log_msg("  Age: ", sum(i_alt), " cases filled from days_to_birth")
      }
    }
    i_age_bad <- !is.na(d$age) & (d$age < 18 | d$age > 110)
    if (any(i_age_bad)) {
      log_msg("  !! ", sum(i_age_bad), " out-of-range ages set to NA")
      d$age[i_age_bad] <- NA_real_
    }
    d$sex <- factor(tolower(chr(gd$gender.demographic)), levels = c("female", "male"))
    d$stage <- collapse_stage(gd$ajcc_pathologic_stage.diagnoses)
    d$histology <- factor(co, levels = c("LUAD", "LUSC"))
    d$tss <- substr(d$case, 6L, 7L)            # tissue source site, for batch checks

    n_stage_miss <- sum(is.na(d$stage))
    if (n_stage_miss) log_msg("  Missing stage: ", n_stage_miss)

    # --- Years since quit (meaningful only for former smokers) ---
    # years_since_quit = diagnosis year - quit year; must satisfy 0 <= value <= age, otherwise a recording error
    # (values of 90 and 112 years occurred in the real data).
    # Validate against age: the raw difference produced 90+ year "quit durations".
    quit <- num(xm$stopped_smoking_year)
    diag_year <- if ("year_of_diagnosis.diagnoses" %in% names(gd))
      num(gd$year_of_diagnosis.diagnoses) else rep(NA_real_, nrow(gd))
    ysq <- diag_year - quit
    i_bad_q <- !is.na(ysq) & (ysq < 0 | is.na(d$age) | ysq > d$age)
    ysq[i_bad_q] <- NA_real_
    ysq[!is.na(d$smoke_status) & d$smoke_status != "former"] <- NA_real_
    d$years_since_quit <- ysq
    n_former <- sum(d$smoke_status == "former", na.rm = TRUE)
    log_msg(sprintf("  Years since quit: available %d / former %d cases%s",
                    sum(!is.na(ysq)), n_former,
                    if (any(i_bad_q)) sprintf(" ; out-of-range set to NA: %d cases", sum(i_bad_q)) else ""))

    # --- Measured purity (ABSOLUTE only in LUAD; column absent in LUSC) ---
    if ("ABSOLUTE_Purity" %in% names(xm)) {
      p <- num(xm$ABSOLUTE_Purity)
      p[!is.na(p) & (p <= 0 | p > 1)] <- NA_real_
      d$purity_absolute <- p
      log_msg("  ABSOLUTE purity: available ", sum(!is.na(p)), " / ", nrow(d))
    } else {
      d$purity_absolute <- NA_real_
      log_msg("  ABSOLUTE purity: column absent in this cohort")
    }

    clin_list[[co]] <- d
  }

  if (!length(clin_list)) stop("No cohort was assembled successfully")
  clin <- do.call(rbind, clin_list)
  rownames(clin) <- NULL
  log_msg("Clinical table: ", nrow(clin), " rows")

  # Field provenance: this table is used directly in Methods and the supplement
  add_map("sample_id", "methylation header",
          "16-character barcode, strictly identical to beta matrix column names")
  add_map("smoke_status", "Xena clinicalMatrix: tobacco_smoking_history",
          "1=never, 2=current, 3/4/5=former (code 5 is often missed)")
  add_map("pack_year", "GDC clinical: pack_years_smoked.exposures",
          "Recorded value; missing values not derived (component unit error); never=0")
  add_map("age", "GDC clinical: age_at_index.demographic",
          "When missing, filled from days_to_birth/365.25; out-of-range set to NA")
  add_map("sex", "GDC clinical: gender.demographic", "")
  add_map("stage", "GDC clinical: ajcc_pathologic_stage.diagnoses",
          "IA/IB→I, IIA/IIB→II, IIIA/IIIB→III, IV→IV")
  add_map("histology", "Cohort label", "LUAD / LUSC")
  add_map("years_since_quit", "Xena stopped_smoking_year + GDC year_of_diagnosis",
          "Must satisfy 0 <= value <= age; assigned for former smokers only")
  add_map("purity_absolute", "Xena clinicalMatrix: ABSOLUTE_Purity",
          "Available only in LUAD (~1/3 coverage); used in sensitivity analyses")
  add_map("cp_*", "EpiDISH centEpiFibIC (RPC)",
          "Three fractions Epi/Fib/IC; no lung-specific reference, so airway subtypes are not emitted")

  # ---------------------------------------------------------------------------
  # 4. Clinical-stage summary
  # ---------------------------------------------------------------------------
  log_rule("Clinical summary")
  # ★ Do not use table(..., useNA="ifany") to fetch the NA column ★
  #   The NA column is named "<NA>", not "NA"; indexing with "NA" silently returns 0,
  #   so "24 cases with missing smoking status" appears as "missing=0", making the data look clean.
  #   The NA column is named "<NA>", so tbl[, "NA"] silently yields 0.
  for (co in unique(clin$cohort)) {
    st <- clin$smoke_status[clin$cohort == co]
    log_msg(sprintf("  %-5s n=%3d never=%3d former=%3d current=%3d status missing=%3d",
                    co, length(st),
                    sum(st == "never", na.rm = TRUE),
                    sum(st == "former", na.rm = TRUE),
                    sum(st == "current", na.rm = TRUE),
                    sum(is.na(st))))
  }
  # Gate 0: pack-year availability (ever-smoker basis, before admission/exclusion)
  # ★ The denominator must not be all samples ★ structural zeros in never smokers would dilute the true missingness.
  # Denominator must be ever-smokers only; never's structural zeros would
  # otherwise dilute the true missingness.
  for (co in unique(clin$cohort)) {
    s <- clin[clin$cohort == co, , drop = FALSE]
    ev <- s$smoke_status %in% c("former", "current")
    if (!sum(ev)) {
      log_msg("  Gate 0 - ", co, ": no ever-smokers; cannot evaluate")
      next
    }
    av <- mean(!is.na(s$pack_year[ev]))
    log_msg(sprintf("  Gate 0 - %s: pack-year availability %.1f%% (%d / %d; threshold 65%%)",
                    co, 100 * av, sum(!is.na(s$pack_year[ev])), sum(ev)))
    if (av < 0.65) {
      log_msg("  !! Pack-year availability in this cohort is < 65%: revisit the protocol; do not proceed")
      log_msg("  !! availability below the 65% gate — revisit the design")
    }
  }

  # ---------------------------------------------------------------------------
  # 5. Methylation matrix
  # ---------------------------------------------------------------------------
  if (SKIP_MATRIX) {
    log_msg("SLC_S02_SKIP_MATRIX=1: skipping matrix and deconvolution; clinical output only")
    log_msg("skipping the beta matrix and deconvolution; clinical output only")
    beta <- NULL
  } else {
    log_rule("Methylation matrix")
    mats <- list()
    for (co in unique(clin$cohort)) {
      sm <- clin$sample_id[clin$cohort == co]
      mats[[co]] <- read_meth(file.path(XENA_DIR, sprintf("TCGA-%s.methylation450.tsv.gz", co)), sm)
      log_msg("  ", co, ": ", nrow(mats[[co]]), " CpG x ", ncol(mats[[co]]), " samples")
    }

    if (length(mats) > 1L) {
      # Probe order may differ across cohorts; intersect by name, never rbind by row index
      # Probe order is not guaranteed identical across cohorts; intersect by name.
      cpg_all <- Reduce(intersect, lapply(mats, rownames))
      log_msg("Shared CpGs: ", length(cpg_all),
              " (", paste(sprintf("%s=%d", names(mats), vapply(mats, nrow, 0L)),
                         collapse = ", "), ")")
      n_lost <- sum(vapply(mats, nrow, 0L)) - length(cpg_all) * length(mats)
      if (length(cpg_all) < 4e5)
        log_msg("!! Intersection is far below 450,000; check for HM27 / EPIC matrices")
      mats <- lapply(mats, function(m) m[cpg_all, , drop = FALSE])
      gc()
      beta <- do.call(cbind, mats)
      rm(mats); gc()
    } else {
      beta <- mats[[1]]
    }

    # Cell missingness and zero-variance probes: drop only uninformative ones; keep the rest to stabilize the FDR denominator
    # Drop only uninformative probes (all-NA / zero variance); keeping the rest
    # is what keeps the FDR denominator honest.
    # Compute variance vectorised (apply(vec, 1, var) takes tens of seconds on 480k rows):
    # Subtracting a length-nrow mean vector aligns by row; no transpose is needed.
    # Vectorised row variance: a matrix minus a length-nrow vector aligns by row.
    miss_rate <- rowMeans(is.na(beta))
    n_ok <- rowSums(!is.na(beta))
    mu <- rowMeans(beta, na.rm = TRUE)
    vr <- rowSums((beta - mu)^2, na.rm = TRUE) / pmax(n_ok - 1L, 1L)
    keep_cpg <- is.finite(vr) & vr > 0 & miss_rate <= CELDMC_MAX_MISS
    log_msg(sprintf("Probe filter: removed %d (all-missing / zero variance / missing rate > %.0f%%), kept %d",
                    sum(!keep_cpg), 100 * CELDMC_MAX_MISS, sum(keep_cpg)))
    beta <- beta[keep_cpg, , drop = FALSE]

    # Column order follows the clinical table (read_input aligns clinical on beta colnames)
    beta <- beta[, clin$sample_id, drop = FALSE]
    log_msg("Matrix: ", nrow(beta), " CpG x ", ncol(beta), " samples",
            " ; non-missing ", sprintf("%.2f%%", 100 * mean(!is.na(beta))))

    # -------------------------------------------------------------------------
    # 6. Cell-type deconvolution
    # -------------------------------------------------------------------------
    log_rule("Cell fractions (EpiDISH)")
    if (!have("EpiDISH")) {
      log_msg("!! EpiDISH unavailable; skipping deconvolution; cp_* columns will be missing (dropped explicitly downstream)")
      log_msg("!! EpiDISH unavailable; cell fractions are omitted on purpose")
    } else {
      # 6.1 Three classes: epithelial / fibroblast / immune. Standard starting point for solid tissue.
      ref1 <- EpiDISH::centEpiFibIC.m
      cmn <- intersect(rownames(ref1), rownames(beta))
      log_msg("Reference probes: ", length(cmn), " / ", nrow(ref1))
      if (length(cmn) < 300) stop("Too few reference probes")
      # ★ estF is already samples x cell types; do not transpose ★
      #   epidish() returns estF with samples in rows and cell types in columns (despite the label "cell
      #   fractions" in the docs). Transposing once more makes f1[, "Epi"] out of bounds, while selecting
      #   by column index would silently treat the first sample as Epi.
      # estF is already samples × cell types; transposing it double-flips and
      # makes name-based extraction fail (or silently pick the wrong column).
      f1 <- EpiDISH::epidish(beta.m = beta[cmn, , drop = FALSE],
                             ref.m  = ref1[cmn, , drop = FALSE],
                             method = "RPC")$estF
      stopifnot(all(c("Epi", "Fib", "IC") %in% colnames(f1)),
                nrow(f1) == ncol(beta))
      if (anyNA(f1)) {
        log_msg("  !! Samples with NaN deconvolution: ", sum(!stats::complete.cases(f1)),
                " cases (mostly low-variance/extreme samples); their fractions set to NA")
      }
      frac3 <- data.frame(cp_epi = f1[, "Epi"], cp_fibro = f1[, "Fib"],
                          cp_immune = f1[, "IC"], stringsAsFactors = FALSE)

      # 6.2 Split the immune component further (7 blood types), scaled by the IC fraction
      # ★ Why multiplication by IC is necessary ★
      #   centBloodSub assumes the input is whole blood. Run on tumour samples it gives the
      #   "share within immune cells" assuming pure immune cells; multiply by IC to obtain the share of total tissue.
      #   Scaling by IC converts "share within immune" to "share of tissue".
      ref2 <- EpiDISH::centBloodSub.m
      cmn2 <- intersect(rownames(ref2), rownames(beta))
      b7 <- matrix(NA_real_, nrow(beta), 7,
                   dimnames = list(NULL, colnames(ref2)))
      if (length(cmn2) >= 100) {
        b7 <- EpiDISH::epidish(beta.m = beta[cmn2, , drop = FALSE],
                               ref.m  = ref2[cmn2, , drop = FALSE],
                               method = "RPC")$estF      # samples x 7; again, do not transpose
      } else {
        log_msg("!! Too few blood reference probes (", length(cmn2), "); immune subtypes not emitted")
      }
      ic <- frac3$cp_immune
      bl <- data.frame(
        cp_b_lymph = b7[, "B"] * ic, cp_nk = b7[, "NK"] * ic,
        cp_cd4t = b7[, "CD4T"] * ic, cp_cd8t = b7[, "CD8T"] * ic,
        cp_mono = b7[, "Mono"] * ic, cp_neutro = b7[, "Neutro"] * ic,
        cp_eosino = b7[, "Eosino"] * ic, stringsAsFactors = FALSE)

      frac <- cbind(frac3, bl)
      rownames(frac) <- clin$sample_id

      # 6.3 Self-check: fractions must lie in [0,1] and the three classes must sum to 1
      s3 <- rowSums(frac3)
      log_msg(sprintf("Sum of Epi,Fib,IC: median %.4f  range %.4f–%.4f",
                      stats::median(s3, na.rm = TRUE),
                      min(s3, na.rm = TRUE), max(s3, na.rm = TRUE)))
      if (any(abs(s3 - 1) > 1e-3, na.rm = TRUE))
        log_msg("!! Some samples have the three-class sum noticeably different from 1")
      oob <- vapply(frac, function(v) sum(v < -1e-8 | v > 1 + 1e-8, na.rm = TRUE), 0L)
      if (any(oob > 0)) log_msg("!! Out-of-range fractions: ",
                                paste(names(oob)[oob > 0], oob[oob > 0], sep = "=", collapse = ", "))

      clin$cp_epi    <- frac$cp_epi
      clin$cp_fibro  <- frac$cp_fibro
      clin$cp_immune <- frac$cp_immune
      clin$cp_b_lymph <- frac$cp_b_lymph; clin$cp_nk <- frac$cp_nk
      clin$cp_cd4t <- frac$cp_cd4t;      clin$cp_cd8t <- frac$cp_cd8t
      clin$cp_mono <- frac$cp_mono;      clin$cp_neutro <- frac$cp_neutro
      clin$cp_eosino <- frac$cp_eosino

      # 6.4 Purity: epithelial fraction as a tumour-content proxy, validated against ABSOLUTE
      # ★ Why not use ABSOLUTE directly as purity ★
      #   It exists only for LUAD and covers only a third of cases; LUSC has none. Putting such a column in
      #   COVARS would make covars_usable() drop it entirely for excessive missingness. Better to distinguish:
      #   purity_absolute = measured values (few but real), purity_proxy = epithelial fraction (full coverage).
      # ABSOLUTE purity exists for a third of LUAD and none of LUSC; keep it as
      # a measured reference, and use the epithelial fraction as the full-coverage
      # proxy, validating one against the other.
      clin$purity_proxy <- frac$cp_epi
      ok_p <- !is.na(clin$purity_absolute) & !is.na(clin$purity_proxy)
      if (sum(ok_p) >= 20) {
        rp <- stats::cor(clin$purity_absolute[ok_p], clin$purity_proxy[ok_p],
                         method = "spearman")
        log_msg(sprintf("Purity check: Spearman r = %.3f (n = %d, %s)",
                        rp, sum(ok_p),
                        if (abs(rp) >= 0.4) "proxy usable"
                        else "weak correlation; proxy is descriptive only"))
        utils::write.csv(clin[ok_p, c("sample_id", "cohort", "purity_absolute", "purity_proxy")],
                         file.path(RES_DIR, "s02_purity_check.csv"), row.names = FALSE)
      } else {
        log_msg("Purity check: fewer than 20 samples with ABSOLUTE available; cannot validate")
      }

      # 6.5 Write a standalone fraction matrix for S11 (CellDMC needs a closed composition summing to 1)
      # CellDMC needs a standalone fraction matrix whose rows sum to 1.
      mf <- data.frame(sample_id = clin$sample_id, frac3, check.names = FALSE)
      mf <- mf[, c("sample_id", "cp_epi", "cp_fibro", "cp_immune")]
      utils::write.csv(mf, file.path(EXT_DIR, "mixture_fractions.csv"), row.names = FALSE)
      log_msg("Fractions written: 01_data/external/mixture_fractions.csv")

      add_map("cp_epi / cp_fibro / cp_immune", "EpiDISH centEpiFibIC (RPC)",
              "Sum to 1; epithelial fraction also serves as the purity proxy")
      add_map("cp_b_lymph … cp_eosino", "EpiDISH centBloodSub × IC",
              "Immune subtypes scaled by IC; for descriptive/sensitivity analyses")
    }
  }

  # ---------------------------------------------------------------------------
  # 7. Write outputs
  # ---------------------------------------------------------------------------
  log_rule("Write outputs")
  # Fixed column order for easy manual verification
  front <- c("sample_id", "case", "cohort", "tss", "smoke_status",
             "pack_year", "pack_year_src", "pack_year_flag", "pack_year_raw",
             "years_since_quit", "age", "sex", "stage", "histology",
             "purity_absolute", "purity_proxy")
  front <- intersect(front, names(clin))
  clin <- clin[, c(front, setdiff(names(clin), front)), drop = FALSE]
  saveRDS(clin, f_clin_out)
  log_msg("Clinical: ", basename(f_clin_out), " (", nrow(clin), " x ", ncol(clin), ")")

  if (!is.null(beta)) {
    saveRDS(beta, f_beta_out)
    log_msg("Beta matrix: ", basename(f_beta_out),
            " (", nrow(beta), " × ", ncol(beta), ", ",
            sprintf("%.1f MB)", as.numeric(utils::object.size(beta)) / 1048576))
  } else {
    log_msg("Beta matrix not written (SKIP_MATRIX=1)")
  }

  utils::write.csv(ADM, file.path(RES_DIR, "s02_admission.csv"), row.names = FALSE)
  utils::write.csv(VMAP, file.path(RES_DIR, "s02_variable_map.csv"), row.names = FALSE)
  if (length(drop_list)) {
    dd <- do.call(rbind, drop_list)
    utils::write.csv(dd, file.path(RES_DIR, "s02_dropped.csv"), row.names = FALSE)
  }
  log_msg("Admission table: ", nrow(ADM), " rows ; provenance table: ", nrow(VMAP), " rows")

  # ---------------------------------------------------------------------------
  # 8. Wrap up
  # ---------------------------------------------------------------------------
  dump_session("S02")
  el <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
  log_rule(sprintf("S02 done in %.1f min", el))

  if (!SKIP_MATRIX) {
    log_msg("Next: S04_dose_model.R (reads beta_clean.rds + clinical_clean.rds)")
    log_msg("  Note: covars_usable() drops unavailable covariates (cp_basal/cp_ciliated/cp_endo,")
    log_msg("        purity); see the log for the covariates actually used. This is a design choice, not data corruption.")
  }
}
