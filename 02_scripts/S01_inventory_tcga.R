#!/usr/bin/env Rscript
# =============================================================================
# S01_inventory_tcga.R
# TCGA-LUAD / LUSC field inventory
# -----------------------------------------------------------------------------
# Why this step exists
#   Before writing any analysis code, three questions must be answered. These three numbers decide
#   whether the three degradation triggers in document 11 are hit, and whether Step3 is worth writing.
#   Before writing any analysis code, three questions must be answered. These
#   numbers decide whether the three degradation triggers in document 11 are
#   hit, and whether Step3 is worth writing at all.
#
#     Q1 How many tumour samples in the real data have BOTH methylation and a usable pack-year?
#        How many tumours have BOTH methylation and a usable pack-year?
#     Q2 Is pack-year given directly, or must it be derived from cigarettes/day x years?
#        Is pack-year given, or must it be derived?
#     Q3 If exact time since quit is unavailable, can we fall back to a ">15 years / <=15 years" dichotomy?
#        If exact time-since-quit is missing, is the >15y / <=15y dichotomy there?
#
# This is a read-only script
#   It changes no source file, touches no network and draws no conclusions. All output goes to
#   03_results/tcga_inventory/, which can be deleted and regenerated.
#   It touches no source file, goes nowhere near the network, and draws no
#   biological conclusion. Everything lands in 03_results/tcga_inventory/.
#
# Usage
#   Rscript 02_scripts/S01_inventory_tcga.R <TCGA data root>
#   or
#   TCGA_ROOT=/path/to/tcga Rscript 02_scripts/S01_inventory_tcga.R
#
#   Any root containing recursively landed clinical tables plus methylation beta files is recognised.
#   Three common layouts are supported:
#     a) GDC Data Portal layout (clinical.tsv / clinical.cart.*.tsv + one beta.txt per sample)
#     b) GDAC / Firehose layout (clinical_patient_luad.txt + *.clin.merged.txt)
#     c) Manually organised layout (filenames contain a TCGA barcode and clinical is tab-delimited)
#
# Out of scope
#   Does not replace gdc-client download validation; does not parse raw data below level 3.
#   This does not replace gdc-client integrity checks, and does not parse
#   anything below level-3 beta values.
# =============================================================================

options(stringsAsFactors = FALSE, warn = 1)

# -----------------------------------------------------------------------------
# 0. Minimal logging
# -----------------------------------------------------------------------------
say <- function(...) cat(paste0(..., collapse = ""), "\n", sep = "")
rule <- function(t) {
  cat("\n", strrep("=", 78), "\n", sep = "")
  cat(t, "\n")
  cat(strrep("=", 78), "\n", sep = "")
}
fmt_pct <- function(x) ifelse(is.na(x), "  NA ", sprintf("%5.1f%%", 100 * x))
fmt_n <- function(x) formatC(x, big.mark = ",", format = "d")

# -----------------------------------------------------------------------------
# 1. Arguments
# -----------------------------------------------------------------------------
argv <- commandArgs(trailingOnly = TRUE)
TCGA_ROOT <- Sys.getenv("TCGA_ROOT", unset = "")
if (!nzchar(TCGA_ROOT) && length(argv) >= 1L) TCGA_ROOT <- argv[[1]]

# If no path is given, try a few common landing spots; otherwise fall back to in-project external/tcga
if (!nzchar(TCGA_ROOT)) {
  cand <- c(
    file.path(getwd(), "01_data", "external", "tcga"),
    file.path(getwd(), "01_data", "raw", "tcga"),
    "D:/TCGA", "E:/TCGA", "C:/TCGA"
  )
  hit <- cand[dir.exists(cand)]
  TCGA_ROOT <- if (length(hit)) hit[[1]] else cand[[1]]
}

# Output directory: default under the project's 03_results; if not in a project, under the working directory
OUT_DIR <- Sys.getenv("TCGA_OUT", unset = "")
if (!nzchar(OUT_DIR)) {
  proj_res <- file.path(getwd(), "03_results", "tcga_inventory")
  OUT_DIR <- if (dir.exists(file.path(getwd(), "02_scripts"))) proj_res else
    file.path(getwd(), "tcga_inventory")
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PROJ_HINT <- if (dir.exists(file.path(getwd(), "02_scripts"))) getwd() else NA_character_

# -----------------------------------------------------------------------------
# 1b. Load the shared pack-year derivation rule
# -----------------------------------------------------------------------------
# ★ Why this script sources only this one file, not S00_config.R ★
#   S01 is designed as a self-contained script: base R only, so it runs on any machine with R via
#   `Rscript S01_inventory_tcga.R <root>`. S00_config.R would pull in a whole stack of project path
#   resolution, log files and dependency probing, turning this "read-only inventory" into something that
#   must live inside the project directory to run.
#   But the pack-year unit-check rule must not be copied: GDC cigarettes_per_day has a broken unit
#   (observed 0.008-13.15, real smokers 5-60 cigarettes/day), so the formula gives values ~10x too small
#   with no error. Two copies would eventually diverge, so the rule lives in lib_pack_year.R and is shared.
# S01 stays standalone (base R only), so it loads just the one shared file
# instead of the whole config. The rule itself must not be duplicated: a unit
# error in cig/day scales the primary exposure by ~10x without any error.
if (!"derive_pack_year" %in% ls(envir = globalenv())) {
  .lib_cands <- c(
    if (!is.na(PROJ_HINT)) file.path(PROJ_HINT, "02_scripts", "lib_pack_year.R"),
    file.path(getwd(), "lib_pack_year.R"),
    file.path(getwd(), "02_scripts", "lib_pack_year.R"))
  .lib_hit <- ""
  for (.p in .lib_cands) {
    if (!is.na(.p) && nzchar(.p) && isTRUE(tryCatch(file.exists(.p),
                                                    error = function(e) FALSE))) {
      .lib_hit <- .p; break
    }
  }
  if (!nzchar(.lib_hit)) {
    stop("Cannot locate lib_pack_year.R\n",
         "  Keep this file next to S01_inventory_tcga.R",
         call. = FALSE)
  }
  source(.lib_hit, encoding = "UTF-8")
  if (!exists("derive_pack_year", mode = "function"))
    stop("lib_pack_year.R did not define derive_pack_year() / lib did not define it", call. = FALSE)
}

rule("S01 TCGA field inventory")
say("Input root   : ", TCGA_ROOT,
    if (dir.exists(TCGA_ROOT)) "" else "   <<< NOT FOUND")
say("Output dir   : ", OUT_DIR)
say("R version    : ", R.version.string)
say("Started      : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

# -----------------------------------------------------------------------------
# 2. Small helpers
# -----------------------------------------------------------------------------
# TCGA encodes missingness in many ways; list them all at once or "missing" will be treated as a real value.
# TCGA encodes missingness in many ways; a complete list is essential, otherwise
# missing values are silently treated as real categories.
NA_TOKENS <- c(
  "", "--", "-", ".", "na", "n/a", "#n/a", "nan", "null", "none", "nil",
  "not reported", "not available", "unknown", "not applicable",
  "not evaluated", "not done", "no data", "missing",
  "[not available]", "[not applicable]", "[unknown]", "[not evaluated]",
  "[not reported]", "[discrepancy]", "'--", "\u2014"
)

clean_chr <- function(x) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% NA_TOKENS] <- NA_character_
  x
}

as_num <- function(x) suppressWarnings(as.numeric(clean_chr(x)))

# Column-name normalisation: GDC uses names such as "exposures.pack_years_smoked" with a section prefix;
# after normalising to lowercase with underscores, suffix matching handles both GDC and GDAC naming.
# Normalise names so both GDC ("exposures.x") and GDAC ("x") naming match.
norm_name <- function(x) {
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}

# Suffix matching: "exposures_pack_years_smoked" matches "pack_years_smoked",
# but "pack_years_smoked_x" must not falsely match "pack_years".
# Suffix matching avoids the false positives that grepl() would create.
match_cols <- function(nms, syns) {
  nn <- norm_name(nms)
  out <- integer(0)
  for (s in syns) {
    out <- c(out, which(nn == s | endsWith(nn, paste0("_", s))))
  }
  unique(out)
}

# A column may be claimed by only one field.
# This step is required: the "years_smoked" synonym suffix-matches
# "pack_years_smoked"; without exclusion, deriving pack-years would read a pack-year value
# as years smoked, and (cig/20)*pack_year would yield nonsense such as 20-90.
# This is not optional: the "years_smoked" synonym suffix-matches
# "pack_years_smoked". Without exclusion, the derived pack-year formula would
# read pack-years as smoking duration and output nonsense.
# Claim order runs from most to least specific; pack_year claims before years_smoked.
# Claim order runs from most to least specific; pack_year claims before
# years_smoked.
match_cols_claim <- function(nms, syn_list) {
  nn <- norm_name(nms)
  claimed <- integer(0)
  out <- vector("list", length(syn_list))
  names(out) <- names(syn_list)
  for (k in names(syn_list)) {
    hit <- integer(0)
    for (s in syn_list[[k]]) {
      hit <- c(hit, which(nn == s | endsWith(nn, paste0("_", s))))
    }
    hit <- setdiff(unique(hit), claimed)
    out[[k]] <- hit
    claimed <- c(claimed, hit)
  }
  out
}

# Coalesce synonymous columns row-wise: take the first non-missing value in each row
# Row-wise coalesce across synonymous columns.
coalesce_cols <- function(df, cols) {
  if (!length(cols)) return(rep(NA_character_, nrow(df)))
  if (length(cols) == 1L) return(clean_chr(df[[cols]]))
  m <- as.matrix(df[, cols, drop = FALSE])
  apply(m, 1L, function(r) {
    r <- r[!is.na(r) & nzchar(r)]
    if (!length(r)) NA_character_ else r[[1]]
  })
}

find_files <- function(root, pats) {
  if (!dir.exists(root)) return(character(0))
  all <- tryCatch(
    list.files(root, recursive = TRUE, full.names = TRUE),
    error = function(e) character(0)
  )
  if (!length(all)) return(character(0))
  b <- basename(all)
  hit <- rep(FALSE, length(all))
  for (p in pats) hit <- hit | grepl(p, b, ignore.case = TRUE, perl = TRUE)
  all[hit]
}

# Read tab/comma-delimited tables as character to prevent R from turning "--" into NA
# or "1" into TRUE. Convert explicitly by field afterwards.
# Read everything as character; convert per field later.
read_tab_any <- function(f) {
  d <- tryCatch(
    utils::read.delim(f, sep = "\t", quote = "", comment.char = "",
                      check.names = FALSE, colClasses = "character",
                      na.strings = NULL, fill = TRUE, blank.lines.skip = TRUE),
    error = function(e) NULL, warning = function(w) NULL
  )
  if (is.null(d) || ncol(d) < 2L) {
    d2 <- tryCatch(
      utils::read.csv(f, quote = "", comment.char = "", check.names = FALSE,
                      colClasses = "character", na.strings = NULL,
                      fill = TRUE),
      error = function(e) NULL, warning = function(w) NULL
    )
    if (!is.null(d2) && ncol(d2) >= 2L) d <- d2 else d <- NULL
  }
  if (is.null(d)) return(NULL)
  names(d) <- sub("^\ufeff", "", names(d))
  d[] <- lapply(d, clean_chr)
  d
}

# -----------------------------------------------------------------------------
# 3. TCGA barcode parsing
# -----------------------------------------------------------------------------
# A patient barcode has 12 characters (TCGA-XX-YYYY); the 4th block of a sample barcode is the sample type code.
# Tumours for analysis are 01/02/03/06 among 01-14; paired adjacent normal is 11.
# Patient barcode is 12 chars; the 4th block of a sample barcode is the sample
# type code. Tumours are 01/02/03/06; adjacent normal is 11.
SAMPLE_TYPE <- c(
  "01" = "primary solid tumour", "02" = "recurrent solid tumour",
  "03" = "primary blood derived cancer", "04" = "recurrent blood derived cancer",
  "05" = "additional new primary", "06" = "metastatic",
  "07" = "additional metastatic", "10" = "blood derived normal",
  "11" = "solid tissue normal", "12" = "buccal cell normal",
  "13" = "EBV immortalised normal", "14" = "bone marrow normal",
  "20" = "primary xenograft", "40" = "cell line"
)

# Returns data.frame(patient, sample_type), vectorised
parse_barcode <- function(v) {
  v2 <- toupper(gsub("[._]", "-", v))
  pat <- "TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}"
  patient <- rep(NA_character_, length(v2))
  m <- regexpr(pat, v2)
  ok <- m > 0
  patient[ok] <- regmatches(v2, m)
  sample_type <- rep(NA_character_, length(v2))
  pat2 <- "TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-([0-9]{2})"
  m2 <- regexec(pat2, v2)
  g2 <- regmatches(v2, m2)
  for (i in seq_along(g2)) {
    if (length(g2[[i]]) >= 2L) sample_type[[i]] <- g2[[i]][[2]]
  }
  data.frame(patient = patient, sample_type = sample_type,
             stringsAsFactors = FALSE)
}

# -----------------------------------------------------------------------------
# 4. Methylation platform detection
# -----------------------------------------------------------------------------
# This is no small matter here: 27K and 450K share only about 25,000 CpGs,
# so pooling them for genome-wide analysis effectively reduces 450K to 27K. Count them separately.
# This matters here: HM27 and HM450 share only ~25k CpGs, so pooling them
# would silently collapse a 450K analysis to 27K coverage. Count separately.
detect_platform <- function(f) {
  b <- tolower(basename(f))
  out <- rep("unknown", length(b))
  out[grepl("epic|850k|methylationepic", b)] <- "EPIC"
  out[grepl("hm450|450k|humanmethylation450|methylation450", b)] <- "HM450"
  out[grepl("hm27|27k|humanmethylation27|methylation27", b)] <- "HM27"
# Some landed filenames carry only the platform abbreviation, e.g. "..._HM450_HG19_M-...txt"
  out
}

# -----------------------------------------------------------------------------
# 5. Discover files
# -----------------------------------------------------------------------------
rule("1. File discovery")

CLIN_PAT <- c(
  "^clinical\\.tsv$", "^clinical\\.cart.*\\.tsv$",
  "clinical_patient.*\\.txt$", "national_clinical.*\\.tsv$",
  "\\.clin\\.merged\\.txt$", "^clinical\\.xml$", "clinical.*\\.xml$",
  "^luad_tcga.*\\.txt$", "^lusc_tcga.*\\.txt$"
)
METH_PAT <- c(
  "methylation", "level3betas", "sesame", "hm450", "hm27", "450k", "27k",
  "beta.*\\.txt$", "\\.beta$"
)
MANIFEST_PAT <- c("gdc_manifest.*\\.txt$", "manifest.*\\.txt$")

clin_files <- find_files(TCGA_ROOT, CLIN_PAT)
meth_files <- find_files(TCGA_ROOT, METH_PAT)
mani_files <- find_files(TCGA_ROOT, MANIFEST_PAT)

# Methylation files and the manifest may be double-counted (the manifest also contains "methylation"); remove duplicates
mani_files <- setdiff(mani_files, meth_files)
meth_files <- setdiff(meth_files, c(clin_files, mani_files))

say("Clinical candidates        : ", length(clin_files))
say("Methylation candidates     : ", length(meth_files))
say("Manifest candidates        : ", length(mani_files))

if (!length(clin_files) && !length(meth_files)) {
  rule("Nothing recognised")
  say("No clinical table and no methylation beta file were found under the root.")
  say("No clinical table and no methylation beta file were found under the root.")
  say("")
  say("Please check the following:")
  say("  1) Was the correct root given? Current value: ", TCGA_ROOT)
  say("  2) Are the data still in the gdc-client download directory (UUID-named, not unpacked)?")
  say("     Files still named by UUID have no TCGA barcode and cannot be mapped;")
  say("     either download with --no-segment-files and keep original filenames,")
  say("     or map UUID -> barcode via the manifest.")
  say("  3) Minimum required set:")
  say("     - clinical.tsv or clinical_patient_luad/lusc.txt")
  say("     - one *_methylation_array.sesame.level3betas.txt per sample (or an HM450 beta txt)")
  writeLines(
    c("status: no_data",
      paste("root:", TCGA_ROOT),
      paste("time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))),
    file.path(OUT_DIR, "summary_status.txt")
  )
  say("")
  say("No tables were generated; exit code 0 (this means no data, not an error).")
  quit(save = "no", status = 0)
}

# -----------------------------------------------------------------------------
# 6. Read the clinical table
# -----------------------------------------------------------------------------
rule("2. Clinical table")

read_all <- function(files) {
  out <- list()
  for (f in files) {
    d <- read_tab_any(f)
    if (is.null(d) || !ncol(d)) {
      say("  Skipped (unreadable): ", basename(f))
      next
    }
    out[[f]] <- d
    say(sprintf("  %-58s %6d rows x %4d cols", substr(basename(f), 1, 58),
                nrow(d), ncol(d)))
  }
  out
}

clin_tabs <- read_all(clin_files)

# Primary table = most columns, ties broken by more rows
# Primary table = most columns, ties broken by more rows.
clin_df <- NULL; clin_src <- NA_character_
if (length(clin_tabs)) {
  score <- vapply(clin_tabs, function(d) ncol(d) * 1e6 + nrow(d), numeric(1))
  best <- names(clin_tabs)[which.max(score)]
  clin_df <- clin_tabs[[best]]
  clin_src <- best
  say("Primary table: ", basename(best))
}

# --- XML fallback: GDAC per-patient xml ---------------------------------------
# Use this only when no usable table exists: one xml may contain one patient or all of them.
# Fallback only: a single xml may hold one patient or all of them.
if (is.null(clin_df)) {
  xmls <- clin_files[grepl("\\.xml$", clin_files, ignore.case = TRUE)]
  if (length(xmls)) {
    say("Trying XML fallback: ", length(xmls), " files")
    xmls <- utils::head(xmls, 8000L)
    rows <- list()
    for (f in xmls) {
      txt <- tryCatch(paste(readLines(f, warn = FALSE), collapse = "\n"),
                      error = function(e) "")
      if (!nzchar(txt)) next
      # Split into blocks at <patient>, supporting both one-patient-per-file and multi-patient files
      blocks <- strsplit(txt, "(?=<patient)", perl = TRUE)[[1]]
      blocks <- blocks[grepl("^<patient", blocks)]
      for (b in blocks) {
        g <- function(tag) {
          m <- regmatches(b, regexpr(paste0("<", tag, "[^>]*>([^<]*)</", tag, ">"),
                                     b, ignore.case = TRUE, perl = TRUE))
          if (!length(m)) return(NA_character_)
          sub(paste0("^<", tag, "[^>]*>|</", tag, ">$"), "", m, ignore.case = TRUE)
        }
        bc <- regmatches(b, regexpr("bcr_patient_barcode=\"[^\"]+\"", b))
        bc <- if (length(bc)) sub(".*=\"|\"", "", bc) else g("bcr_patient_barcode")
        rows[[length(rows) + 1L]] <- data.frame(
          bcr_patient_barcode = bc,
          tobacco_smoking_history = g("tobacco_smoking_history"),
          pack_years_smoked = g("pack_years_smoked"),
          cigarettes_per_day = g("cigarettes_per_day"),
          years_smoked = g("years_smoked"),
          age_at_initial_pathologic_diagnosis = g("age_at_initial_pathologic_diagnosis"),
          stringsAsFactors = FALSE
        )
      }
    }
    if (length(rows)) {
      clin_df <- do.call(rbind, rows)
      clin_src <- "XML fallback"
      say("XML parsed: ", nrow(clin_df), " records")
    }
  }
}

if (is.null(clin_df)) {
  rule("Clinical table unavailable")
  say("Found clinical files but could not parse them. Check the delimiter (should be a tab).")
  say("Found clinical files but could not parse them. Check the delimiter.")
  quit(save = "no", status = 0)
}

# -----------------------------------------------------------------------------
# 7. Locate smoking-related fields
# -----------------------------------------------------------------------------
rule("3. Smoking fields")

# Synonyms are ordered from most specific to broadest; suffix matching prevents them from overriding each other.
# Synonyms are suffix-matched, so both GDC and GDAC spellings are caught.
FLD <- list(
  smoke_code   = c("tobacco_smoking_history", "tobacco_smoking_history_indicator",
                   "smoking_history", "smoking_status", "cigarette_smoking_status"),
  pack_year    = c("pack_years_smoked", "number_pack_years_smoked",
                   "pack_years", "packyear", "pack_years_total"),
  cig_day      = c("cigarettes_per_day", "cigarettes_per_day_value",
                   "cigs_per_day", "cigarettes_day", "number_cigarettes_per_day"),
  years_smoked = c("years_smoked", "exposure_duration_years",
                   "smoking_duration_years", "duration_of_smoking",
                   "years_of_smoking"),
  onset_year   = c("tobacco_smoking_onset_year", "year_started_smoking",
                   "smoking_onset_year", "year_of_smoking_onset"),
  quit_year    = c("tobacco_smoking_quit_year", "year_stopped_smoking",
                   "smoking_quit_year", "year_quit_smoking",
                   "year_of_smoking_cessation"),
  diag_year    = c("year_of_initial_pathologic_diagnosis", "diagnosis_year",
                   "initial_pathologic_diagnosis_year", "year_of_diagnosis"),
  age_dx       = c("age_at_initial_pathologic_diagnosis", "age_at_diagnosis",
                   "age_at_index", "days_to_birth", "age_at_demographic")
)

cols <- match_cols_claim(names(clin_df), FLD)

for (k in names(cols)) {
  if (length(cols[[k]])) {
    say(sprintf("  %-12s -> %s", k, paste(names(clin_df)[cols[[k]]], collapse = " | ")))
  } else {
    say(sprintf("  %-12s -> absent", k))
  }
}

# Case ID column: prefer a column whose values start with TCGA
# Case ID column: prefer the one whose values start with TCGA.
ID_SYNS <- c("case_submitter_id", "submitter_id", "bcr_patient_barcode",
             "patient_barcode", "patient_id", "case_id")
id_cand <- names(clin_df)[match_cols(names(clin_df), ID_SYNS)]
id_col <- NA_character_
if (length(id_cand)) {
  sc <- vapply(id_cand, function(c) mean(grepl("^TCGA", clean_chr(clin_df[[c]]))), numeric(1))
  id_col <- id_cand[which.max(sc)]
}
if (is.na(id_col)) {
  rule("No case barcode column")
  say("The clinical table has no recognisable TCGA barcode column; clinical and methylation cannot be linked.")
  say("Column candidates: ", paste(utils::head(names(clin_df), 20), collapse = ", "))
  quit(save = "no", status = 0)
}
say("  Case ID column : ", id_col)

# -----------------------------------------------------------------------------
# 8. Aggregate to one row per case
# -----------------------------------------------------------------------------
# A clinical table may contain several rows per case (multiple diagnoses or exposure records). When the same
# field has conflicting values, count one conflict -- that is itself a data-quality signal to report.
# A case may appear on several rows; conflicting values are counted and
# reported, because that is a data-quality signal worth seeing.
raw_id <- clean_chr(clin_df[[id_col]])
pc <- parse_barcode(raw_id)
case <- ifelse(!is.na(pc$patient), pc$patient, raw_id)
keep <- !is.na(case) & nzchar(case)
clin_df <- clin_df[keep, , drop = FALSE]
case <- case[keep]

say("  Raw rows           : ", fmt_n(nrow(clin_df)))
say("  Unique cases       : ", fmt_n(length(unique(case))))

agg <- function(v) {
  sp <- split(v, case)
  first <- vapply(sp, function(z) { z <- z[!is.na(z) & nzchar(z)]
                                     if (!length(z)) NA_character_ else z[[1]] },
                  character(1))
  ncon <- vapply(sp, function(z) length(unique(z[!is.na(z) & nzchar(z)])), integer(1))
  list(first = first, ncon = ncon)
}

field_vec <- function(key) {
  cc <- cols[[key]]
  if (!length(cc)) {
    return(list(first = stats::setNames(rep(NA_character_, length(unique(case))),
                                        unique(case)),
                ncon = stats::setNames(rep(0L, length(unique(case))), unique(case))))
  }
  agg(coalesce_cols(clin_df, cc))
}

F <- lapply(names(FLD), field_vec)
names(F) <- names(FLD)
case_tab <- data.frame(case = names(F$smoke_code$first), stringsAsFactors = FALSE)
for (k in names(F)) case_tab[[k]] <- unname(F[[k]]$first)

# Conflict counts are a data-quality signal; only count fields that actually exist
conf_rows <- lapply(names(F), function(k) {
  if (!length(cols[[k]])) return(NULL)
  data.frame(field = k, n_multivalue = sum(F[[k]]$ncon > 1L),
             stringsAsFactors = FALSE)
})
conf_tab <- do.call(rbind, conf_rows)

# -----------------------------------------------------------------------------
# 9. Derive smoking variables
# -----------------------------------------------------------------------------
# --- 9.1 Three-group smoking status --------------------------------------------
# CDC / TCGA tobacco_smoking_history coding:
#   1 lifelong non-smoker, 2 current smoker,
#   3 reformed >15y, 4 reformed <=15y, 5 reformed duration unspecified,
#   6 current status unknown, 7 unknown, 8 not documented
# Order matters: the text must be checked for "reformed" before "current" -- "Current reformed smoker"
# contains "current", so reversing the order would classify every quitter as a current smoker.
# Order matters: "Current reformed smoker" contains "current"; checking
# "current" first would misclassify every quitter as a current smoker.
map_smoke <- function(x) {
  x <- clean_chr(x)
  out <- rep(NA_character_, length(x))
  nm <- suppressWarnings(as.numeric(x))
  nm[is.na(nm)] <- -1
  out[which(nm == 1)] <- "never"
  out[which(nm == 2)] <- "current"
  out[which(nm %in% c(3, 4, 5))] <- "former"
  out[which(nm %in% c(6, 7, 8))] <- "unknown"

  tx <- ifelse(is.na(x), "", tolower(x))
  free <- is.na(out) & nzchar(tx)
  out[which(free & grepl("reform|former|quit|ex-?smoker|previous|ceased", tx))] <- "former"
  free <- is.na(out) & nzchar(tx)
  out[which(free & grepl("current", tx))] <- "current"
  free <- is.na(out) & nzchar(tx)
  out[which(free & grepl("never|lifelong|non-?smoker|non smoker", tx))] <- "never"
  out
}

case_tab$smoke_group <- map_smoke(case_tab$smoke_code)

# --- 9.2 pack-year: recorded value first; derivation must pass the unit check -------
# The rule lives in S00_config.R::derive_pack_year(); S02 calls the same copy when cleaning real data,
# avoiding divergence between two implementations. A duplicated copy had once skewed the primary exposure
# by ~10x through a cig/day unit error, silently (GDC cigarettes_per_day range 0.008-13.15, not cigarettes/day).
# The rule lives in S00_config.R::derive_pack_year() so S01 and S02 share one
# implementation. A duplicated copy had already started to diverge, and a unit
# error in cig/day scales the primary exposure by ~10x without any error.
d_py <- derive_pack_year(
  py_direct = as_num(case_tab$pack_year),
  cig       = as_num(case_tab$cig_day),
  yrs       = as_num(case_tab$years_smoked),
  case_ids  = case_tab$case,
  say       = say
)
py_direct    <- d_py$py_direct
dry          <- d_py$dry
py_num       <- d_py$py_num
py_src       <- d_py$py_src
i_py_rej     <- d_py$i_rej
n_pair       <- d_py$n_pair
med_ratio    <- d_py$med_ratio
derive_state <- d_py$state

# Key step: a never smoker's pack-year is 0 by definition, not missing.
# Treating them as missing removes the zero anchor of the dose model and makes Step3 meaningless --
# and the error is silent: it simply halves the analysable n and looks like bad data.
# Never smokers have pack-year = 0 BY DEFINITION, not a missing value. Treating
# them as missing deletes the zero anchor of the dose model, and the error is
# silent: it simply halves the analysable n and looks like bad data.
i_never_zero <- !is.na(case_tab$smoke_group) & case_tab$smoke_group == "never" & is.na(py_num)
py_num[i_never_zero] <- 0
py_src[i_never_zero] <- "never_zero"
n_never_zero <- sum(i_never_zero)

case_tab$pack_year_num <- py_num
case_tab$pack_year_src <- py_src
# Implausible values are flagged, not dropped -- dropping them makes availability look better than it is
# Absurd values are flagged, not dropped: dropping them inflates availability.
case_tab$pack_year_flag <- ifelse(
  is.na(case_tab$pack_year_num), "missing",
  ifelse(case_tab$pack_year_num < 0 | case_tab$pack_year_num > 200, "implausible", "ok")
)
# pack-year = 0 in a current/former smoker is a data contradiction (not true zero exposure); report separately
i_susp <- !is.na(case_tab$smoke_group) & case_tab$smoke_group %in% c("former", "current") &
  !is.na(case_tab$pack_year_num) & case_tab$pack_year_num == 0 & case_tab$pack_year_src == "direct"
if (any(i_susp)) {
  say("  !! ", sum(i_susp), " current/former smokers with recorded pack-year = 0; possible recording contradiction, flagged / ",
      "recorded as 0 but smoking status says otherwise")
  case_tab$pack_year_flag[i_susp] <- "implausible"
}

# --- 9.3 Age (in years) ----------------------------------------------------------
# Must be computed before quit-years, since quit-years is validated against age.
# Computed before quit-years because quit-years is validated against it.
age_raw <- as_num(case_tab$age_dx)
age_y <- age_raw
if (length(age_y) && any(!is.na(age_y))) {
  if (any(age_y < 0, na.rm = TRUE)) age_y <- abs(age_y)   # days_to_birth is negative
  md <- stats::median(age_y, na.rm = TRUE)
  if (!is.na(md) && md > 150) age_y <- age_y / 365.25     # days -> years
}
case_tab$age_years <- age_y

# --- 9.4 Time since quit: precise / coarse bin / unavailable ----------------------
# Precise value = diagnosis year - quit year; cannot be recovered when diagnosis year is missing.
# Coarse bin = code 3 (>15 years) / code 4 (<=15 years); code 5 means "not stated".
# The three levels must be reported separately because H2 needs a ">10 years quit" subgroup,
# Three levels are reported separately because H2 needs a ">10 years quit"
# subgroup, and the coarse dichotomy only approximates it.
qy <- as_num(case_tab$quit_year)
dy <- as_num(case_tab$diag_year)
qyrs <- ifelse(!is.na(qy) & !is.na(dy) & dy >= qy, dy - qy, NA_real_)

# Sanity check: time since quit cannot exceed age and cannot be negative.
# Both errors are common in real data -- quit_year recorded as 1900, before birth, or from a source
# inconsistent with diagnosis year. Without checking, a 90-year quit interval would enter the H2
# subgroup as a precise value, and that subgroup is the crux of the whole paper.
# Guard against impossible values: quitting cannot postdate the patient's age,
# and cannot be negative. These errors are common in real registries; without
# this check a 90-year quit interval enters the H2 subgroup silently.
qyrs_bad <- !is.na(qyrs) & (qyrs < 0 | (!is.na(case_tab$age_years) & qyrs > case_tab$age_years))
n_qy_bad <- sum(qyrs_bad)
if (n_qy_bad > 0) {
  say("  !! ", n_qy_bad, " cases with impossible time since quit (>age or <0), set to NA and reverted to the coarse stratum / ",
      "impossible values set to NA, falls back to the coarse stratum")
  say("     Affected cases: ", paste(utils::head(case_tab$case[qyrs_bad], 8),
                                            collapse = ", "))
}
qyrs[qyrs_bad] <- NA_real_
case_tab$quit_years <- qyrs

code <- suppressWarnings(as.numeric(clean_chr(case_tab$smoke_code)))
code[is.na(code)] <- -1
case_tab$quit_stratum <- ifelse(
  !is.na(case_tab$quit_years), "precise",
  ifelse(code == 3, "gt15y",
  ifelse(code == 4, "le15y",
  ifelse(code == 5, "unspecified", "unavailable")))
)
case_tab$quit_years_est <- ifelse(!is.na(case_tab$quit_years), case_tab$quit_years,
                            ifelse(code == 3, 20,      # >15y: use 20 as a placeholder estimate
                            ifelse(code == 4, 8, NA))) # <=15y: use 8
# Note: quit_years_est is a coarse bin representative and must not enter a continuous model
# quit_years_est is a coarse bin representative and must NOT enter a
# continuous model.

# -----------------------------------------------------------------------------
# 10. Table A: file inventory
# -----------------------------------------------------------------------------
rule("4. Building tables")

fA <- data.frame(
  item = c("clinical_files", "clinical_primary_file", "clinical_rows",
           "clinical_unique_cases", "methylation_files", "manifest_files",
           "root", "scan_time"),
  value = c(length(clin_files), basename(clin_src), nrow(clin_df),
            length(unique(case)), length(meth_files), length(mani_files),
            TCGA_ROOT, format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  stringsAsFactors = FALSE
)
utils::write.csv(fA, file.path(OUT_DIR, "A_file_inventory.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 11. Table B: field availability
# -----------------------------------------------------------------------------
# The denominator of availability is the number of unique cases. This column is the heart of the inventory:
# it tells you directly how many samples pack-year can cover.
# The denominator is unique cases. This column is the heart of the inventory.
avail <- function(v) {
  v <- clean_chr(v)
  c(n_present = sum(!is.na(v) & nzchar(v)), pct = mean(!is.na(v) & nzchar(v)))
}
rowsB <- list()
for (k in names(FLD)) {
  a <- avail(case_tab[[k]])
  rowsB[[length(rowsB) + 1L]] <- data.frame(
    field = k,
    columns_found = if (length(cols[[k]])) paste(names(clin_df)[cols[[k]]], collapse = " | ") else "",
    n_present = a[["n_present"]], pct_present = a[["pct"]],
    n_multivalue = if (!is.null(conf_tab)) {
      z <- conf_tab$n_multivalue[conf_tab$field == k]; if (length(z)) z[[1]] else NA_integer_
    } else NA_integer_,
    stringsAsFactors = FALSE
  )
}
# Availability of derived variables is listed separately, since those are what actually enter the model
extra <- list(
  c("pack_year_usable",   sum(case_tab$pack_year_flag == "ok"), mean(case_tab$pack_year_flag == "ok")),
  c("pack_year_direct",   sum(case_tab$pack_year_src == "direct"), mean(case_tab$pack_year_src == "direct")),
  c("pack_year_derived",  sum(case_tab$pack_year_src == "derived"), mean(case_tab$pack_year_src == "derived")),
# Derivations that failed the unit check are listed separately: their missingness is not "not recorded",
# but "recorded but not trustworthy". Mixing the two would mislead the data-quality assessment.
  c("pack_year_derived_unverified", sum(case_tab$pack_year_src == "derived_unverified"),
    mean(case_tab$pack_year_src == "derived_unverified")),
  c("pack_year_derived_rejected", sum(case_tab$pack_year_src == "derived_rejected"),
    mean(case_tab$pack_year_src == "derived_rejected")),
  c("pack_year_never_zero", sum(case_tab$pack_year_src == "never_zero"),
    mean(case_tab$pack_year_src == "never_zero")),
  c("pack_year_missing",  sum(case_tab$pack_year_flag == "missing"), mean(case_tab$pack_year_flag == "missing")),
  c("pack_year_implausible", sum(case_tab$pack_year_flag == "implausible"), mean(case_tab$pack_year_flag == "implausible")),
  c("quit_years_precise", sum(case_tab$quit_stratum == "precise"), mean(case_tab$quit_stratum == "precise")),
  c("quit_years_coarse",  sum(case_tab$quit_stratum %in% c("gt15y", "le15y")),
    mean(case_tab$quit_stratum %in% c("gt15y", "le15y"))),
  c("quit_years_implausible", n_qy_bad, n_qy_bad / nrow(case_tab)),
  c("quit_unavailable",   sum(case_tab$quit_stratum == "unavailable"),
    mean(case_tab$quit_stratum == "unavailable")),
  c("platform_undetermined", sum(case_tab$platform_state == "undetermined", na.rm = TRUE),
    mean(case_tab$platform_state == "undetermined", na.rm = TRUE)),
  c("smoke_group_known",  sum(!is.na(case_tab$smoke_group)), mean(!is.na(case_tab$smoke_group))),
  c("age_available",      sum(!is.na(case_tab$age_years)), mean(!is.na(case_tab$age_years)))
)
for (e in extra) {
  rowsB[[length(rowsB) + 1L]] <- data.frame(
    field = paste0("(", e[[1]], ")"), columns_found = "derived",
    n_present = as.integer(e[[2]]), pct_present = as.numeric(e[[3]]),
    n_multivalue = NA_integer_, stringsAsFactors = FALSE
  )
}
fB <- do.call(rbind, rowsB)
fB$pct_present <- round(fB$pct_present, 4)
utils::write.csv(fB, file.path(OUT_DIR, "B_field_availability.csv"), row.names = FALSE)

say("Field availability (denominator = ", fmt_n(nrow(case_tab)), " cases)")
for (i in seq_len(nrow(fB))) {
  say(sprintf("  %-24s %8s  %s", fB$field[i], fmt_n(fB$n_present[i]),
              fmt_pct(fB$pct_present[i])))
}

# -----------------------------------------------------------------------------
# 12. Table C: platform distribution
# -----------------------------------------------------------------------------
# 27K and 450K must be counted separately; pooling them overstates the usable n.
# HM27 and HM450 are counted separately; pooling them overstates the n.
bc <- parse_barcode(basename(meth_files))
meth <- data.frame(
  file = meth_files,
  file_base = basename(meth_files),
  platform = detect_platform(meth_files),
  patient = bc$patient,
  sample_type_code = bc$sample_type,
  stringsAsFactors = FALSE
)
meth$sample_type <- ifelse(is.na(meth$sample_type_code), NA_character_,
                           unname(SAMPLE_TYPE[meth$sample_type_code]))
meth$is_tumour <- !is.na(meth$sample_type_code) &
  meth$sample_type_code %in% c("01", "02", "03", "05", "06", "07")

say("")
say("Methylation files: ", fmt_n(nrow(meth)),
    ", with a parsable barcode: ", fmt_n(sum(!is.na(meth$patient))))

if (nrow(meth)) {
  fC <- as.data.frame(table(platform = meth$platform,
                            sample_type = ifelse(is.na(meth$sample_type), "unparsed",
                                                 meth$sample_type)),
                      stringsAsFactors = FALSE)
  names(fC)[3] <- "n_files"
  # Zero-count combinations are omitted: a row like "HM27 / solid tissue normal / 0" looks like data
  # was present but failed to load, when in fact none exists. Keep only combinations with files.
  # Zero-count combinations are dropped: a row reading "HM27 / normal / 0" looks
  # like data failed to load, when in fact none exists.
  fC <- fC[fC$n_files > 0, , drop = FALSE]
  # Add one total row per platform so n can be read at a glance
  tot <- aggregate(n_files ~ platform, data = fC, FUN = sum)
  tot$sample_type <- "ALL"
  fC <- rbind(fC, tot[, names(fC)])

  # Tumour case counts (cases, not files): one patient may have several aliquots.
  # This column is written only on the ALL row, to avoid being misread on detail rows as "cases of this sample type".
  # Tumour case counts, not file counts; written only on the ALL row so it is not
  # misread as "cases of this sample type".
  pt <- unique(meth[!is.na(meth$patient) & meth$is_tumour, c("platform", "patient")])
  pt_tab <- as.data.frame(table(platform = pt$platform), stringsAsFactors = FALSE)
  names(pt_tab)[2] <- "n_tumour_cases"
  fC$n_tumour_cases <- NA_integer_
  i_all <- fC$sample_type == "ALL"
  fC$n_tumour_cases[i_all] <- pt_tab$n_tumour_cases[match(fC$platform[i_all],
                                                          pt_tab$platform)]
  fC <- fC[order(fC$platform, fC$sample_type), ]
} else {
  fC <- data.frame(platform = character(0), sample_type = character(0),
                   n_files = integer(0), n_tumour_cases = integer(0))
}
utils::write.csv(fC, file.path(OUT_DIR, "C_platform_distribution.csv"), row.names = FALSE)

say("Platform x sample type:")
if (nrow(fC)) {
  for (i in seq_len(nrow(fC))) {
    say(sprintf("  %-8s %-28s files %6s   tumour cases %6s",
                fC$platform[i], fC$sample_type[i],
                fmt_n(fC$n_files[i]),
                ifelse(is.na(fC$n_tumour_cases[i]), "-", fmt_n(fC$n_tumour_cases[i]))))
  }
  n_unk <- sum(meth$platform == "unknown")
  if (n_unk > 0) {
    say("  !! ", fmt_n(n_unk), " files have a platform that cannot be determined from the filename;",
        "please check manually, or use original filenames containing HM450/HM27/EPIC.")
    say("     ", fmt_n(n_unk), " files have an undetectable platform; check filenames.")
  }
}

# -----------------------------------------------------------------------------
# 13. Table D: can the three groups be formed
# -----------------------------------------------------------------------------
# This step truly joins clinical and methylation: only tumour cases present in BOTH methylation and
# clinical with a smoking status are counted. This is the real starting point for Step3, more important
# Only tumours that appear in BOTH methylation and clinical count. This is the
# true starting n for Step3.
# -----------------------------------------------------------------------------
rule("5. Can the three groups be formed")

case_tab$has_meth_tumour <- case_tab$case %in% meth$patient[meth$is_tumour]
case_tab$meth_platforms <- vapply(case_tab$case, function(cid) {
  p <- unique(meth$platform[meth$patient == cid & meth$is_tumour])
  if (!length(p)) NA_character_ else paste(sort(p), collapse = "+")
}, character(1))
case_tab$n_meth_tumour_files <- vapply(case_tab$case, function(cid)
  sum(meth$patient == cid & meth$is_tumour), integer(1))

# Platform stratification: 27K cannot be pooled with 450K, so "usable platform" means HM450 or EPIC.
# HM27 cannot be pooled with HM450, so "usable platform" = HM450 or EPIC.
#
# But "platform undetectable" must not be equated with "unusable": real filenames often lack platform
# information, and marking all such cases FALSE would drive n to zero, making good data look dead.
# Therefore three-valued logic is used:
#   usable        = at least one platform is HM450/EPIC
#   hm27_only     = only 27K, definitely unusable for a 450K analysis
#   undetermined  = platform cannot be read from the filename; needs manual check (excluded from the lower bound, included in the upper)
# "Platform undetectable" is NOT the same as "unusable". Collapsing the two
# would drive n to zero and make a naming problem look like dead data.
case_tab$platform_state <- ifelse(
  is.na(case_tab$meth_platforms), NA_character_,
  ifelse(grepl("HM450|EPIC", case_tab$meth_platforms), "usable",
  ifelse(grepl("HM27", case_tab$meth_platforms), "hm27_only", "undetermined")))
case_tab$platform_usable <- !is.na(case_tab$platform_state) &
  case_tab$platform_state == "usable"

grp_levels <- c("never", "former", "current", "unknown", "NA")
grp <- ifelse(is.na(case_tab$smoke_group), "NA", case_tab$smoke_group)
grp[!grp %in% c("never", "former", "current") & grp != "NA"] <- "unknown"

# Restrictions are tightened progressively; reading column by column shows where n drops.
# The last row is the upper bound (undetermined platforms also counted as usable), the second-to-last the
# lower bound. Read together: a wide gap means the bottleneck is missing platform metadata, not sample size.
# Restrictions run from loose to strict. The last row is an upper bound (treating
# undetermined platforms as usable), the second-to-last the lower bound. A wide
# gap means the bottleneck is platform metadata, not sample size.
lvl <- list(
  all_cases                    = rep(TRUE, nrow(case_tab)),
  has_meth_tumour              = case_tab$has_meth_tumour,
  platform_usable_only         = case_tab$has_meth_tumour & case_tab$platform_usable,
  with_pack_year               = case_tab$has_meth_tumour & case_tab$platform_usable &
    case_tab$pack_year_flag == "ok",
  with_pack_year_incl_undet    = case_tab$has_meth_tumour &
    (case_tab$platform_usable | case_tab$platform_state == "undetermined") &
    case_tab$pack_year_flag == "ok"
)
fD <- do.call(rbind, lapply(names(lvl), function(nm) {
  k <- lvl[[nm]]
  tb <- table(factor(grp[k], levels = grp_levels))
  data.frame(level = nm,
             never = as.integer(tb[["never"]]),
             former = as.integer(tb[["former"]]),
             current = as.integer(tb[["current"]]),
             unknown = as.integer(tb[["unknown"]]),
             missing = as.integer(tb[["NA"]]),
             n_total = sum(k),
             stringsAsFactors = FALSE)
}))
fD$n_three_groups <- fD$never + fD$former + fD$current
utils::write.csv(fD, file.path(OUT_DIR, "D_smoking_groups.csv"), row.names = FALSE)

say("Restrictions, lower to upper bound:")
say(sprintf("  %-28s %7s %7s %8s %8s %8s   %8s",
            "level", "never", "former", "current", "unknown", "missing", "total"))
for (i in seq_len(nrow(fD))) {
  say(sprintf("  %-28s %7s %7s %8s %8s %8s   %8s",
              fD$level[i], fmt_n(fD$never[i]), fmt_n(fD$former[i]),
              fmt_n(fD$current[i]), fmt_n(fD$unknown[i]), fmt_n(fD$missing[i]),
              fmt_n(fD$n_total[i])))
}

n_final <- fD$n_total[fD$level == "with_pack_year"]
n_upper <- fD$n_total[fD$level == "with_pack_year_incl_undet"]
n_undet <- sum(case_tab$platform_state == "undetermined", na.rm = TRUE)
say("")
say(">>> Analysable n for Step3: ", fmt_n(n_final),
    " (lower bound)   upper bound: ", fmt_n(n_upper))
if (n_upper > n_final) {
  say("    Difference ", fmt_n(n_upper - n_final),
      " cases come from undetermined platforms.")
  say("    This is a metadata gap, not a sample shortage; confirming the platform would lift n to ", fmt_n(n_upper), ".")
  say("    This is a metadata gap, not a sample shortage; confirming the platform")
  say("    would lift n to ", fmt_n(n_upper), ".")
}

# -----------------------------------------------------------------------------
# 14. Table E: per-sample analysis-ready table
# -----------------------------------------------------------------------------
# This table is read directly by downstream scripts: one row per tumour case with platform, group, pack-year
# and quit stratum. Downstream code need not parse the clinical table again.
# One row per tumour case, ready to be joined by downstream scripts.
ready <- case_tab[case_tab$has_meth_tumour, , drop = FALSE]
fE <- data.frame(
  case = ready$case,
  platforms = ready$meth_platforms,
  platform_usable = ready$platform_usable,
  n_tumour_files = ready$n_meth_tumour_files,
  smoke_group = ready$smoke_group,
  pack_year = round(ready$pack_year_num, 2),
  pack_year_src = ready$pack_year_src,
  pack_year_flag = ready$pack_year_flag,
  cig_per_day = as_num(ready$cig_day),
  years_smoked = as_num(ready$years_smoked),
  quit_stratum = ready$quit_stratum,
  quit_years = ready$quit_years,
  age_years = round(ready$age_years, 1),
  stringsAsFactors = FALSE
)
fE <- fE[order(fE$platform_usable, fE$smoke_group, fE$pack_year, decreasing = TRUE,
               na.last = TRUE), ]
utils::write.csv(fE, file.path(OUT_DIR, "E_analysis_ready_samples.csv"), row.names = FALSE)

# Keep all cases (including those without methylation) to check for paired adjacent normals
utils::write.csv(case_tab[, c("case", "smoke_group", "smoke_code", "pack_year_num",
                              "pack_year_src", "pack_year_flag", "quit_stratum",
                              "quit_years", "age_years", "has_meth_tumour",
                              "meth_platforms")],
                 file.path(OUT_DIR, "E_all_cases.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 15. Table F: degradation triggers
# -----------------------------------------------------------------------------
# Rules are copied verbatim from document 11; change the document, not this script.
# Rules are copied verbatim from document 11. Changing a rule means changing
# the document, not this script.
# -----------------------------------------------------------------------------
rule("6. Degradation triggers")

pct_py_ok   <- if (nrow(case_tab)) mean(case_tab$pack_year_flag == "ok") else NA_real_
pct_py_miss <- if (nrow(case_tab)) mean(case_tab$pack_year_flag == "missing") else NA_real_
pct_quit_precise <- if (nrow(case_tab)) mean(case_tab$quit_stratum == "precise") else NA_real_
pct_quit_any <- if (nrow(case_tab)) mean(case_tab$quit_stratum != "unavailable") else NA_real_
# Former count uses the upper-bound scope; the lower bound can read zero purely because the platform was undetermined.
# Former count uses the upper-bound scope; the lower bound can read zero purely
# because the platform was undetermined.
n_former <- sum(grp[lvl$with_pack_year_incl_undet] == "former")

# Trigger 1: time since quit unavailable (hit when precise <10% and coarse stratum also <50%)
t1_hit <- if (is.na(pct_quit_precise)) NA else (pct_quit_precise < 0.10 && pct_quit_any < 0.50)
# Trigger 2: pack-year missingness > 40%
t2_hit <- if (is.na(pct_py_miss)) NA else pct_py_miss > 0.40
# Trigger 3: H1 breakpoint CI > 25 or true locking < 20% -- only known after Step3/Step5
t3_hit <- NA

fF <- data.frame(
  trigger = c("T1_time_since_quit", "T2_packyear_missing", "T3_h1_ci_or_locked_share"),
  rule = c("Precise quit-years availability <10% and coarse stratum (<50%) also lacking -> triggered",
           "Pack-year missingness >40% -> triggered",
           "Breakpoint bootstrap CI width >25 pack-years or true-locking fraction <20% -> triggered"),
  observed = c(sprintf("Precise %.1f%%, coarse %.1f%%",
                       100 * pct_quit_precise, 100 * pct_quit_any),
               sprintf("Missing %.1f%% (available %.1f%%)",
                       100 * pct_py_miss, 100 * pct_py_ok),
               "Pending; requires S04/S05"),
  hit = c(if (is.na(t1_hit)) "unknown" else if (t1_hit) "YES" else "no",
          if (is.na(t2_hit)) "unknown" else if (t2_hit) "YES" else "no",
          "pending"),
  consequence = c("H2 subgroup 'quit >10 years' unavailable; fall back to the dichotomy or drop the subgroup",
                  "Reduced precision of the dose model; consider expanding the sample or using cigarettes/day as a continuous exposure",
                  "If triggered, fall back to B2 (drop the threshold section)"),
  stringsAsFactors = FALSE
)
utils::write.csv(fF, file.path(OUT_DIR, "F_degradation_triggers.csv"), row.names = FALSE)

for (i in seq_len(nrow(fF))) {
  say(sprintf("  %-28s %-10s %s", fF$trigger[i], fF$hit[i], fF$observed[i]))
}
say("")
say("  Note: T3 depends on model fitting; this script marks it pending rather than no.")
say("  T3 depends on model fitting; it is marked pending, not \"no\".")

# -----------------------------------------------------------------------------
# 16. Table G: summary and next actions
# -----------------------------------------------------------------------------
rule("7. Verdict and next actions")

# The verdict rule: n is the only number that really decides what can be done next
# n is the only number that decides whether the rest of the project is viable.
verdict <- if (is.na(n_final) || n_final == 0) {
  if (!is.na(n_upper) && n_upper > 0) {
    "Lower bound is 0 but upper bound >0 -- the bottleneck is missing platform metadata; fix filenames/manifest first, do not conclude the project is infeasible"
  } else {
    "No usable samples: resolve data availability first; do not invest further in code"
  }
} else if (n_final < 150) {
  "Low sample size (<150): Step3 nonlinearity tests will be unstable; consider pooling LUAD+LUSC with histology adjustment"
} else if (n_final < 300) {
  "Sample size is workable, but the breakpoint CI may exceed 15 pack-years; apply the G4 criterion strictly"
} else {
  "Sample size is sufficient; proceed directly to Step3"
}
say("  Verdict: ", verdict)

if (n_former < 30) {
  say("  !! Under the with_pack_year definition there are only ", n_former,
      " former smokers; H2 (without fallback) will be underpowered.")
  say("     Only ", n_former, " former smokers; H2 will be underpowered.")
}

# The number of paired normals directly affects the qMSP design in document 15: 60 cases x (tumour + normal).
# If the real data contain very few paired normals, that design must switch to independent controls,
# Paired normals matter for the qMSP design in document 15: if far fewer pairs
# exist than assumed, that design must switch to independent controls.
pt_tum  <- unique(meth$patient[meth$is_tumour & !is.na(meth$patient)])
pt_norm <- unique(meth$patient[!is.na(meth$sample_type_code) &
                                 meth$sample_type_code %in% c("10", "11")])
n_paired <- length(intersect(pt_tum, pt_norm))
say("")
say("Cases with a paired normal: ", fmt_n(n_paired),
    " (qMSP pairing needs >=60)")

summ <- c(
  paste0("S01 TCGA field inventory"),
  paste0("Time                : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Root                : ", TCGA_ROOT),
  paste0("Clinical table      : ", basename(clin_src), " (", nrow(clin_df), " rows, ",
         length(unique(case)), " cases)"),
  paste0("Methylation files   : ", length(meth_files)),
  paste0("Analysable n        : ", ifelse(is.na(n_final), 0, n_final),
         " (lower bound; upper bound ", ifelse(is.na(n_upper), 0, n_upper), ")"),
  paste0("Groups              : never=", fD$never[fD$level == "with_pack_year"],
         " former=", fD$former[fD$level == "with_pack_year"],
         " current=", fD$current[fD$level == "with_pack_year"]),
  paste0("Pack-year availability: ", fmt_pct(pct_py_ok),
         " (including ", n_never_zero, " never smokers assigned a definitional zero value",
         ")"),
  paste0("Precise quit-years   : ", fmt_pct(pct_quit_precise)),
  paste0("Coarse quit stratum  : ", fmt_pct(pct_quit_any)),
  paste0("Paired-normal cases  : ", n_paired),
  paste0("T1 hit              : ", fF$hit[fF$trigger == "T1_time_since_quit"]),
  paste0("T2 hit              : ", fF$hit[fF$trigger == "T2_packyear_missing"]),
  paste0("Verdict             : ", verdict),
  "",
  "Output files:",
  "  A_file_inventory.csv            file list and primary table selection",
  "  B_field_availability.csv        field availability (including derived variables)",
  "  C_platform_distribution.csv     platform x sample type",
  "  D_smoking_groups.csv            three-group counts under each scope (lower/upper bound)",
  "  E_analysis_ready_samples.csv    one row per case, ready for downstream use",
  "  E_all_cases.csv                 all cases (including those without methylation)",
  "  F_degradation_triggers.csv      three degradation triggers",
  "",
  "Next steps:",
  "  1. Use samples in E_analysis_ready_samples.csv with platform_usable=TRUE and",
  "     pack_year_flag=ok as the input list for S04.",
  "  2. If T1 is hit, revise the H2 criterion in document 11 before writing code -- not the other way around."
)
writeLines(summ, file.path(OUT_DIR, "summary.txt"))
say("")
say("Written: ", OUT_DIR)
say("  ", paste(list.files(OUT_DIR), collapse = "\n   "))

rule("Done")
