# =============================================================================
# Script : S03_probe_annotation.R     [Probe-level annotation and probe QC]
# Purpose: build the probe-level annotation table for all probes in the cleaned
#          matrix (gene, gene region, CpG-island relation, regulatory elements,
#          SNPs, sex chromosomes) and derive the probe-QC filter lists
#          (sex-chromosome + SNP-containing probes).
#
# ★ Scope ★
#   Annotates the *full* 392,346-probe universe of beta_clean.rds, i.e. before the
#   >5-missing filter, so that every probe keeps an annotation row and the
#   sex/SNP counts describe the whole matrix. Annotating only the 358,714 CpGs
#   that survive the filter would leave 33,632 probes without a row, and S04b
#   would drop them at the intersect() step rather than at the stated
#   missingness step. DMP-level annotation (regional enrichment, gene ranking,
#   Supplementary DMP table) is handled by S03b_annotate_dmp.R, which must run
#   AFTER the final S04b.
#
# Annotation source
#   Bioconductor: IlluminaHumanMethylation450kanno.ilmn12.hg19 v0.6.1
#   Local package directory (do not install; load the .rda directly):
#     <SLC_XENA_DIR>/_anno_tmp/IlluminaHumanMethylation450kanno.ilmn12.hg19/data/
#   Objects: Locations(chr,pos,strand) / Islands.UCSC / Other / Manifest /
#            SNPs.147CommonSingle / SNPs.Illumina
#   ★ Row names are the key ★ Row order is not guaranteed to agree across .rda
#     files; align by rownames, never cbind by position.
#
# Input : <SLC_XENA_DIR>/_anno_tmp/...                  annotation .rda files
#         01_data/processed/probe_universe.txt          probe list (392,346)
#           (fallback: rownames of 01_data/processed/beta_clean.rds)
# Output: 01_data/processed/probe_annotation.csv        392,346 rows
#         01_data/processed/probe_keep_main.rds         keep_main flag
#         01_data/processed/probe_keep_autosomal.rds    sex-chromosome filter only
#         03_results/probe_qc_probe_level.csv          probe-level QC counts
# Run   : Rscript S03_probe_annotation.R      (~1 min)
# Env  : SLC_XENA_DIR (data directory), SLC_ANNO_DIR (annotation data directory)
# =============================================================================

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
  if (!nzchar(.cf)) stop("Cannot locate S00_config.R")
  source(.cf)
}

t_start <- Sys.time()
log_rule("S03 probe annotation (probe level)")

## log_msg() does not interpret format strings; use sayf() to apply sprintf once.
sayf <- function(fmt, ...) log_msg(sprintf(fmt, ...))

# Resolve the annotation package data directory with layered fallbacks
.cand_anno <- c(
  Sys.getenv("SLC_ANNO_DIR"),
  file.path(Sys.getenv("SLC_XENA_DIR", unset = ""),
            "_anno_tmp", "IlluminaHumanMethylation450kanno.ilmn12.hg19", "data"),
  file.path(PROJ_ROOT, "01_data", "raw", "xena", "_anno_tmp",
            "IlluminaHumanMethylation450kanno.ilmn12.hg19", "data")
)
ANNO_DIR <- .cand_anno[dir.exists(.cand_anno)][1]
if (is.na(ANNO_DIR) || !nzchar(ANNO_DIR)) {
  stop("Annotation directory not found. Download the 450K annotation package:\n",
       "  https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/release/data/annotation/src/contrib/IlluminaHumanMethylation450kanno.ilmn12.hg19_0.6.1.tar.gz\n",
       "  and unpack so that the 'data/' directory lands under\n",
       "  01_data/raw/xena/_anno_tmp/IlluminaHumanMethylation450kanno.ilmn12.hg19/data/")
}
log_msg("Annotation dir: ", ANNO_DIR)

## ---------------------------------------------------------------------------
## 0. Probe universe: all probes in the cleaned matrix
## ---------------------------------------------------------------------------
log_rule("0. Probe universe")

f_univ <- file.path(DATA_DIR, "probe_universe.txt")
if (file.exists(f_univ)) {
  univ <- readLines(f_univ)
  sayf("  Universe from %s: %d probes", basename(f_univ), length(univ))
} else {
  # ★ Fallback: derive from the matrix itself ★ 392,346 x 828 is ~2.5 GB in
  #   memory; read, take rownames, free, and cache so this happens only once.
  f_beta <- file.path(DATA_DIR, "beta_clean.rds")
  if (!file.exists(f_beta)) stop("Neither probe_universe.txt nor beta_clean.rds found")
  b <- readRDS(f_beta); univ <- rownames(b); rm(b); invisible(gc())
  writeLines(univ, f_univ)
  sayf("  Universe from beta_clean.rds rownames: %d probes (cached to %s)",
       length(univ), basename(f_univ))
}
univ <- unique(univ)
sayf("  Probe universe: %d unique probes", length(univ))

## ---------------------------------------------------------------------------
## 1. Load annotation objects (aligned by row name)
## ---------------------------------------------------------------------------
log_rule("1. Load annotation objects")

ld_rda <- function(f) {
  e <- new.env()
  load(file.path(ANNO_DIR, f), envir = e)
  o <- get(ls(e)[1], envir = e)
  as.data.frame(o, stringsAsFactors = FALSE)
}

loc <- ld_rda("Locations.rda")
isl <- ld_rda("Islands.UCSC.rda")
oth <- ld_rda("Other.rda")
man <- ld_rda("Manifest.rda")
snp147 <- ld_rda("SNPs.147CommonSingle.rda")
snpIll <- ld_rda("SNPs.Illumina.rda")

sayf("  Locations %d rows; Islands %d; Other %d; Manifest %d",
     nrow(loc), nrow(isl), nrow(oth), nrow(man))

# ★ Align by row name, not by position ★
common <- Reduce(intersect, list(rownames(loc), rownames(isl), rownames(oth),
                                 rownames(man), rownames(snp147), rownames(snpIll)))
sayf("  Row-name intersection across the six objects: %d (should equal 485512)", length(common))
if (length(common) < 400000) stop("Row-name intersection of the annotation objects is too small; check that .rda versions are consistent")

ann <- data.frame(
  cpg         = common,
  chr         = as.character(loc[common, "chr"]),
  pos         = as.numeric(loc[common, "pos"]),
  strand      = as.character(loc[common, "strand"]),
  type        = as.character(man[common, "Type"]),
  gene        = as.character(oth[common, "UCSC_RefGene_Name"]),
  gene_group  = as.character(oth[common, "UCSC_RefGene_Group"]),
  cgi_relation = as.character(isl[common, "Relation_to_Island"]),
  cgi_name    = as.character(isl[common, "Islands_Name"]),
  reg_group   = as.character(oth[common, "Regulatory_Feature_Group"]),
  enhancer    = as.character(oth[common, "Enhancer"]),
  phantom     = as.character(oth[common, "Phantom"]),
  dhs         = as.character(oth[common, "DHS"]),
  snp_147     = as.character(snp147[common, "Probe_rs"]),
  snp_illum   = as.character(snpIll[common, "Probe_SNPs"]),
  stringsAsFactors = FALSE
)
rm(loc, isl, oth, man, snp147, snpIll); invisible(gc())

# ★ Deduplicate gene names ★ UCSC_RefGene_Name repeats the same gene once per
#   transcript (e.g. "GFI1;GFI1;GFI1"); undeduplicated gene-level counts inflate.
dedupe_sym <- function(x) {
  vapply(strsplit(x, ";", fixed = TRUE), function(v) {
    v <- v[nzchar(v)]
    if (!length(v)) "" else paste(unique(v), collapse = ";")
  }, character(1))
}
ann$gene <- dedupe_sym(ann$gene)

## ---------------------------------------------------------------------------
## 2. Derived fields: region class, sex chromosome, SNP, inclusion in primary analysis
## ---------------------------------------------------------------------------
log_rule("2. Derived flags")

# 2.1 Gene region: collapse to a single label by priority
#   Priority: promoter > utr5 > exon1 > gene_body > utr3 > intergenic
gg <- ifelse(is.na(ann$gene_group), "", ann$gene_group)
has <- function(pat) grepl(pat, gg, fixed = TRUE)
ann$region_class <- ifelse(!nzchar(gg), "intergenic",
  ifelse(has("TSS200") | has("TSS1500"), "promoter",
  ifelse(has("1stExon"), "exon1",
  ifelse(has("5'UTR"), "utr5",
  ifelse(has("Body"), "gene_body",
  ifelse(has("3'UTR"), "utr3", "other_gene"))))))
sayf("  region_class distribution: %s",
     paste(names(table(ann$region_class)), table(ann$region_class), sep = "=", collapse = " "))

# 2.2 CpG island relation: detailed relation plus a coarse class
cr <- ifelse(is.na(ann$cgi_relation), "OpenSea", ann$cgi_relation)
ann$cgi_class <- ifelse(cr %in% c("N_Shore", "S_Shore"), "shore",
                 ifelse(cr %in% c("N_Shelf", "S_Shelf"), "shelf",
                 ifelse(cr == "Island", "island", "opensea")))
sayf("  cgi_class distribution: %s",
     paste(names(table(ann$cgi_class)), table(ann$cgi_class), sep = "=", collapse = " "))

# 2.3 Regulatory elements (empty Enhancer column means none)
ann$in_enhancer <- nzchar(ifelse(is.na(ann$enhancer), "", ann$enhancer))

# 2.4 Sex chromosomes and SNPs
ann$is_sex_chr <- ann$chr %in% c("chrX", "chrY")
ann$is_snp <- nzchar(ifelse(is.na(ann$snp_147), "", ann$snp_147)) |
              nzchar(ifelse(is.na(ann$snp_illum), "", ann$snp_illum))
# ★ Cross-reactive probes (Chen 2013) are not part of this annotation and are
#   therefore not filtered here; this must be stated in the Limitations.
ann$keep_main <- !ann$is_sex_chr & !ann$is_snp

sayf("  Full 450K universe: sex-chromosome %d; SNP %d; overlap %d; keep %d",
     sum(ann$is_sex_chr), sum(ann$is_snp), sum(ann$is_sex_chr & ann$is_snp),
     sum(ann$keep_main))

## ---------------------------------------------------------------------------
## 3. Restrict to the probe universe of the analysed matrix
## ---------------------------------------------------------------------------
log_rule("3. Restrict to the probe universe")

miss <- setdiff(univ, ann$cpg)
sayf("  Probes without annotation: %d (%.4f%%)", length(miss), 100 * length(miss) / length(univ))
if (length(miss)) sayf("    e.g.: %s", paste(head(miss, 5), collapse = ", "))

pa <- ann[match(univ, ann$cpg), , drop = FALSE]
stopifnot(nrow(pa) == length(univ))
# ★ Unmatched rows are all-NA, and logical columns become NA too ★
#   sum() returns NA on NA, which silently turns QC counts into "not computed".
#   Fill FALSE: probes that cannot be annotated are treated as failing QC and are
#   excluded from the primary analysis, which is the conservative choice.
for (v in c("is_sex_chr", "is_snp", "keep_main")) {
  pa[[v]][is.na(pa[[v]])] <- FALSE
}
pa$chr[is.na(pa$chr)] <- "unannotated"
for (v in c("gene", "gene_group", "cgi_relation", "cgi_name", "reg_group",
            "enhancer", "phantom", "dhs", "snp_147", "snp_illum")) {
  pa[[v]][is.na(pa[[v]])] <- ""
}
pa$region_class[is.na(pa$region_class)] <- "unannotated"
pa$cgi_class[is.na(pa$cgi_class)] <- "opensea"
pa$n_gene <- ifelse(nzchar(pa$gene), lengths(strsplit(pa$gene, ";", fixed = TRUE)), 0L)

keep_cols <- c("cpg", "chr", "pos", "strand", "type", "gene", "n_gene",
               "gene_group", "region_class", "cgi_relation", "cgi_class", "cgi_name",
               "reg_group", "in_enhancer", "phantom", "dhs",
               "is_sex_chr", "is_snp", "keep_main")
pa_out <- pa[, keep_cols]
out_pa <- file.path(DATA_DIR, "probe_annotation.csv")
utils::write.csv(pa_out, out_pa, row.names = FALSE)
sayf("  Written: %s (%d rows x %d columns)", basename(out_pa), nrow(pa_out), ncol(pa_out))

saveRDS(setNames(pa$keep_main, pa$cpg), file.path(DATA_DIR, "probe_keep_main.rds"))
saveRDS(setNames(!pa$is_sex_chr, pa$cpg), file.path(DATA_DIR, "probe_keep_autosomal.rds"))
log_msg("  Filter lists written: probe_keep_main.rds, probe_keep_autosomal.rds")

## ---------------------------------------------------------------------------
## 4. Probe-level QC counts (the numbers quoted in Methods)
## ---------------------------------------------------------------------------
log_rule("4. Probe QC counts")

n_sex <- sum(pa$is_sex_chr)
n_snp <- sum(pa$is_snp)
n_ovl <- sum(pa$is_sex_chr & pa$is_snp)
n_unann <- sum(pa$chr == "unannotated")
n_rem <- sum(!pa$keep_main)
n_keep <- sum(pa$keep_main)

# ★ Accounting ★ keep_main is FALSE for two distinct reasons: a probe is on a sex
#   chromosome or contains a SNP (n_sex + n_snp - n_ovl), or it has no annotation
#   at all (n_unann, mostly Illumina control probes such as ctl_*). The two groups
#   are disjoint by construction (unannotated probes carry neither flag), so the
#   removal count must be their sum, not the sex/SNP union alone.
n_union <- n_sex + n_snp - n_ovl

qc <- data.frame(
  item = c("probes_in_matrix", "probes_annotated", "probes_unannotated",
           "sex_chr_probes", "snp_probes", "sex_snp_overlap", "sex_snp_union",
           "probes_removed_total", "probes_keep_main"),
  value = c(nrow(pa), nrow(pa) - n_unann, n_unann,
            n_sex, n_snp, n_ovl, n_union, n_rem, n_keep),
  stringsAsFactors = FALSE
)
utils::write.csv(qc, file.path(RES_DIR, "probe_qc_probe_level.csv"), row.names = FALSE)
for (i in seq_len(nrow(qc))) sayf("  %-32s %s", qc$item[i], format(qc$value[i], digits = 8))

stopifnot(n_rem == n_union + n_unann)
stopifnot(n_keep + n_rem == nrow(pa))
sayf("Probe QC: %d sex-chromosome + %d SNP probes (%d overlapping), plus %d unannotated -> %d removed, %d retained",
     n_sex, n_snp, n_ovl, n_unann, n_rem, n_keep)
log_msg(sprintf("S03 done in %.1f s",
                as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
