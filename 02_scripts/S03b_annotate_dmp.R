# =============================================================================
# Script : S03b_annotate_dmp.R     [DMP-level annotation, enrichment, gene ranking]
# Purpose: place the FINAL status DMPs on the probe annotation and produce every
#          statement of the form "genes such as AHRR / F2RL3", the regional
#          enrichment table, and the supplementary per-CpG DMP table.
#
# ★ Why this must run AFTER the final S04b ★
#   This script previously lived inside S03, which runs *before* the final S04b
#   and therefore annotated the cold-start DMP set (10,376 CpGs) rather than the
#   published one (7,446). Figure 2D and the regional enrichment table were built
#   from the stale set. Splitting the DMP step out and running it after S04b
#   guarantees that every DMP-derived number comes from the table S04b wrote.
#
# Input : 01_data/processed/probe_annotation.csv   (392,346 probes, from S03)
#         03_results/smoke_assoc_cpg.csv           (merged cohort, 277,380)
#         03_results/smoke_assoc_cpg_LUAD.csv      (primary analysis)
#         03_results/smoke_assoc_cpg_LUSC.csv      (exploratory)
# Output: 03_results/probe_dmp_flags.csv
#         03_results/annot_summary.csv
#         03_results/annot_top_dmp_genes.csv
#         03_results/annot_known_genes.csv
#         03_results/s04b_dmp_annotated.csv
#         03_results/probe_qc_counts.csv
#         04_figures/fig1c_annot_enrichment.{png,pdf}
# Run   : Rscript S03b_annotate_dmp.R      (~1 min)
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
log_rule("S03b DMP annotation")
sayf <- function(fmt, ...) log_msg(sprintf(fmt, ...))

## ---------------------------------------------------------------------------
## 1. Load the annotation and the final result tables
## ---------------------------------------------------------------------------
log_rule("1. Load inputs")

f_pa <- file.path(DATA_DIR, "probe_annotation.csv")
if (!file.exists(f_pa)) stop("Missing probe_annotation.csv; run S03 first")
pa <- utils::read.csv(f_pa, stringsAsFactors = FALSE, colClasses = c(cpg = "character"))
sayf("  Annotation rows: %d", nrow(pa))

f_all <- file.path(RES_DIR, "smoke_assoc_cpg.csv")
f_L   <- file.path(RES_DIR, "smoke_assoc_cpg_LUAD.csv")
f_S   <- file.path(RES_DIR, "smoke_assoc_cpg_LUSC.csv")
for (f in c(f_all, f_L)) if (!file.exists(f)) stop("Missing result table: ", basename(f))

sm <- utils::read.csv(f_all, stringsAsFactors = FALSE, colClasses = c(cpg = "character"))
sayf("  Merged result table: %d CpGs", nrow(sm))
# The result table is keep_main minus the CpGs dropped for >5 missing values, so
# it must be a subset of keep_main. Anything else means S04b ran against an older
# annotation and the DMP annotation below would describe the wrong probe set.
keep_cpg <- pa$cpg[pa$keep_main]
if (!all(sm$cpg %in% keep_cpg)) {
  stop(sprintf("%d CpGs in the result table are not keep_main: S04b was not run against the current annotation",
               sum(!sm$cpg %in% keep_cpg)))
}
sayf("  keep_main = %d; dropped by the >5-missing filter = %d; analysed = %d",
     length(keep_cpg), length(keep_cpg) - nrow(sm), nrow(sm))

## ---------------------------------------------------------------------------
## 2. DMP sets under the dual criterion
## ---------------------------------------------------------------------------
log_rule("2. DMP sets")

dual <- function(f, tag) {
  s <- utils::read.csv(f, stringsAsFactors = FALSE, colClasses = c(cpg = "character"))
  v <- s$FDR_status < FDR_CUT & abs(s$delta_beta) >= EFFECT_SCREEN
  v[is.na(v)] <- FALSE
  sayf("  DMP（%s, FDR<%.2f and |Δβ|>=%.2f）= %d of %d tested",
       tag, FDR_CUT, EFFECT_SCREEN, sum(v), nrow(s))
  s$cpg[v]
}
set_M <- dual(f_all, "merged")
set_L <- dual(f_L, "LUAD")
set_S <- if (file.exists(f_S)) dual(f_S, "LUSC") else NULL

pa$is_dmp_merged <- pa$cpg %in% set_M
pa$is_dmp_LUAD   <- pa$cpg %in% set_L
pa$is_dmp_LUSC   <- if (is.null(set_S)) rep(FALSE, nrow(pa)) else pa$cpg %in% set_S
pa$is_dmp <- pa$is_dmp_LUAD          # LUAD is the pre-specified primary analysis
sayf("  Primary-analysis definition = LUAD (is_dmp)")

utils::write.csv(pa[, c("cpg", "is_dmp", "is_dmp_merged", "is_dmp_LUAD", "is_dmp_LUSC")],
                 file.path(DATA_DIR, "probe_dmp_flags.csv"), row.names = FALSE)
log_msg("  Written: probe_dmp_flags.csv")

## ---------------------------------------------------------------------------
## 3. Regional enrichment (Fisher, DMP vs non-DMP among analysed CpGs)
## ---------------------------------------------------------------------------
log_rule("3. Regional enrichment")

enrich <- function(variable, label, dmp) {
  v <- pa[[variable]]; v[is.na(v)] <- "NA"
  lv <- names(sort(table(v), decreasing = TRUE))
  lv <- setdiff(lv, c("", "NA", "unannotated"))
  do.call(rbind, lapply(lv, function(l) {
    in_c <- v == l
    a <- sum(dmp & in_c); b <- sum(dmp & !in_c)
    cc <- sum(!dmp & in_c); d <- sum(!dmp & !in_c)
    ft <- stats::fisher.test(matrix(c(a, b, cc, d), nrow = 2))
    data.frame(variable = label, level = l,
               n_total = a + cc, pct_total = 100 * (a + cc) / nrow(pa),
               n_dmp = a, pct_dmp = 100 * a / max(1, sum(dmp)),
               pct_nondmp = 100 * cc / max(1, sum(!dmp)),
               OR = unname(ft$estimate), P = ft$p.value,
               stringsAsFactors = FALSE)
  }))
}
one_enrich <- function(dmp) {
  e <- rbind(
    enrich("region_class", "gene region", dmp),
    enrich("cgi_class", "CpG island relation", dmp),
    enrich("reg_group", "regulatory feature", dmp),
    enrich("in_enhancer", "enhancer (450K)", dmp)
  )
  e$level[e$variable == "enhancer (450K)"] <-
    ifelse(e$level[e$variable == "enhancer (450K)"] == "TRUE", "enhancer", "non-enhancer")
  e$FDR <- stats::p.adjust(e$P, "BH")
  e
}
es <- do.call(rbind, lapply(c("LUAD", "merged"), function(q) {
  e <- one_enrich(if (q == "LUAD") pa$is_dmp_LUAD else pa$is_dmp_merged)
  e$queue <- q; e
}))
es <- es[order(es$queue, es$variable, es$P), ]
utils::write.csv(es, file.path(RES_DIR, "annot_summary.csv"), row.names = FALSE)
for (i in seq_len(nrow(es))) {
  sayf("  [%-6s] %-22s %-18s DMP %5d (%.1f%%) vs non-DMP %.1f%%  OR=%.2f  FDR=%.2g",
       es$queue[i], es$variable[i], es$level[i], es$n_dmp[i], es$pct_dmp[i],
       es$pct_nondmp[i], es$OR[i], es$FDR[i])
}

## ---------------------------------------------------------------------------
## 4. Gene-level aggregation
## ---------------------------------------------------------------------------
log_rule("4. Gene-level aggregation")

dmp <- pa[pa$is_dmp & nzchar(pa$gene), c("cpg", "gene", "gene_group", "region_class",
                                        "cgi_class", "chr", "pos", "reg_group",
                                        "in_enhancer", "is_sex_chr", "is_snp")]
gl <- do.call(rbind, lapply(seq_len(nrow(dmp)), function(i) {
  g <- strsplit(dmp$gene[i], ";", fixed = TRUE)[[1]]
  if (!length(g)) return(NULL)
  data.frame(gene = g, cpg = dmp$cpg[i], region_class = dmp$region_class[i],
             stringsAsFactors = FALSE)
}))
lm <- utils::read.csv(f_L, stringsAsFactors = FALSE, colClasses = c(cpg = "character"))
gl$delta_beta <- lm$delta_beta[match(gl$cpg, lm$cpg)]
gl$db_current_vs_never <- lm$db_current_vs_never[match(gl$cpg, lm$cpg)]
sayf("  DMP x gene expansion: %d rows, %d genes", nrow(gl), length(unique(gl$gene)))

genes <- do.call(rbind, lapply(split(gl, gl$gene), function(x) {
  data.frame(gene = x$gene[1], n_dmp = nrow(x),
             mean_delta_beta = mean(x$delta_beta, na.rm = TRUE),
             mean_db_current = mean(x$db_current_vs_never, na.rm = TRUE),
             frac_hypo = mean(x$db_current_vs_never < 0, na.rm = TRUE),
             top_region = names(sort(table(x$region_class), decreasing = TRUE))[1],
             stringsAsFactors = FALSE)
}))
genes <- genes[order(-genes$n_dmp, genes$mean_delta_beta), ]
utils::write.csv(head(genes, 500), file.path(RES_DIR, "annot_top_dmp_genes.csv"), row.names = FALSE)
log_msg("  Written: annot_top_dmp_genes.csv (top 500)")
sayf("  Genes with the most DMPs: %s", paste(head(genes$gene, 12), collapse = ", "))

# Classical smoking genes (the set most frequently cited in the literature)
known <- c("AHRR", "F2RL3", "GFI1", "MYO1G", "CLDND1", "PRSS23",
           "CYP1A1", "CYP1B1", "ALDH3A1", "GPR15", "HHIP", "CHRNA5")
kres <- do.call(rbind, lapply(known, function(g) {
  gm <- genes[genes$gene == g, , drop = FALSE]
  if (nrow(gm)) {
    data.frame(gene = g, n_dmp = gm$n_dmp, mean_delta_beta = gm$mean_delta_beta,
               mean_db_current = gm$mean_db_current, frac_hypo = gm$frac_hypo,
               top_region = gm$top_region, in_dmp_list = TRUE, stringsAsFactors = FALSE)
  } else {
    data.frame(gene = g, n_dmp = 0L, mean_delta_beta = NA_real_,
               mean_db_current = NA_real_, frac_hypo = NA_real_,
               top_region = NA_character_, in_dmp_list = FALSE, stringsAsFactors = FALSE)
  }
}))
utils::write.csv(kres, file.path(RES_DIR, "annot_known_genes.csv"), row.names = FALSE)
log_msg("  Known smoking genes:")
for (i in seq_len(nrow(kres))) {
  sayf("    %-8s n_dmp=%-4d mean Δβ=%s  top=%s",
       kres$gene[i], kres$n_dmp[i],
       ifelse(is.na(kres$mean_delta_beta[i]), "  NA", sprintf("%+.3f", kres$mean_delta_beta[i])),
       ifelse(is.na(kres$top_region[i]), "-", kres$top_region[i]))
}

## ---------------------------------------------------------------------------
## 5. Supplementary per-CpG DMP table and QC counts
## ---------------------------------------------------------------------------
log_rule("5. Supplementary table and QC counts")

pa$delta_beta <- lm$delta_beta[match(pa$cpg, lm$cpg)]
pa$db_current_vs_never <- lm$db_current_vs_never[match(pa$cpg, lm$cpg)]

dmp_full <- pa[pa$is_dmp, c("cpg", "chr", "pos", "gene", "region_class", "cgi_class",
                            "reg_group", "in_enhancer", "is_sex_chr", "is_snp",
                            "delta_beta", "db_current_vs_never")]
dmp_full <- dmp_full[order(dmp_full$delta_beta, decreasing = TRUE), ]
utils::write.csv(dmp_full, file.path(RES_DIR, "s04b_dmp_annotated.csv"), row.names = FALSE)
sayf("  Written: s04b_dmp_annotated.csv (%d rows)", nrow(dmp_full))

qc <- data.frame(
  item = c("probes_in_matrix", "probes_annotated", "probes_unannotated",
           "sex_chr_probes", "snp_probes", "sex_snp_overlap", "sex_snp_union",
           "probes_removed_total", "probes_keep_main",
           "dmp_total", "dmp_sex_chr", "dmp_snp", "dmp_removed", "dmp_keep_main",
           "pct_dmp_removed_by_probe_qc"),
  value = c(nrow(pa), sum(pa$chr != "unannotated"), sum(pa$chr == "unannotated"),
            sum(pa$is_sex_chr), sum(pa$is_snp),
            sum(pa$is_sex_chr & pa$is_snp),
            sum(pa$is_sex_chr | pa$is_snp), sum(!pa$keep_main),
            sum(pa$keep_main),
            sum(pa$is_dmp), sum(pa$is_dmp & pa$is_sex_chr), sum(pa$is_dmp & pa$is_snp),
            sum(pa$is_dmp & !pa$keep_main), sum(pa$is_dmp & pa$keep_main),
            100 * sum(pa$is_dmp & !pa$keep_main) / max(1, sum(pa$is_dmp))),
  stringsAsFactors = FALSE
)
utils::write.csv(qc, file.path(RES_DIR, "probe_qc_counts.csv"), row.names = FALSE)
for (i in seq_len(nrow(qc))) sayf("  %-34s %s", qc$item[i], format(qc$value[i], digits = 6))

## ---------------------------------------------------------------------------
## 6. Figure: regional enrichment (OR forest plot)
## ---------------------------------------------------------------------------
log_rule("6. Figure")

plot_df <- es[es$queue == "LUAD" &
              es$variable %in% c("gene region", "CpG island relation") &
              !is.na(es$OR) & is.finite(es$OR) & es$n_dmp >= 20, ]
plot_df <- plot_df[order(plot_df$variable, plot_df$OR), ]
if (nrow(plot_df) >= 3) {
  lab <- paste0(sub("^gene region$", "region", sub("^CpG island relation$", "island",
            plot_df$variable)), ": ", plot_df$level)
  mar_l <- max(nchar(lab)) * 0.62 + 1.2
  save_fig("fig1c_annot_enrichment", function() {
    op <- par(mar = c(4.4, mar_l, 2.8, 1.2)); on.exit(par(op), add = TRUE)
    k <- nrow(plot_df); y <- seq_len(k)
    xl <- range(c(plot_df$OR, 1), na.rm = TRUE)
    xl <- c(max(0.05, min(xl)), min(20, max(xl)))
    plot(plot_df$OR, y, log = "x", xlim = xl, yaxt = "n", pch = 16, cex = 1.1,
         col = ifelse(plot_df$FDR < FDR_CUT, "#B2182B", "#7F7F7F"),
         xlab = "Odds ratio (DMP vs non-DMP)", ylab = "",
         main = "DMP enrichment by region", las = 1)
    graphics::abline(v = 1, lty = 2, col = "grey40")
    graphics::axis(2, at = y, labels = lab, las = 1, cex.axis = 0.62, tick = FALSE)
    graphics::segments(plot_df$OR, y, 1, y, col = "grey70", lwd = 0.8)
  })
} else {
  log_msg("  Too few categories to plot; skipped")
}

## ---------------------------------------------------------------------------
## 7. Takeaway
## ---------------------------------------------------------------------------
log_rule("7. Takeaway")
top_e <- es[es$queue == "LUAD" & es$FDR < FDR_CUT, , drop = FALSE]
if (nrow(top_e)) {
  top_e <- head(top_e[order(-abs(log(top_e$OR))), ], 4)
  sayf("Categories with the strongest enrichment: %s",
       paste(sprintf("%s=%s OR %.2f", top_e$variable, top_e$level, top_e$OR), collapse = "; "))
} else {
  log_msg("No category reached FDR<0.05")
}
sayf("Probe QC removes %.1f%% of DMPs (sex chromosome + SNP)", 
     100 * sum(pa$is_dmp & !pa$keep_main) / max(1, sum(pa$is_dmp)))
log_msg(sprintf("S03b done in %.1f s",
                as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
