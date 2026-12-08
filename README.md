# SLC-A — Reproducibility Package

Repository: <https://github.com/luodachen/SLC-A> · archived at Zenodo on acceptance.

This repository contains the complete analysis code for the manuscript
**"Smoking-associated hypomethylation in lung adenocarcinoma does not encode
cumulative tobacco dose and is modulated by tumour cell composition"**. It is
designed so that a reader can reproduce every table and figure **from raw public
data only** — no intermediate or pre-processed file is required as input.

## 1. What you need

| Requirement | Version / notes |
|---|---|
| **R** | ≥ 4.0. Base packages cover the core pipeline. `data.table` and `EpiDISH` are **required**: the F-series scripts and the supplementary export load them unconditionally, and only Steps S02 and S04c fall back if `EpiDISH` is absent. `segmented`, `WGCNA`, `diptest`, `pROC`, `rms` and `survival` are optional: probed at start-up, degraded gracefully, with the chosen path logged. |
| **Python 3** | stdlib only (for the download/merge helpers); `Pillow` for the TIFF export. |
| **bash + curl + gzip** | for the download and driver scripts. |
| **Disk** | ~15 GB free (raw downloads ~13 GB; outputs ~4 GB). |
| **Network** | access to `api.gdc.cancer.gov`, `tcga.xenahubs.net`, `ftp.ncbi.nlm.nih.gov`, and a Bioconductor mirror. |

## 2. One-line reproduction

```bash
# Step 1 — download all raw inputs (GDC methylation/clinical, Xena clinical,
#           GEO series matrices, 450K annotation package)
bash 02_scripts/download_all.sh

# Step 2 — run the full pipeline (rebuilds every result from raw data)
bash 02_scripts/run_all.sh full

# Step 3 — export submission files (TIFF figures, supplementary tables S8/S9)
python 02_scripts/export_figures_tiff.py
python 02_scripts/export_supp_s8_s9.py
```

Results appear in `03_results/` (tables), `04_figures/` (figures), and
`06_logs/` (run logs). The driver is **resumable**: re-run either script after
a failure and it continues from where it stopped (`run_all.sh resume` skips the
raw-data rebuild of S02).

## 3. Directory layout

```
SLC-A/
├── README.md                # this file
├── LICENSE                  # MIT
├── NOTICE                   # third-party components and their licences
├── .gitignore               # only scripts and docs are versioned
├── .gitattributes           # text sources forced to LF (scripts must not be CRLF)
├── 02_scripts/              # all analysis + download scripts (run from here)
│   ├── run_all.sh           # one-command pipeline driver
│   ├── download_all.sh      # one-command raw-data downloader
│   ├── download_xena_geo.sh # Xena + GEO direct-URL downloads
│   ├── download_anno.sh     # 450K annotation package
│   ├── download_gdc_methylation.py  # GDC 450K beta download + merge
│   ├── download_gdc_clinical.py     # GDC clinical flatten + download
│   ├── 00_prepare_external_raw.py   # GEO pheno/beta parsing
│   ├── S00_config.R ... S90_export_supplementary.R   # pipeline stages
│   ├── S03b_annotate_dmp.R  # annotates the DMPs of the final S04b
│   ├── S04d_panel_purity_sensitivity.R  # Fig 5B sensitivity (composition/purity)
│   ├── S04e_subset_correlations.R   # LUAD-stratum vs purity-subset correlations
│   ├── F1...F6g            # figures and their statistics
│   ├── F_extra_missing_panels.R # Fig 4C and Fig 5B (no other script draws them)
│   ├── L0...L2b            # composition, Freeman 2016 re-analysis, inflation λ
│   ├── export_figures_tiff.py   # 300-dpi LZW TIFF for submission
│   └── export_supp_s8_s9.py     # supplementary Tables S8/S9
├── 01_data/
│   ├── raw/
│   │   ├── xena/            # TCGA methylation + clinical + Xena matrices + _anno_tmp
│   │   └── geo/             # GSE39279 / GSE50660 series matrices
│   ├── processed/           # beta_clean.rds, clinical_clean.rds, probe_annotation.csv (generated)
│   └── external/            # GSE pheno/beta + mixture fractions (generated)
├── 03_results/              # result tables (generated)
├── 04_figures/              # figures (generated; submission TIFFs are figure*.tiff)
├── 05_manuscript/           # supplementary tables (generated)
└── 06_logs/                 # run logs + session info (generated)
```

Only the files listed in the first group and in `02_scripts/` are versioned;
every directory from `01_data/` to `06_logs/` is created by the pipeline and is
ignored by git.

## 4. Raw data sources and exact download addresses

The raw inputs are **downloaded by `download_all.sh`** from these official
sources. The table also documents the exact addresses, in case you prefer to
download manually.

### 4.1 TCGA 450K methylation beta matrices (GDC)

> No single stable URL exists — GDC stores one file per sample. The Python
> helper `download_gdc_methylation.py` lists and downloads all of them via the
> GDC API and merges them into the `Composite Element REF`-headed matrix that
> `S02_build_dataset.R` expects.

- Source: **NCI Genomic Data Commons (GDC)**, `TCGA-LUAD` / `TCGA-LUSC`
- Platform: `Illumina Human Methylation 450`
- Data type: `Methylation Beta Value`
- Per-sample file format: `*.methylation_array.sesame.level3betas.txt`
  (two columns: `probe_id <TAB> beta`, no header, ~485,512 probes)
- API: `https://api.gdc.cancer.gov/files` (filters: project + platform +
  data_type above)
- Portal (manual download): `https://portal.gdc.cancer.gov` →
  Cohort TCGA-LUAD (resp. LUSC) → Repository → Experimental Strategy
  *Methylation Array* → Data Type *Methylation Beta Value* → add all to cart
  → download.
- Output: `01_data/raw/xena/TCGA-LUAD.methylation450.tsv.gz`
  (and `TCGA-LUSC.methylation450.tsv.gz`)

### 4.2 TCGA clinical data (GDC)

- Source: **GDC**, `TCGA-LUAD` / `TCGA-LUSC`
- The helper `download_gdc_clinical.py` queries the GDC `files` API and
  flattens the case-level clinical fields (exposures, demographic, diagnoses)
  onto each sample, writing the `field.entity` column naming that S02 reads
  (e.g. `pack_years_smoked.exposures`, `sample_type.samples`).
- Output: `01_data/raw/xena/TCGA-LUAD.clinical.tsv.gz`
  (and `TCGA-LUSC.clinical.tsv.gz`)

### 4.3 Xena clinical matrices (direct URL)

| File | Direct URL |
|---|---|
| `LUAD_clinicalMatrix` | `https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap/LUAD_clinicalMatrix` |
| `LUSC_clinicalMatrix` | `https://tcga.xenahubs.net/download/TCGA.LUSC.sampleMap/LUSC_clinicalMatrix` |

These carry `tobacco_smoking_history`, `ABSOLUTE_Purity`, and `stopped_smoking_year`
used by S02.

### 4.4 GEO series matrices (direct URL)

| Dataset | Landing page | Direct download | Bytes | MD5 |
|---|---|---|---|---|
| GSE39279 (Moran et al., *J Clin Oncol* 2013, PMID 24081945) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39279 | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE39nnn/GSE39279/matrix/GSE39279_series_matrix.txt.gz | 882,663,783 | `6e56311fd815d13e1b905bfdf04089d2` |
| GSE50660 (Tsaprouni et al., *Epigenetics* 2014, PMID 25424692) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50660 | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50660/matrix/GSE50660_series_matrix.txt.gz | 604,598,383 | `b7a926ba9814a573dea5a6383c09001a` |

### 4.5 Illumina 450K annotation package (Bioconductor)

| Item | Address |
|---|---|
| Package | `IlluminaHumanMethylation450kanno.ilmn12.hg19` v0.6.1 |
| TUNA mirror (fast in China) | `https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/release/data/annotation/src/contrib/IlluminaHumanMethylation450kanno.ilmn12.hg19_0.6.1.tar.gz` |
| Official Bioconductor | `https://bioconductor.org/packages/release/data/annotation/src/contrib/IlluminaHumanMethylation450kanno.ilmn12.hg19_0.6.1.tar.gz` |

Unpack so that the `data/` directory (containing `Locations.rda`,
`Islands.UCSC.rda`, `Other.rda`, `Manifest.rda`, `SNPs.147CommonSingle.rda`,
`SNPs.Illumina.rda`) lands under
`01_data/raw/xena/_anno_tmp/IlluminaHumanMethylation450kanno.ilmn12.hg19/data/`.
`download_anno.sh` does this automatically.

## 5. Pipeline order

The driver `run_all.sh` executes, in order:

1. `00_prepare_external_raw.py` — parse GEO pheno + extract GSE50660 beta
   (mode `full` only)
2. `S02_build_dataset.R` — build `beta_clean.rds` (392,346 CpG × 828 samples)
   and `clinical_clean.rds` from the raw TCGA matrices + clinical tables
   (mode `full` only; `resume` reuses the existing build)
3. **Probe annotation → status model → DMP annotation**
   `S03_probe_annotation.R` (probe-level QC over the full 392,346-row universe:
   sex 8,688 / SNP 82,229 / overlap 945 / union 89,972 / unannotated 194 removed,
   `keep_main` = 302,180) → `S04b_status.R` (applies `keep_main`, then the
   missingness rule: 302,180 − 24,800 = 277,380 testable CpGs) →
   `S03b_annotate_dmp.R` (gene/feature annotation of the 7,446 DMPs actually
   reported by S04b).
4. **Core analyses** `S04_dose_model.R`, `S04c_adjacent.R`,
   `S04d_panel_purity_sensitivity.R` (Fig 5B sensitivity),
   `S04e_subset_correlations.R` (LUAD-stratum versus purity-subset correlations),
   `F1_cohort_flow.R`, `F2_main_effects.R`, `F3_dose_null.R`,
   `F4B_never_overlay.R`, `L2b_adjusted_lambda.R`, `F5C_singleprobe_null.R`,
   `L0_composition_adjustment.R`, `L1_freeman2016_reanalysis.R`
5. **External validation + figures** `F6a`–`F6g`, `S90_export_supplementary.R`,
   `_diag_compartment.R`, `_diag_immune_dose.R`, then
   `F_extra_missing_panels.R` (Fig 4C, Fig 5B — no other script draws them)
6. **Export** `export_figures_tiff.py` (300-dpi LZW TIFF) and
   `export_supp_s8_s9.py` (Tables S8/S9)

Two ordering constraints are handled by the driver and must be preserved if the
scripts are run by hand:

- **S03 must run before the final S04b.** `S03` derives the probe filter from
  the full probe universe, not from a probe-unfiltered S04b run; an earlier
  version annotated only the post-filter table and silently dropped 33,632
  unannotated probes in `intersect()`, which changed the sex/SNP counts and
  every downstream gene count.
- **S03b must run after the final S04b**, so that `annot_top_dmp_genes.csv`
  reflects the DMPs actually reported (2,656 genes), not a pre-filter set.

`L2b` must also precede `F5C`, which reads `l2b_lambda_summary.csv` and
`l2b_permutation_summary.csv`.

## 6. Environment notes

- **Windows + Git Bash**: `curl` to `ftp.ncbi.nlm.nih.gov` may fail with
  `CRYPT_E_REVOCATION_OFFLINE`. The download scripts pass `--ssl-no-revoke`
  (harmless elsewhere) to work around this.
- **Non-ASCII paths**: if the project path contains non-ASCII characters,
  run the R scripts with a UTF-8-capable locale (RStudio, or
  `env -u LC_ALL -u LC_CTYPE -u LANG Rscript <script>`). `S00_config.R` fails
  fast with an actionable message in that case.
- **Custom R**: override the interpreter with `RSCRIPT=/path/to/Rscript` when
  calling `run_all.sh`.
- **Memory**: `beta_clean.rds` is 392,346 × 828 doubles (~2.6 GB in memory);
  the L2b and S04c steps additionally read the two Xena matrices.

## 7. Verification

- The two figure panels that have no other script (Fig 4C forest plot, Fig 5B
  attenuation ratio) are produced by `F_extra_missing_panels.R`, which reads
  `immune_dose_summary.csv` and `panel_purity_sensitivity.csv` and refuses to
  draw if the primary attenuation ratio stored in `s04c_summary.csv` and the one
  recomputed by `S04d` disagree.
- Figures are exported at 300 dpi with LZW compression
  (`04_figures/figure*.tiff`); PNG/PDF versions are kept for inspection only.

## 8. Licence and third-party components

The authors' code is released under the **MIT licence** (see `LICENSE`).
Third-party software, data and the origin of the spline basis are documented in
`NOTICE`: no third-party source and no data are redistributed here, and
`rcs_basis()` is an independent implementation of Harrell's published truncated
power basis rather than a copy of `rms`. Data sets keep the terms of their
originating archives (dbGaP/NCI for TCGA, GEO/NCBI for GSE39279 and GSE50660).

The manuscript build script (`02_scripts/build_submission_v2.py`) is **not** part
of this repository: it embeds the pre-publication text of the article. The
analysis pipeline it depends on is fully included, and every number in the paper
can be regenerated from it.

## 9. Use of AI-assisted tools

An LLM-based writing assistant (DeepSeek-V4.1-Flash) was used only for language
polishing of the manuscript text drafted by the authors: grammar, wording,
concision and consistency of terminology. It did not generate, alter or impute
any data or result, and it had no role in the study design, the statistical
models or the interpretation. Every number and every figure is computed by the
scripts in `02_scripts/` from the public data sets in §5, and every figure is
drawn by a committed script. The authors take full responsibility for the
published content.
