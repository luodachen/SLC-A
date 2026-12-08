#!/usr/bin/env bash
# =============================================================================
# download_all.sh — download ALL raw inputs for SLC-A reproducibility
# =============================================================================
# Downloads the four raw-input groups from their official sources:
#   1. TCGA 450K methylation beta matrices  (GDC API, per-sample -> merged)
#   2. TCGA clinical data                    (GDC API, flattened TSV)
#   3. Xena clinical matrices                (direct URL)
#   4. GEO series matrices (GSE39279/GSE50660) (direct URL)
#
# After this script finishes, run:  bash 02_scripts/run_all.sh full
#
# Requirements: bash, python3 (stdlib only), curl, gzip.
#
# NOTE on data volume: the GDC methylation step downloads ~500 single-sample
# files (~13 MB each) per cohort, i.e. roughly 6-7 GB per cohort. The merged
# output is much smaller (~1.7 GB per cohort), but the per-sample cache is
# kept to make re-runs resumable. Total download ≈ 13 GB.
# =============================================================================
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJ_ROOT="$(dirname "$SCRIPT_DIR")"
XENA_DIR="$PROJ_ROOT/01_data/raw/xena"
GEO_DIR="$PROJ_ROOT/01_data/raw/geo"
mkdir -p "$XENA_DIR" "$GEO_DIR"

log() { echo "[download-all] $*"; }

# ---- 1. Xena clinical matrices + GEO series matrices (fast, direct URLs) ----
log "Step 1/5: Xena + GEO direct downloads"
bash "$SCRIPT_DIR/download_xena_geo.sh" || {
  log "Xena/GEO download had failures; re-run to resume."
}

# ---- 1b. 450K annotation package (Bioconductor, ~9 MB) ---------------------
log "Step 2/5: 450K annotation package"
bash "$SCRIPT_DIR/download_anno.sh" || {
  log "Annotation package download failed; re-run to resume."
}

# ---- 2. TCGA 450K methylation (GDC) ---------------------------------------
log "Step 3/5: TCGA-LUAD 450K methylation (GDC, ~6 GB)"
python3 "$SCRIPT_DIR/download_gdc_methylation.py" \
    --project TCGA-LUAD --out "$XENA_DIR/TCGA-LUAD.methylation450.tsv.gz" || {
  log "TCGA-LUAD methylation failed; re-run to resume."; }

log "Step 4/5: TCGA-LUSC 450K methylation (GDC, ~6 GB)"
python3 "$SCRIPT_DIR/download_gdc_methylation.py" \
    --project TCGA-LUSC --out "$XENA_DIR/TCGA-LUSC.methylation450.tsv.gz" || {
  log "TCGA-LUSC methylation failed; re-run to resume."; }

# ---- 3. TCGA clinical data (GDC) ------------------------------------------
log "Step 5/5: TCGA clinical data (GDC)"
python3 "$SCRIPT_DIR/download_gdc_clinical.py" \
    --project TCGA-LUAD --out "$XENA_DIR/TCGA-LUAD.clinical.tsv.gz" || {
  log "TCGA-LUAD clinical failed; re-run to resume."; }
python3 "$SCRIPT_DIR/download_gdc_clinical.py" \
    --project TCGA-LUSC --out "$XENA_DIR/TCGA-LUSC.clinical.tsv.gz" || {
  log "TCGA-LUSC clinical failed; re-run to resume."; }

log "All download steps attempted. Next: bash 02_scripts/run_all.sh full"
