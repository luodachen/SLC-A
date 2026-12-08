#!/usr/bin/env bash
# =============================================================================
# run_all.sh — one-command reproducibility driver for SLC-A
#
# Rebuilds every manuscript result FROM RAW DATA ONLY. You must download the
# raw inputs first (see ../README.md "Step 1 — download raw data"). No
# intermediate table is used as input; everything downstream is regenerated.
#
# Usage (run from anywhere; the script locates the project root itself):
#   bash 02_scripts/run_all.sh full     # cold start: prep external + rebuild S02
#   bash 02_scripts/run_all.sh resume   # skip S02 + external prep (already built)
#
# Requirements: R (base only; optional CRAN/Bioconductor packages degrade
# gracefully), Python 3 (for 00_prepare_external_raw.py), bash, curl, gzip.
# =============================================================================
set -u

# Locate the project root: the directory that contains this script's 02_scripts/.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJ_ROOT="$(dirname "$SCRIPT_DIR")"
cd "$SCRIPT_DIR" || exit 1

# R interpreter: override with RSCRIPT=/path/to/Rscript if it is not on PATH.
R="${RSCRIPT:-Rscript}"

export SLC_A_ROOT="$PROJ_ROOT"
export SLC_XENA_DIR="$PROJ_ROOT/01_data/raw/xena"
export SLC_DATA_DIR="$PROJ_ROOT/01_data/processed"
export SLC_RES_DIR="$PROJ_ROOT/03_results"
unset LC_ALL LC_CTYPE LANG LC_COLLATE

mkdir -p "$PROJ_ROOT/06_logs"
SUMMARY="$PROJ_ROOT/06_logs/run_all_summary.txt"
MODE="${1:-resume}"
: > "$SUMMARY"

run() {
  local s="$1"
  local log="$PROJ_ROOT/06_logs/${s}.log"
  local t0 t1 rc
  t0=$(date +%s)
  "$R" "$s" > "$log" 2>&1
  rc=$?
  t1=$(date +%s)
  printf '%-48s rc=%d  elapsed=%ss\n' "$s" "$rc" "$((t1-t0))" >> "$SUMMARY"
  echo "[$(date +%H:%M:%S)] $s rc=$rc elapsed=$((t1-t0))s"
}

if [ "$MODE" = "full" ]; then
  echo "[0] external raw prep (python)"
  python "$SCRIPT_DIR/00_prepare_external_raw.py" \
      --raw-dir "$PROJ_ROOT/01_data/raw/geo" \
      --runtime "$PROJ_ROOT" \
      > "$PROJ_ROOT/06_logs/00_prepare_external_raw.log" 2>&1
  echo "    -> external prep exit=$?"

  echo "[1] S02 rebuild from raw TCGA matrices"
  export SLC_S02_OVERWRITE=1
  run S02_build_dataset.R
fi

# Probe annotation is now derived from the matrix probe universe (392,346), not
# from a probe-unfiltered S04b run, so no cold-start bootstrap is needed.
# Order matters: S03 -> S04b (applies keep_main, then missingness) -> S03b, which
# annotates the DMPs that S04b actually reported.
echo "[2] probe annotation -> final S04b -> DMP annotation"
run S03_probe_annotation.R
run S04b_status.R
run S03b_annotate_dmp.R

echo "[3] core analyses"
# NOTE: L2b must precede F5C -- F5C reads l2b_lambda_summary.csv / l2b_permutation_summary.csv.
for s in S04_dose_model.R S04c_adjacent.R S04d_panel_purity_sensitivity.R \
         S04e_subset_correlations.R \
         F1_cohort_flow.R F2_main_effects.R \
         F3_dose_null.R F4B_never_overlay.R L2b_adjusted_lambda.R F5C_singleprobe_null.R \
         L0_composition_adjustment.R L1_freeman2016_reanalysis.R; do
  run "$s"
done

echo "[4] external validation + figures"
for s in F6a_external_base_tcga.R F6b_external_validation_gse39279.R \
         F6c_internal_replication.R F6f_blood_reversibility_gse50660.R \
         F6d_validation_figure.R F6e_external_figure.R F6g_blood_figure.R \
         S90_export_supplementary.R _diag_compartment.R _diag_immune_dose.R \
         F_extra_missing_panels.R; do
  run "$s"
done

echo "[5] submission exports"
python "$SCRIPT_DIR/export_figures_tiff.py" \
    > "$PROJ_ROOT/06_logs/export_figures_tiff.log" 2>&1
echo "    -> export_figures_tiff.py exit=$?"
python "$SCRIPT_DIR/export_supp_s8_s9.py" \
    > "$PROJ_ROOT/06_logs/export_supp_s8_s9.log" 2>&1
echo "    -> export_supp_s8_s9.py exit=$?"
echo "DONE — summary: $SUMMARY"
