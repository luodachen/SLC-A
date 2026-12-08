#!/usr/bin/env bash
# =============================================================================
# download_xena_geo.sh — Download Xena clinical matrices + GEO series matrices
# =============================================================================
# These files have stable direct HTTPS URLs (unlike GDC methylation/clinical,
# which are handled by the Python downloaders). This script downloads them with
# byte-count verification and resume support.
#
# Output (placed under 01_data/raw/xena and 01_data/raw/geo):
#   LUAD_clinicalMatrix, LUSC_clinicalMatrix          (Xena phenotype)
#   GSE39279_series_matrix.txt.gz, GSE50660_series_matrix.txt.gz  (GEO)
#
# Usage: bash 02_scripts/download_xena_geo.sh
# =============================================================================
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJ_ROOT="$(dirname "$SCRIPT_DIR")"
XENA_DEST="$PROJ_ROOT/01_data/raw/xena"
GEO_DEST="$PROJ_ROOT/01_data/raw/geo"
mkdir -p "$XENA_DEST" "$GEO_DEST"

log() { echo "[download] $*"; }

# name | url | expected_bytes | dest_dir
FILES=(
  "LUAD_clinicalMatrix|https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap/LUAD_clinicalMatrix|710194|$XENA_DEST"
  "LUSC_clinicalMatrix|https://tcga.xenahubs.net/download/TCGA.LUSC.sampleMap/LUSC_clinicalMatrix|604901|$XENA_DEST"
  "GSE39279_series_matrix.txt.gz|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE39nnn/GSE39279/matrix/GSE39279_series_matrix.txt.gz|882663783|$GEO_DEST"
  "GSE50660_series_matrix.txt.gz|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50660/matrix/GSE50660_series_matrix.txt.gz|604598383|$GEO_DEST"
)

# On Windows Git Bash, curl may fail with CRYPT_E_REVOCATION_OFFLINE unless the
# revocation check is disabled; --ssl-no-revoke handles that and is harmless on
# other platforms.
CURL_SSL="--ssl-no-revoke"

FAIL=0
for row in "${FILES[@]}"; do
  IFS='|' read -r name url expect dest <<< "$row"
  out="$dest/$name"

  if [ -f "$out" ]; then
    got=$(stat -c %s "$out" 2>/dev/null || echo 0)
    if [ "$got" -eq "$expect" ]; then
      log "[ok] $name (already complete)"
      continue
    fi
    log "[resume] $name (have $got / $expect bytes)"
  else
    log "[download] $name ($expect bytes)"
  fi

  curl -L -C - $CURL_SSL --retry 10 --retry-delay 5 --retry-all-errors \
       --connect-timeout 30 -o "$out" "$url" 2>/dev/null
  rc=$?

  got=$(stat -c %s "$out" 2>/dev/null || echo 0)
  if [ "$rc" -ne 0 ] || [ "$got" -ne "$expect" ]; then
    log "[FAILED] $name (rc=$rc, got $got / $expect bytes) — re-run to resume"
    FAIL=$((FAIL+1))
  else
    log "[ok] $name ($got bytes)"
  fi
done

if [ "$FAIL" -eq 0 ]; then
  log "All Xena + GEO files downloaded and verified."
else
  log "$FAIL item(s) failed; re-run to resume."
fi
exit $([ "$FAIL" -eq 0 ] && echo 0 || echo 1)
