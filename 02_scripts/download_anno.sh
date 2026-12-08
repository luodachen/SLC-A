#!/usr/bin/env bash
# =============================================================================
# download_anno.sh — download the Illumina 450K annotation package
# =============================================================================
# S03_probe_annotation.R needs the Bioconductor package
#   IlluminaHumanMethylation450kanno.ilmn12.hg19  (v0.6.1)
# loaded directly from its data/ directory (Locations.rda, Islands.UCSC.rda,
# Other.rda, Manifest.rda, SNPs.147CommonSingle.rda, SNPs.Illumina.rda).
#
# This script downloads the source tarball and unpacks it into the layout the
# pipeline expects. Mirrors (tried in order):
#   1. TUNA (Tsinghua) Bioconductor mirror (fast in China)
#   2. Bioconductor official
#
# Usage: bash 02_scripts/download_anno.sh
# =============================================================================
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJ_ROOT="$(dirname "$SCRIPT_DIR")"
DEST="$PROJ_ROOT/01_data/raw/xena/_anno_tmp"
mkdir -p "$DEST"

PKG="IlluminaHumanMethylation450kanno.ilmn12.hg19"
VER="0.6.1"
TARBALL="${PKG}_${VER}.tar.gz"

URLS=(
  "https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/release/data/annotation/src/contrib/${TARBALL}"
  "https://bioconductor.org/packages/release/data/annotation/src/contrib/${TARBALL}"
)

log() { echo "[anno] $*"; }

CURL_SSL="--ssl-no-revoke"

# If already unpacked, done.
if [ -f "$DEST/$PKG/data/Locations.rda" ]; then
  log "[ok] annotation package already unpacked."
  exit 0
fi

ok=0
for url in "${URLS[@]}"; do
  log "trying: $url"
  if curl -L $CURL_SSL --retry 5 --retry-delay 3 -o "$DEST/$TARBALL" "$url" 2>/dev/null; then
    if tar -tzf "$DEST/$TARBALL" >/dev/null 2>&1; then
      ok=1
      break
    fi
  fi
  log "  (failed, trying next mirror)"
done

if [ "$ok" -ne 1 ]; then
  log "ERROR: could not download the annotation package. Manual download:"
  log "  ${URLS[0]}"
  exit 1
fi

tar -xzf "$DEST/$TARBALL" -C "$DEST"
# The tarball may unpack to a top-level directory of the package name.
if [ ! -d "$DEST/$PKG/data" ]; then
  # Some mirrors wrap it differently; try to locate the data dir.
  found=$(find "$DEST" -maxdepth 2 -name "Locations.rda" -print -quit)
  if [ -n "$found" ]; then
    datadir=$(dirname "$found")
    mkdir -p "$DEST/$PKG"
    mv "$(dirname "$datadir")" "$DEST/$PKG/data" 2>/dev/null || true
  fi
fi

if [ -f "$DEST/$PKG/data/Locations.rda" ]; then
  log "[ok] annotation package ready at $DEST/$PKG/data/"
  rm -f "$DEST/$TARBALL"
else
  log "ERROR: unpack failed. Expected $DEST/$PKG/data/Locations.rda"
  exit 1
fi
