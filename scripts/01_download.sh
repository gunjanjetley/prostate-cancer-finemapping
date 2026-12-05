#!/usr/bin/env bash
# =============================================================================
# Step 1: Download prostate cancer GWAS summary statistics (Wang et al. 2023)
#
#   European ancestry : GWAS Catalog GCST90274714
#   African ancestry  : GWAS Catalog GCST90274715
#
# We use the GWAS Catalog *harmonised* files (*.h.tsv.gz): GRCh38 positions,
# forward strand, standard column names.
#
# Speed: the EBI server limits the speed of each single connection, so each file
# is downloaded in N_PARTS byte ranges at the same time and then joined. The
# joined file is checked with `gzip -t` so a broken download is never used.
# If the server does not allow ranges, it falls back to a normal download.
#
# Usage (from the repository root):   bash scripts/01_download.sh
# Output: data/raw/EUR.tsv.gz, data/raw/AFR.tsv.gz
#
# If your computer cannot reach the EBI server (some cloud workspaces block it),
# download the two URLs in a web browser, rename them EUR.tsv.gz and AFR.tsv.gz,
# and put them in data/raw/. This script then skips the download.
# =============================================================================
set -euo pipefail

BASE="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90274001-GCST90275000"
OUT="data/raw"
N_PARTS=8
mkdir -p "$OUT"

# ancestry label : path of the harmonised file under BASE
FILES="EUR:GCST90274714/harmonised/GCST90274714.h.tsv.gz
AFR:GCST90274715/harmonised/GCST90274715.h.tsv.gz"

CURL="curl -sL --fail --retry 5 --retry-delay 10 --retry-all-errors"

# File size in bytes from the server's headers (empty if unknown)
remote_size () {
  curl -sIL --retry 3 "$1" | tr -d '\r' \
    | awk 'tolower($1)=="content-length:" {n=$2} END {print n}'
}

# Download one file in N_PARTS parallel byte ranges, then join them in order.
parallel_download () {
  local url="$1" dest="$2" size chunk i start end pids=()
  size="$(remote_size "$url")"
  if [ -z "$size" ] || [ "$size" -le 0 ]; then return 1; fi
  echo "    size: $((size / 1024 / 1024)) MB, downloading in $N_PARTS parts at once"
  chunk=$(( (size + N_PARTS - 1) / N_PARTS ))
  for ((i = 0; i < N_PARTS; i++)); do
    start=$(( i * chunk ))
    end=$(( start + chunk - 1 )); [ "$end" -ge "$size" ] && end=$(( size - 1 ))
    $CURL -r "$start-$end" -o "$dest.part$i" "$url" &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait "$p" || return 1; done
  for ((i = 0; i < N_PARTS; i++)); do cat "$dest.part$i"; done > "$dest.tmp"
  rm -f "$dest".part* 2>/dev/null || true
  # The joined file must have the full size and be a valid gzip file
  if [ "$(wc -c < "$dest.tmp" | tr -d ' ')" -ne "$size" ] || ! gzip -t "$dest.tmp" 2>/dev/null; then
    echo "    parallel download incomplete or corrupt" >&2
    return 1
  fi
  mv "$dest.tmp" "$dest"
}

# Normal single-connection download (fallback)
single_download () {
  $CURL -o "$1.tmp" "$2" && gzip -t "$1.tmp" && mv "$1.tmp" "$1"
}

echo "$FILES" | while IFS=: read -r anc path; do
  dest="$OUT/$anc.tsv.gz"
  url="$BASE/$path"
  if [ -s "$dest" ]; then
    echo "[$anc] $dest already exists, skipping download."
    continue
  fi
  echo "[$anc] downloading $url"
  if parallel_download "$url" "$dest" || single_download "$dest" "$url"; then
    echo "[$anc] saved and checked: $dest"
  else
    echo "[$anc] ERROR: download failed. Download $url in a browser," >&2
    echo "       save it as $dest, then re-run this script." >&2
    exit 1
  fi
done

echo "Done. Next: python scripts/02_clean.py"
