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
# is downloaded in N_PARTS byte ranges at the same time and then joined. Stalled
# pieces are resumed automatically, and an interrupted run continues where it stopped. The
# joined file is checked with `gzip -t` so a broken download is never used.
# If the server does not allow ranges, it falls back to a normal download.
#
# Usage (from the repository root):   bash scripts/01_download.sh
# Output: data/raw/EUR.tsv.gz, data/raw/AFR.tsv.gz
#         (skipped if both files are already in ~/P00_Final_Project_Data)
#
# If your computer cannot reach the EBI server (some cloud workspaces block it),
# download the two URLs in a web browser, rename them EUR.tsv.gz and AFR.tsv.gz,
# and put them in data/raw/. This script then skips the download.
# =============================================================================
set -euo pipefail

# The course keeps project data in the CoCalc folder ~/P00_Final_Project_Data.
# If both files are already there, there is nothing to download: step 2 reads them
# from that folder directly.
COURSE_DIR="$HOME/P00_Final_Project_Data"
if [ -s "$COURSE_DIR/EUR.tsv.gz" ] && [ -s "$COURSE_DIR/AFR.tsv.gz" ]; then
  echo "Found EUR.tsv.gz and AFR.tsv.gz in $COURSE_DIR - no download needed."
  echo "Done. Next: python scripts/02_clean.py"
  exit 0
fi

BASE="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90274001-GCST90275000"
OUT="data/raw"
N_PARTS=8
mkdir -p "$OUT"

# ancestry label : path of the harmonised file under BASE
FILES="EUR:GCST90274714/harmonised/GCST90274714.h.tsv.gz
AFR:GCST90274715/harmonised/GCST90274715.h.tsv.gz"

CURL="curl -sL --fail --retry 5 --retry-delay 10 --retry-all-errors --connect-timeout 20 --speed-limit 1024 --speed-time 60"

# File size in bytes from the server's headers (empty if unknown).
# Each request gives up after 20 s and is retried, so a slow server cannot hang it.
remote_size () {
  local n="" i
  for i in 1 2 3 4 5 6; do
    n="$(curl -sIL --connect-timeout 15 --max-time 20 "$1" | tr -d '\r' \
         | awk 'tolower($1)=="content-length:" {n=$2} END {print n}')"
    if [ -n "$n" ]; then break; fi
    echo "    (server slow to answer, retry $i of 6)" >&2
    sleep 5
  done
  echo "$n"
}

# Download one byte range [start, end] into a .part file, resuming if it stalls.
# A connection slower than 1 KB/s for 30 s is dropped and the range is
# re-requested from the first missing byte, so a stuck piece cannot hang forever.
# Existing .part files from an interrupted run are kept and continued.
fetch_part () {
  local url="$1" part="$2" start="$3" end="$4" want have tries=0
  want=$(( end - start + 1 ))
  touch "$part"
  while :; do
    have="$(wc -c < "$part" | tr -d ' ')"
    if [ "$have" -ge "$want" ]; then return 0; fi
    tries=$(( tries + 1 ))
    if [ "$tries" -gt 40 ]; then return 1; fi
    curl -sL --fail --connect-timeout 20 --speed-limit 1024 --speed-time 30 \
         -r "$(( start + have ))-$end" "$url" >> "$part" || sleep 5
  done
}

# Download one file in N_PARTS parallel byte ranges, then join them in order.
parallel_download () {
  local url="$1" dest="$2" size chunk i start end pids=() reporter got
  size="$(remote_size "$url")"
  if [ -z "$size" ] || [ "$size" -le 0 ]; then return 1; fi
  echo "    size: $((size / 1024 / 1024)) MB, downloading in $N_PARTS parts at once"
  chunk=$(( (size + N_PARTS - 1) / N_PARTS ))
  for ((i = 0; i < N_PARTS; i++)); do
    start=$(( i * chunk ))
    end=$(( start + chunk - 1 )); [ "$end" -ge "$size" ] && end=$(( size - 1 ))
    fetch_part "$url" "$dest.part$i" "$start" "$end" &
    pids+=($!)
  done
  # Print progress every 30 s while the parts download
  ( while sleep 30; do
      got="$(wc -c "$dest".part* 2>/dev/null | tail -n 1 | awk '{print $1}')"
      echo "    ... $(( got / 1024 / 1024 )) of $(( size / 1024 / 1024 )) MB"
    done ) &
  reporter=$!
  local ok=0
  for p in "${pids[@]}"; do wait "$p" || ok=1; done
  kill "$reporter" 2>/dev/null || true
  if [ "$ok" -ne 0 ]; then return 1; fi
  for ((i = 0; i < N_PARTS; i++)); do cat "$dest.part$i"; done > "$dest.tmp"
  # The joined file must have the full size and be a valid gzip file
  if [ "$(wc -c < "$dest.tmp" | tr -d ' ')" -ne "$size" ] || ! gzip -t "$dest.tmp" 2>/dev/null; then
    echo "    joined file is incomplete or corrupt; delete $dest.part* and re-run" >&2
    rm -f "$dest.tmp" 2>/dev/null || true
    return 1
  fi
  mv "$dest.tmp" "$dest"
  rm -f "$dest".part* 2>/dev/null || true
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
