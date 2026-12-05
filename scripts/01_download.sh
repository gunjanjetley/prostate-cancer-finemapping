#!/usr/bin/env bash
# =============================================================================
# Step 1: Download prostate cancer GWAS summary statistics (Wang et al. 2023)
#
#   European ancestry : GWAS Catalog GCST90274714
#   African ancestry  : GWAS Catalog GCST90274715
#
# The script looks inside each study's folder on the GWAS Catalog FTP site and
# downloads the harmonised file (*.h.tsv.gz, GRCh38, standard column names) if
# one exists, otherwise the submitted *.tsv.gz file. It also saves the metadata
# (.yaml) file that describes the study.
#
# Usage (from the repository root):   bash scripts/01_download.sh
# Output: data/raw/EUR.tsv.gz, data/raw/AFR.tsv.gz (+ the original file names)
# =============================================================================
set -euo pipefail

BASE="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90274001-GCST90275000"
OUT="data/raw"
mkdir -p "$OUT"

# List the file links in an FTP/HTTP directory page (retries if the server is busy)
list_files () {
  curl -sL --retry 5 --retry-delay 5 --retry-all-errors "$1" \
    | grep -o 'href="[^"]*"' | sed -e 's/^href="//' -e 's/"$//'
}

# Download one file. The EBI server sometimes refuses a connection briefly, so:
#   - each attempt retries up to 5 times, 10 s apart
#   - if HTTPS still fails, try plain HTTP, then FTP (same file, same server)
download () {
  local url="$1" dest="$2" path="${1#https://}"
  for proto in https http ftp; do
    echo "    trying $proto://$path"
    if curl -L --fail --retry 5 --retry-delay 10 --retry-all-errors \
            -o "$dest.part" "$proto://$path"; then
      mv "$dest.part" "$dest"     # only keep the file once it is complete
      return 0
    fi
  done
  echo "ERROR: could not download $url" >&2
  echo "       Download it in a browser and put it at $dest, then re-run this script." >&2
  return 1
}

# ancestry label : GWAS Catalog accession
for pair in EUR:GCST90274714 AFR:GCST90274715; do
  anc="${pair%%:*}"
  acc="${pair##*:}"
  dir="$BASE/$acc"

  if [ -s "$OUT/$anc.tsv.gz" ]; then
    echo "[$anc] $OUT/$anc.tsv.gz already exists, skipping download."
    continue
  fi

  # Prefer the harmonised file
  file="$(list_files "$dir/harmonised/" | grep -E '\.h\.tsv\.gz$' | head -n 1 || true)"
  if [ -n "$file" ]; then
    url="$dir/harmonised/$file"
  else
    file="$(list_files "$dir/" | grep -E '\.tsv\.gz$' | head -n 1 || true)"
    url="$dir/$file"
  fi

  if [ -z "$file" ]; then
    echo "[$anc] ERROR: no .tsv.gz file found at $dir" >&2
    echo "       Open that address in a browser to check the file name." >&2
    exit 1
  fi

  echo "[$anc] downloading $url"
  download "$url" "$OUT/$anc.tsv.gz"

  # Study metadata (sample size, genome build, ancestry), for the README / write-up
  meta="$(list_files "$dir/" | grep -E '\.ya?ml$' | head -n 1 || true)"
  if [ -n "$meta" ]; then
    curl -sL -o "$OUT/${anc}_${meta}" "$dir/$meta"
  fi
  echo "[$anc] saved as $OUT/$anc.tsv.gz (source file: $file)"
done

echo "Done. Next: python scripts/02_clean.py"
