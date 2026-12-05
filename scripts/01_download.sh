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
# Usage (from the repository root):   bash scripts/01_download.sh
# Output: data/raw/EUR.tsv.gz, data/raw/AFR.tsv.gz
#
# If your computer cannot reach the EBI server (some cloud workspaces block it),
# download the two URLs below in a web browser, rename them EUR.tsv.gz and
# AFR.tsv.gz, and put them in data/raw/. This script then skips the download.
# =============================================================================
set -euo pipefail

BASE="ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90274001-GCST90275000"
OUT="data/raw"
mkdir -p "$OUT"

# ancestry label : path of the harmonised file on the GWAS Catalog server
FILES="EUR:GCST90274714/harmonised/GCST90274714.h.tsv.gz
AFR:GCST90274715/harmonised/GCST90274715.h.tsv.gz"

# Download one file. The EBI server sometimes refuses connections briefly, so:
#   - each attempt retries up to 5 times, 10 s apart
#   - if HTTPS still fails, try plain HTTP, then FTP (same file, same server)
#   - the file is written as *.part and only renamed once it is complete
download () {
  local path="$1" dest="$2"
  for proto in https http ftp; do
    echo "    trying $proto://$path"
    if curl -L --fail --retry 5 --retry-delay 10 --retry-all-errors \
            -o "$dest.part" "$proto://$path"; then
      mv "$dest.part" "$dest"
      return 0
    fi
  done
  rm -f "$dest.part" 2>/dev/null || true
  echo "ERROR: could not download https://$path" >&2
  echo "       Download it in a browser, save it as $dest, then re-run this script." >&2
  return 1
}

echo "$FILES" | while IFS=: read -r anc path; do
  dest="$OUT/$anc.tsv.gz"
  if [ -s "$dest" ]; then
    echo "[$anc] $dest already exists, skipping download."
    continue
  fi
  echo "[$anc] downloading $(basename "$path")"
  download "$BASE/$path" "$dest"
  echo "[$anc] saved as $dest"
done

echo "Done. Next: python scripts/02_clean.py"
