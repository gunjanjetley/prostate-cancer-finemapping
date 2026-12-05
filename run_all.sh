#!/usr/bin/env bash
# Run the whole pipeline, step 1 to step 7, from the repository root.
#   bash run_all.sh
set -euo pipefail
bash scripts/01_download.sh
python3 scripts/02_clean.py
python3 scripts/03_define_loci.py
python3 scripts/04_finemap.py
python3 scripts/05_compare.py
python3 scripts/06_8q24.py
python3 scripts/07_figure.py
echo "All steps finished. Figure: figures/figure1.png"
