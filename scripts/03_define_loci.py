"""
Step 3: Define independent risk loci from the European data.

Method: greedy distance-based clumping (see gwas_utils.clump_by_distance).
  - genome-wide significance: P < 5e-8
  - one lead variant per +/- 500 kb window
This avoids needing an LD reference panel, as recommended in the course guide.

Input : data/clean/EUR_clean.pkl
Output: results/loci.tsv   (locus_id, chr, start, end, lead_key, lead_rsid, lead_p)

Usage:  python scripts/03_define_loci.py
"""
import os
import sys


sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from gwas_utils import clump_by_distance, load_clean  # noqa: E402

P_THRESHOLD = 5e-8      # genome-wide significance
WINDOW_BP = 500_000     # +/- 500 kb around each lead variant

eur = load_clean("EUR")
loci = clump_by_distance(eur, p_threshold=P_THRESHOLD, window_bp=WINDOW_BP)
loci.to_csv("results/loci.tsv", sep="\t", index=False)

print(f"{len(loci)} independent European loci at P < {P_THRESHOLD:g} "
      f"(+/- {WINDOW_BP // 1000} kb windows). Saved results/loci.tsv")
print("Next: python scripts/04_finemap.py")
