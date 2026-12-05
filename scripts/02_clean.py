"""
Step 2: Clean the European (EUR) and African (AFR) summary statistics.

Input : data/raw/EUR.tsv.gz, data/raw/AFR.tsv.gz      (from step 1)
Output: data/clean/EUR_clean.tsv.gz, data/clean/AFR_clean.tsv.gz
        results/02_cleaning_counts.tsv                 (rows kept at each stage)

Usage (from the repository root):  python scripts/02_clean.py
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from gwas_utils import load_sumstats, standardize  # noqa: E402

RAW = "data/raw"
CLEAN = "data/clean"
os.makedirs(CLEAN, exist_ok=True)
os.makedirs("results", exist_ok=True)

counts = []
for anc in ["EUR", "AFR"]:
    raw_path = os.path.join(RAW, f"{anc}.tsv.gz")
    print(f"[{anc}] reading {raw_path} ...")
    raw = load_sumstats(raw_path)

    clean = standardize(raw)
    out_path = os.path.join(CLEAN, f"{anc}_clean.tsv.gz")
    clean.to_csv(out_path, sep="\t", index=False)

    n_sig = int((clean["p"] < 5e-8).sum())
    counts.append({"ancestry": anc, "rows_raw": len(raw), "rows_clean": len(clean),
                   "genome_wide_significant": n_sig})
    print(f"[{anc}] {len(raw):,} rows -> {len(clean):,} clean SNVs "
          f"({n_sig:,} with P < 5e-8). Saved {out_path}")

pd.DataFrame(counts).to_csv("results/02_cleaning_counts.tsv", sep="\t", index=False)
print("Done. Next: python scripts/03_define_loci.py")
