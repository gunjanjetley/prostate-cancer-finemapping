"""
Step 2: Clean the European (EUR) and African (AFR) summary statistics.

Each file (~15-25 million variants) is read in chunks to limit memory; see
src/gwas_utils.load_and_clean for the exact cleaning rules.

Input : data/raw/EUR.tsv.gz, data/raw/AFR.tsv.gz      (from step 1)
Output: data/clean/EUR_clean.pkl, data/clean/AFR_clean.pkl
        (pandas pickle: fast to reload and keeps compact column types)
        results/02_cleaning_counts.tsv                 (rows kept, per ancestry)

Usage (from the repository root):  python scripts/02_clean.py
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from gwas_utils import find_columns, load_and_clean  # noqa: E402

os.makedirs("data/clean", exist_ok=True)
os.makedirs("results", exist_ok=True)

counts = []
for anc in ["EUR", "AFR"]:
    raw_path = f"data/raw/{anc}.tsv.gz"
    print(f"[{anc}] columns used: {find_columns(raw_path)}")
    clean, c = load_and_clean(raw_path)
    clean.to_pickle(f"data/clean/{anc}_clean.pkl")

    c["ancestry"] = anc
    c["genome_wide_significant"] = int((clean["p"] < 5e-8).sum())
    c["with_rsid"] = int((clean["rsnum"] >= 0).sum())
    counts.append(c)
    print(f"[{anc}] {c['rows_raw']:,} rows -> {c['rows_clean']:,} clean SNVs "
          f"({c['genome_wide_significant']:,} with P < 5e-8). "
          f"Memory: {clean.memory_usage(deep=True).sum() / 1e9:.1f} GB")
    del clean

pd.DataFrame(counts)[["ancestry", "rows_raw", "rows_clean", "genome_wide_significant",
                      "with_rsid"]].to_csv("results/02_cleaning_counts.tsv", sep="\t",
                                           index=False)
print("Saved results/02_cleaning_counts.tsv. Next: python scripts/03_define_loci.py")
