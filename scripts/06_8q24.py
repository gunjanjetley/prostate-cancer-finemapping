"""
Step 6: 8q24 showcase - an African-ancestry-specific risk signal.

rs72725854 (8q24) has a risk allele at ~6% frequency only in men of African
ancestry and is the strongest known prostate cancer GWAS signal in that
population (Darst et al. 2020). It is our positive control for "a signal that
European-only data cannot detect".

This script finds rs72725854 in each cleaned file, reports its statistics,
and extracts +/- 1 Mb around it from both ancestries for the regional plot.

Input : data/clean/{EUR,AFR}_clean.pkl
Output: results/8q24_region.tsv      variants in the window, both ancestries
        results/8q24_rs72725854.tsv  the variant's row in each ancestry (or "absent")

Usage:  python scripts/06_8q24.py
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from gwas_utils import load_clean, rsid_text  # noqa: E402

RSNUM = 72725854            # rs72725854, stored as a number in the cleaned files
HALF_WINDOW = 1_000_000     # +/- 1 Mb for the regional plot

data = {anc: load_clean(anc) for anc in ["EUR", "AFR"]}

hit = data["AFR"][data["AFR"]["rsnum"] == RSNUM]
if hit.empty:
    raise SystemExit("rs72725854 not found in the AFR file (no rsID column, or the variant "
                     "was removed in cleaning). Look up its GRCh38 position and set it here.")
center = int(hit["pos"].iloc[0])
chrom = str(hit["chr"].iloc[0])

rows, var_rows = [], []
for anc, df in data.items():
    win = df[(df["chr"] == chrom) &
             (df["pos"].between(center - HALF_WINDOW, center + HALF_WINDOW))].copy()
    win["rsid"] = rsid_text(win["rsnum"].values)
    rows.append(win.assign(ancestry=anc).drop(columns="rsnum"))

    v = df[df["rsnum"] == RSNUM]
    if v.empty:
        var_rows.append({"ancestry": anc, "status": "absent from file"})
    else:
        r = v.iloc[0]
        var_rows.append({"ancestry": anc, "status": "present", "chr": chrom, "pos": r["pos"],
                         "effect_allele": r["ea"], "other_allele": r["oa"], "eaf": r["eaf"],
                         "beta": r["beta"], "se": r["se"], "p": r["p"]})

pd.concat(rows).to_csv("results/8q24_region.tsv", sep="\t", index=False)
pd.DataFrame(var_rows).to_csv("results/8q24_rs72725854.tsv", sep="\t", index=False)
print(pd.DataFrame(var_rows).to_string(index=False))
print(f"Window chr{chrom}:{center - HALF_WINDOW:,}-{center + HALF_WINDOW:,}. "
      "Saved results/8q24_region.tsv. Next: python scripts/07_figure.py")
