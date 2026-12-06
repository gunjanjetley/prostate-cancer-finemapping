"""
Step 6: 8q24 showcase - an African-ancestry-specific risk signal.

rs72725854 (8q24) is a tri-allelic site (A > G / T). Its T allele, at ~6%
frequency only in men of African ancestry, is the strongest known prostate
cancer GWAS signal in that population (Darst et al. 2020). It is our positive
control for "a signal that European-only data cannot detect".

Because the site is tri-allelic, a file can contain rs72725854 as an A/G variant,
an A/T variant, or both. We therefore match on the rsID AND the A/T allele pair,
and report what each file contains at that position.

Input : data/clean/{EUR,AFR}_clean.pkl
Output: results/8q24_region.tsv      variants in +/- 1 Mb, both ancestries
                                     (column is_rs72725854_T marks the A/T variant)
        results/8q24_rs72725854.tsv  every rs72725854 row in each file

Usage:  python scripts/06_8q24.py
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from gwas_utils import load_clean, rsid_text  # noqa: E402

RSNUM = 72725854            # rs72725854, stored as a number in the cleaned files
RISK_ALLELES = {"A", "T"}   # the African-specific variant is the A/T allele pair
HALF_WINDOW = 1_000_000     # +/- 1 Mb for the regional plot


def is_risk_variant(df):
    """True for the rs72725854 A/T variant (not its A/G form)."""
    alleles_at = (df["ea"].astype(str).isin(RISK_ALLELES) &
                  df["oa"].astype(str).isin(RISK_ALLELES))
    return (df["rsnum"] == RSNUM) & alleles_at


data = {anc: load_clean(anc) for anc in ["EUR", "AFR"]}

hit = data["AFR"][is_risk_variant(data["AFR"])]
if hit.empty:
    raise SystemExit("rs72725854 (A/T) not found in the AFR file.")
center = int(hit["pos"].iloc[0])
chrom = str(hit["chr"].iloc[0])

rows, var_rows = [], []
for anc, df in data.items():
    win = df[(df["chr"] == chrom) &
             (df["pos"].between(center - HALF_WINDOW, center + HALF_WINDOW))].copy()
    win["rsid"] = rsid_text(win["rsnum"].values)
    win["is_rs72725854_T"] = is_risk_variant(win)
    rows.append(win.assign(ancestry=anc).drop(columns="rsnum"))

    v = df[df["rsnum"] == RSNUM]
    if v.empty:
        var_rows.append({"ancestry": anc, "variant": "rs72725854", "status": "absent from file"})
    for _, r in v.iterrows():
        allele_pair = "/".join(sorted([str(r["ea"]), str(r["oa"])]))
        var_rows.append({"ancestry": anc, "variant": f"rs72725854 {allele_pair}",
                         "status": "African risk variant (A/T)" if allele_pair == "A/T"
                         else "other allele at same site",
                         "pos": int(r["pos"]), "effect_allele": r["ea"],
                         "other_allele": r["oa"], "eaf": r["eaf"], "beta": r["beta"],
                         "odds_ratio": float(np.exp(r["beta"])), "se": r["se"], "p": r["p"]})
    if not is_risk_variant(df).any():
        var_rows.append({"ancestry": anc, "variant": "rs72725854 A/T",
                         "status": "A/T risk variant ABSENT from file"})

pd.concat(rows).to_csv("results/8q24_region.tsv", sep="\t", index=False)
table = pd.DataFrame(var_rows)
table.to_csv("results/8q24_rs72725854.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(table.to_string(index=False))
print(f"Window chr{chrom}:{center - HALF_WINDOW:,}-{center + HALF_WINDOW:,}. "
      "Saved results/8q24_region.tsv. Next: python scripts/07_figure.py")
