"""
Step 6: 8q24 showcase - an African-ancestry-specific risk signal.

rs72725854 (8q24) has a risk allele at ~6% frequency only in men of African
ancestry and is the strongest known prostate cancer GWAS signal in that
population (Darst et al. 2020). It is our positive control for "a signal that
European-only data cannot detect".

This script finds rs72725854 in each cleaned file, reports its statistics,
and extracts +/- 1 Mb around it from both ancestries for the regional plot.

Input : data/clean/{EUR,AFR}_clean.tsv.gz
Output: results/8q24_region.tsv     variants in the window, both ancestries
        results/8q24_rs72725854.tsv  the variant's row in each ancestry (or "absent")

Usage:  python scripts/06_8q24.py
"""
import pandas as pd

RSID = "rs72725854"
HALF_WINDOW = 1_000_000

data = {anc: pd.read_csv(f"data/clean/{anc}_clean.tsv.gz", sep="\t", dtype={"chr": str})
        for anc in ["EUR", "AFR"]}

if "rsid" not in data["AFR"].columns:
    raise SystemExit("No rsid column in the AFR file: look up rs72725854's GRCh38 position "
                     "in dbSNP and set it here by hand.")

hit = data["AFR"][data["AFR"]["rsid"] == RSID]
if hit.empty:
    raise SystemExit(f"{RSID} not found in the AFR file.")
center = int(hit["pos"].iloc[0])
chrom = hit["chr"].iloc[0]

rows, var_rows = [], []
for anc, df in data.items():
    win = df[(df["chr"] == chrom) & (df["pos"].between(center - HALF_WINDOW, center + HALF_WINDOW))]
    rows.append(win.assign(ancestry=anc))
    v = df[df["rsid"] == RSID] if "rsid" in df.columns else df.iloc[0:0]
    if v.empty:
        var_rows.append({"ancestry": anc, "status": "absent from file"})
    else:
        r = v.iloc[0]
        var_rows.append({"ancestry": anc, "status": "present", "eaf": r.get("eaf"),
                         "beta": r["beta"], "se": r["se"], "p": r["p"]})

pd.concat(rows).to_csv("results/8q24_region.tsv", sep="\t", index=False)
pd.DataFrame(var_rows).to_csv("results/8q24_rs72725854.tsv", sep="\t", index=False)
print(pd.DataFrame(var_rows).to_string(index=False))
print("Saved results/8q24_region.tsv. Next: python scripts/07_figure.py")
