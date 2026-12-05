"""
Step 4: Fine-map every locus separately in each ancestry.

For each locus from step 3 and each ancestry (EUR, AFR):
  1. take all variants inside the locus window,
  2. compute Wakefield approximate Bayes factors and posterior probabilities
     (gwas_utils.abf_finemap; assumes ONE causal variant per locus),
  3. build the 95% credible set.

A credible set is only meaningful if the ancestry actually shows a signal at
that locus: with no signal every variant gets a similar PP and the "set" is just
most of the window. So a locus is fine-mapped in an ancestry only if its best
P value there is below SIGNAL_P. Loci without a signal are recorded as such.

Input : results/loci.tsv, data/clean/{EUR,AFR}_clean.tsv.gz
Output: results/finemap_summary.tsv   one row per locus x ancestry
        results/credible_sets.tsv     every variant in every 95% credible set

Usage:  python scripts/04_finemap.py
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from gwas_utils import abf_finemap  # noqa: E402

PRIOR_W = 0.04      # prior variance of true log OR (Wakefield 2009)
COVERAGE = 0.95     # credible-set coverage
SIGNAL_P = 1e-6     # minimum best-P in a locus for it to count as a signal in that ancestry

loci = pd.read_csv("results/loci.tsv", sep="\t", dtype={"chr": str})

summary_rows, cs_rows = [], []
for anc in ["EUR", "AFR"]:
    data = pd.read_csv(f"data/clean/{anc}_clean.tsv.gz", sep="\t", dtype={"chr": str})
    for _, loc in loci.iterrows():
        window = data[(data["chr"] == loc["chr"]) &
                      (data["pos"] >= loc["start"]) & (data["pos"] <= loc["end"])]
        row = {"locus_id": loc["locus_id"], "ancestry": anc, "n_variants": len(window)}

        if len(window) == 0 or window["p"].min() >= SIGNAL_P:
            row.update({"has_signal": False, "min_p": window["p"].min() if len(window) else None})
            summary_rows.append(row)
            continue

        fm = abf_finemap(window, prior_w=PRIOR_W, coverage=COVERAGE)
        cs = fm[fm["in_cs"]]
        top = fm.iloc[0]
        row.update({
            "has_signal": True,
            "min_p": window["p"].min(),
            "cs_size": len(cs),
            "top_key": top["key"],
            "top_rsid": top.get("rsid"),
            "top_pp": top["pp"],
        })
        summary_rows.append(row)

        cs = cs.assign(locus_id=loc["locus_id"], ancestry=anc)
        cs_rows.append(cs[["locus_id", "ancestry", "key", "rsid", "chr", "pos", "p", "pp"]
                          if "rsid" in cs.columns else
                          ["locus_id", "ancestry", "key", "chr", "pos", "p", "pp"]])
    print(f"[{anc}] fine-mapped {sum(r['has_signal'] for r in summary_rows if r['ancestry'] == anc)} "
          f"of {len(loci)} loci (signal threshold P < {SIGNAL_P:g})")

pd.DataFrame(summary_rows).to_csv("results/finemap_summary.tsv", sep="\t", index=False)
pd.concat(cs_rows).to_csv("results/credible_sets.tsv", sep="\t", index=False)
print("Saved results/finemap_summary.tsv and results/credible_sets.tsv")
print("Next: python scripts/05_compare.py")
