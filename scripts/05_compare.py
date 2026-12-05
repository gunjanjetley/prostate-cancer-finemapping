"""
Step 5: Compare fine-mapping results between ancestries, locus by locus.

Only loci with a signal in BOTH ancestries are compared. For each we record:
  - credible-set size in EUR and AFR
  - overlap: do the two 95% credible sets share at least one variant?
  - whether AFR's set is smaller, equal or larger

Test: Wilcoxon signed-rank test on paired credible-set sizes (EUR vs AFR).
It asks whether AFR sets tend to be smaller, without assuming normality.

Input : results/finemap_summary.tsv, results/credible_sets.tsv
Output: results/comparison.tsv        one row per shared locus
        results/comparison_summary.tsv headline numbers for the write-up

Usage:  python scripts/05_compare.py
"""
import pandas as pd
from scipy.stats import wilcoxon

summ = pd.read_csv("results/finemap_summary.tsv", sep="\t")
cs = pd.read_csv("results/credible_sets.tsv", sep="\t")

# Wide table: one row per locus, EUR and AFR side by side
sig = summ[summ["has_signal"]]
wide = sig.pivot(index="locus_id", columns="ancestry", values="cs_size").dropna()
wide.columns = [f"cs_size_{c}" for c in wide.columns]
wide = wide.astype(int).reset_index()

# Overlap of the two credible sets (shared variant keys)
def overlap(locus):
    eur = set(cs[(cs.locus_id == locus) & (cs.ancestry == "EUR")]["key"])
    afr = set(cs[(cs.locus_id == locus) & (cs.ancestry == "AFR")]["key"])
    return len(eur & afr)

wide["n_shared_variants"] = wide["locus_id"].map(overlap)
wide["sets_overlap"] = wide["n_shared_variants"] > 0
wide["afr_vs_eur"] = pd.cut(wide["cs_size_AFR"] - wide["cs_size_EUR"],
                            bins=[-float("inf"), -1, 0, float("inf")],
                            labels=["AFR smaller", "equal", "AFR larger"])
wide.to_csv("results/comparison.tsv", sep="\t", index=False)

n_loci = int(summ["locus_id"].nunique())
n_afr_signal = int(summ[(summ.ancestry == "AFR") & summ.has_signal].shape[0])
n = len(wide)
if n >= 6 and (wide["cs_size_EUR"] != wide["cs_size_AFR"]).any():
    stat, p = wilcoxon(wide["cs_size_EUR"], wide["cs_size_AFR"])
else:
    stat, p = float("nan"), float("nan")

headline = pd.DataFrame([
    ("European loci (step 3)", n_loci),
    ("Loci with an AFR signal", n_afr_signal),
    ("Loci compared (signal in both)", n),
    ("Median 95% credible-set size, EUR", wide["cs_size_EUR"].median() if n else None),
    ("Median 95% credible-set size, AFR", wide["cs_size_AFR"].median() if n else None),
    ("Loci where AFR set is smaller", int((wide["afr_vs_eur"] == "AFR smaller").sum())),
    ("Loci where AFR set is larger", int((wide["afr_vs_eur"] == "AFR larger").sum())),
    ("Loci whose sets overlap", int(wide["sets_overlap"].sum())),
    ("Wilcoxon signed-rank P (EUR vs AFR set size)", p),
], columns=["measure", "value"])
headline.to_csv("results/comparison_summary.tsv", sep="\t", index=False)
print(headline.to_string(index=False))
print("Next: python scripts/06_8q24.py")
