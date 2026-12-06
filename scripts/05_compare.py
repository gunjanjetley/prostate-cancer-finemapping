"""
Step 5: Compare fine-mapping results between ancestries, locus by locus.

Only loci with a signal in BOTH ancestries are compared. For each we record:
  - credible-set size in EUR and AFR
  - overlap: do the two 95% credible sets share at least one variant?
  - whether AFR's set is smaller, equal or larger
  - how strong the AFR signal is (its best P at the locus)

Test: Wilcoxon signed-rank test on paired credible-set sizes (EUR vs AFR).

Why stratify by AFR signal strength: a credible set is wider when the signal is
weak (larger standard errors -> flatter posterior probabilities). The African
sample is much smaller, so many AFR signals are weak. Comparing only loci where
the AFR signal is genome-wide significant (P < 5e-8) separates "less statistical
power" from "shorter LD blocks". Results are reported for all loci and for the
strong-AFR-signal subset.

Input : results/finemap_summary.tsv, results/credible_sets.tsv
Output: results/comparison.tsv         one row per shared locus
        results/comparison_summary.tsv headline numbers for the write-up

Usage:  python scripts/05_compare.py
"""
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

STRONG_P = 5e-8   # "strong" AFR signal = genome-wide significant in AFR

summ = pd.read_csv("results/finemap_summary.tsv", sep="\t")
cs = pd.read_csv("results/credible_sets.tsv", sep="\t")

# Wide table: one row per locus, EUR and AFR side by side
sig = summ[summ["has_signal"]]
wide = sig.pivot(index="locus_id", columns="ancestry", values="cs_size").dropna()
wide.columns = [f"cs_size_{c}" for c in wide.columns]
wide = wide.astype(int).reset_index()
afr_p = summ[summ["ancestry"] == "AFR"].set_index("locus_id")["min_p"]
wide["min_p_AFR"] = wide["locus_id"].map(afr_p)
wide["afr_signal"] = np.where(wide["min_p_AFR"] < STRONG_P,
                              "strong (P < 5e-8)", "moderate (5e-8 to 1e-6)")


def overlap(locus):
    """Number of variants shared by the EUR and AFR 95% credible sets."""
    eur = set(cs[(cs.locus_id == locus) & (cs.ancestry == "EUR")]["key"])
    afr = set(cs[(cs.locus_id == locus) & (cs.ancestry == "AFR")]["key"])
    return len(eur & afr)


wide["n_shared_variants"] = wide["locus_id"].map(overlap)
wide["sets_overlap"] = wide["n_shared_variants"] > 0
diff = wide["cs_size_AFR"] - wide["cs_size_EUR"]
wide["afr_vs_eur"] = np.select([diff < 0, diff > 0], ["AFR smaller", "AFR larger"], "equal")
wide.to_csv("results/comparison.tsv", sep="\t", index=False)


def describe(sub, label):
    """Headline numbers for one group of loci."""
    n = len(sub)
    p = np.nan
    if n >= 6 and (sub["cs_size_EUR"] != sub["cs_size_AFR"]).any():
        p = wilcoxon(sub["cs_size_EUR"], sub["cs_size_AFR"]).pvalue
    return {
        "loci": label,
        "n_loci": n,
        "median_cs_EUR": sub["cs_size_EUR"].median() if n else np.nan,
        "median_cs_AFR": sub["cs_size_AFR"].median() if n else np.nan,
        "AFR_smaller": int((sub["afr_vs_eur"] == "AFR smaller").sum()),
        "equal": int((sub["afr_vs_eur"] == "equal").sum()),
        "AFR_larger": int((sub["afr_vs_eur"] == "AFR larger").sum()),
        "sets_overlap": int(sub["sets_overlap"].sum()),
        "wilcoxon_p": p,
    }


rows = [describe(wide, "all loci with an AFR signal (P < 1e-6)"),
        describe(wide[wide["min_p_AFR"] < STRONG_P], "strong AFR signal (P < 5e-8)"),
        describe(wide[wide["min_p_AFR"] >= STRONG_P], "moderate AFR signal (5e-8 to 1e-6)")]
headline = pd.DataFrame(rows)
headline.insert(0, "european_loci_total", int(summ["locus_id"].nunique()))
headline.to_csv("results/comparison_summary.tsv", sep="\t", index=False)

pd.set_option("display.width", 200)
print(headline.drop(columns="european_loci_total").to_string(index=False))
print(f"(out of {summ['locus_id'].nunique()} European loci)")
print("Saved results/comparison.tsv and results/comparison_summary.tsv. "
      "Next: python scripts/06_8q24.py")
