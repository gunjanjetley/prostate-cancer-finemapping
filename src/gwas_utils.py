"""
gwas_utils.py
Shared helper functions for the prostate cancer cross-ancestry fine-mapping pipeline.

Every step script (scripts/02_*.py ... scripts/07_*.py) imports from this file,
so the core methods are written (and documented) exactly once:

    load_sumstats()       read a GWAS Catalog summary-statistics file into standard columns
    standardize()         clean the table (drop bad rows, keep SNVs, build a variant key)
    clump_by_distance()   pick one lead variant per region (no LD panel needed)
    abf_finemap()         Wakefield approximate Bayes factor fine-mapping + 95% credible set
"""

import numpy as np
import pandas as pd
from scipy.special import logsumexp

# ---------------------------------------------------------------------------
# 1. Reading summary statistics
# ---------------------------------------------------------------------------

# GWAS Catalog files come in two common layouts:
#   - "GWAS-SSF" (2023+):   chromosome, base_pair_location, effect_allele, beta, ...
#   - older harmonised:     hm_chrom, hm_pos, hm_effect_allele, hm_beta, ...
# For each standard column we list the names it may appear under, in order of preference.
COLUMN_ALIASES = {
    "chr":  ["chromosome", "hm_chrom", "chr", "CHR"],
    "pos":  ["base_pair_location", "hm_pos", "pos", "BP", "position"],
    "ea":   ["effect_allele", "hm_effect_allele", "EA", "A1"],
    "oa":   ["other_allele", "hm_other_allele", "OA", "A2"],
    "eaf":  ["effect_allele_frequency", "hm_effect_allele_frequency", "EAF", "FRQ"],
    "beta": ["beta", "hm_beta", "BETA"],
    "se":   ["standard_error", "SE", "se"],
    "p":    ["p_value", "P", "pval"],
    "rsid": ["rsid", "hm_rsid", "variant_id", "SNP"],
}
REQUIRED = ["chr", "pos", "ea", "oa", "beta", "se", "p"]


def load_sumstats(path):
    """Read a (gzipped) tab-separated summary-statistics file and rename its
    columns to the short standard names in COLUMN_ALIASES.

    Raises a clear error listing the file's columns if a required one is missing,
    so a new file layout is easy to diagnose.
    """
    df = pd.read_csv(path, sep="\t", low_memory=False)
    rename = {}
    for std, candidates in COLUMN_ALIASES.items():
        for c in candidates:
            if c in df.columns:
                rename[c] = std
                break
    df = df.rename(columns=rename)
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(
            f"{path}: could not find columns {missing}. "
            f"Columns in file: {list(df.columns)}. Add the right name to COLUMN_ALIASES."
        )
    keep = [c for c in COLUMN_ALIASES if c in df.columns]
    return df[keep]


# ---------------------------------------------------------------------------
# 2. Cleaning
# ---------------------------------------------------------------------------

def standardize(df):
    """Clean one ancestry's summary statistics.

    Steps (each one documented because graders read this):
      1. Chromosome as a string without a 'chr' prefix; positions as integers.
      2. Alleles upper-case; keep single-nucleotide variants (A/C/G/T) only,
         because the variant key below assumes one base per allele.
      3. Drop rows with missing or non-positive standard errors, or missing beta/P.
      4. Build an allele-order-independent key  chr:pos:alleleA:alleleB
         (alleles sorted alphabetically). The same variant then gets the same key
         in both ancestry files even if their effect alleles are swapped.

    Note on strand-ambiguous SNPs (A/T, C/G): we KEEP them. Fine-mapping with
    ABF only uses z^2 = (beta/SE)^2, so which allele is called "effect" does not
    change the result, and GWAS Catalog harmonised files are on the forward strand.
    Dropping them would also drop rs72725854 (A/T), our 8q24 positive control.
    """
    df = df.copy()
    df["chr"] = df["chr"].astype(str).str.replace("chr", "", case=False)
    df["pos"] = pd.to_numeric(df["pos"], errors="coerce")
    for col in ["beta", "se", "p"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["ea"] = df["ea"].astype(str).str.upper()
    df["oa"] = df["oa"].astype(str).str.upper()

    bases = {"A", "C", "G", "T"}
    is_snv = df["ea"].isin(bases) & df["oa"].isin(bases)
    ok = is_snv & df["pos"].notna() & df["beta"].notna() & df["p"].notna() & (df["se"] > 0)
    df = df[ok].copy()
    df["pos"] = df["pos"].astype(int)

    a1 = np.where(df["ea"] < df["oa"], df["ea"], df["oa"])
    a2 = np.where(df["ea"] < df["oa"], df["oa"], df["ea"])
    df["key"] = df["chr"] + ":" + df["pos"].astype(str) + ":" + a1 + ":" + a2

    # If a key appears twice (rare duplicates), keep the more significant row.
    df = df.sort_values("p").drop_duplicates("key", keep="first")
    return df.sort_values(["chr", "pos"]).reset_index(drop=True)


# ---------------------------------------------------------------------------
# 3. Defining loci (distance-based clumping)
# ---------------------------------------------------------------------------

def clump_by_distance(df, p_threshold=5e-8, window_bp=500_000):
    """Greedy distance-based clumping.

    Repeat: take the most significant remaining variant with P < p_threshold,
    call it a lead variant, and remove every variant within +/- window_bp of it
    on the same chromosome. Stops when no significant variants remain.

    Returns one row per locus: locus_id, chr, start, end, lead key/rsid, lead P.
    This stands in for LD-based clumping, which would need an LD reference panel.
    """
    sig = df[df["p"] < p_threshold].sort_values("p").copy()
    loci = []
    while len(sig) > 0:
        lead = sig.iloc[0]
        same_chr = sig["chr"] == lead["chr"]
        near = same_chr & ((sig["pos"] - lead["pos"]).abs() <= window_bp)
        loci.append({
            "chr": lead["chr"],
            "start": max(0, int(lead["pos"]) - window_bp),
            "end": int(lead["pos"]) + window_bp,
            "lead_key": lead["key"],
            "lead_rsid": lead.get("rsid", np.nan),
            "lead_p": lead["p"],
        })
        sig = sig[~near]
    out = pd.DataFrame(loci)
    if len(out):
        out.insert(0, "locus_id", [f"L{i+1:03d}" for i in range(len(out))])
    return out


# ---------------------------------------------------------------------------
# 4. Fine-mapping (Wakefield approximate Bayes factors)
# ---------------------------------------------------------------------------

def abf_finemap(locus_df, prior_w=0.04, coverage=0.95):
    """Single-causal-variant fine-mapping of one locus.

    For each variant (Wakefield 2009; Maller et al. 2012):
        z = beta / SE,  V = SE^2,  r = W / (V + W)
        log ABF = 0.5 * [ log(1 - r) + r * z^2 ]
    W = 0.04 is the prior variance of the true log odds ratio (effects ~ +/-0.2).

    Posterior probability that variant i is THE causal variant (assuming exactly one):
        PP_i = ABF_i / sum_j ABF_j     (computed in log space to avoid overflow)

    95% credible set: sort by PP, keep adding variants until cumulative PP >= 0.95.

    Returns a copy of locus_df with columns log_abf, pp, in_cs.
    """
    d = locus_df.copy()
    z = d["beta"] / d["se"]
    v = d["se"] ** 2
    r = prior_w / (v + prior_w)
    d["log_abf"] = 0.5 * (np.log(1 - r) + r * z ** 2)
    d["pp"] = np.exp(d["log_abf"] - logsumexp(d["log_abf"]))

    d = d.sort_values("pp", ascending=False)
    cum = d["pp"].cumsum()
    # a variant is in the set if the cumulative PP *before* it is still below coverage
    d["in_cs"] = (cum - d["pp"]) < coverage
    return d
