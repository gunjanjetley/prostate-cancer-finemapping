# Prostate Cancer Fine-Mapping Across Ancestries — Implementation Plan

Developed with AI assistance (Claude) and revised after instructor feedback, December 2026.
The editable version of this plan lives in a Claude doc; this file is a copy for the repository.

## Goal

This project asks whether African ancestry genetic data locates prostate cancer risk variants more precisely than European data, and whether some risk signals are invisible in European data altogether.

**Why it matters.** Prostate cancer incidence is about 75% higher in African American men than in non-Hispanic White men, yet most prostate cancer GWAS participants are of European ancestry. Risk tools built on European data underperform in the men at highest risk.

**The biology behind the question.** Nearby variants are inherited together in blocks (linkage disequilibrium, LD). The top SNP in a region is often a tag that travels with the true causal variant rather than the cause itself. African ancestry genomes have shorter LD blocks, so they can narrow down which variant in a region is likely causal.

**Scope after instructor feedback.** The project does not claim that causal effects differ between populations, because the causal variants are unknown and LD differs across ancestries. Instead it fine-maps each region separately in each ancestry and compares how sharply each one pinpoints candidate causal variants.

**Hypotheses**

1. African ancestry credible sets are smaller than European ones at shared loci, unless the smaller African sample size outweighs the LD advantage.
2. Some signals, such as rs72725854 at 8q24, are strong in African ancestry data and absent from European data.

## Data

The project uses public GWAS summary statistics from Wang et al. 2023 (Nature Genetics), the multi-ancestry prostate cancer GWAS. No individual-level data is needed.

| File | GWAS Catalog accession | Role |
| --- | --- | --- |
| Cross-ancestry (optional) | GCST90274713 | Sanity check only |
| European ancestry | GCST90274714 | Defines loci; fine-mapped as the comparison |
| African ancestry | GCST90274715 | Fine-mapped at the same loci |

Each file has one row per variant. The columns the analysis needs:

- **chromosome, position** (check the genome build: GRCh37 or GRCh38)
- **effect allele, other allele**
- **effect allele frequency**
- **beta** (log odds ratio) and **standard error**
- **P value**

Open question: confirm both files include beta, SE and allele frequency before running the pipeline. Use the GWAS Catalog "harmonised" version if available, since it has consistent column names and GRCh38 positions.

Source: [Wang et al. 2023, data availability](https://www.nature.com/articles/s41588-023-01534-4).

## Analysis steps

The pipeline has seven steps. Each step names what it does, why, and the file it produces.

```
1 Download ─► 2 Clean ─► 3 Define loci (EUR) ─┬─► 4a Fine-map EUR ─┐
                  │                           └─► 4b Fine-map AFR ─┴─► 5 Compare ─► 7 Figure
                  └─────────────────────────────► 6 8q24 showcase ──────────────────► 7 Figure
```

1. **Download the summary statistics.**
   - Do: download the European and African files from the GWAS Catalog with a shell script.
   - Why: makes the data step reproducible for a grader.
   - Output: `data/raw/EUR.tsv.gz`, `data/raw/AFR.tsv.gz`
2. **Clean and harmonise the two files.**
   - Do: keep the needed columns; drop variants with missing beta or SE; keep single-nucleotide variants only; give each variant an ID of chr:pos:allele1:allele2.
   - Why: the same variant must get the same ID in both files. Strand-ambiguous SNPs (A/T, C/G) are kept: fine-mapping uses only z², so allele orientation doesn't matter, and dropping them would remove rs72725854 (an A/T SNP).
   - Output: `data/clean/EUR_clean.tsv.gz`, `data/clean/AFR_clean.tsv.gz`
3. **Define the loci from the European data.**
   - Do: take variants with P < 5×10⁻⁸ in the European file; pick the most significant one; draw a ±500 kb window around it; remove everything in that window; repeat until no significant variants remain.
   - Why: one region per independent signal, without needing an LD reference panel (distance-based clumping).
   - Output: `results/loci.tsv` (locus ID, chr, start, end, lead SNP)
4. **Fine-map each locus in each ancestry separately.**
   - Do: for every variant in a locus, compute Wakefield's approximate Bayes factor (ABF) from its beta and SE (formula below). Convert to posterior probabilities (PP) within the locus. Build the 95% credible set: sort by PP and keep adding variants until the PPs sum to 0.95. A locus is fine-mapped in an ancestry only if its best P there is below 1×10⁻⁶; otherwise that ancestry has no signal to localize.
   - Why: estimates which variants are likely causal instead of trusting the top SNP, as the instructor suggested. Needs only beta and SE.
   - Output: `results/finemap_summary.tsv`, `results/credible_sets.tsv` (per locus: credible-set size, top-PP variant and its PP)
5. **Compare the two ancestries locus by locus.**
   - Do: for loci with a credible set in both ancestries, compare set sizes with a Wilcoxon signed-rank test; check whether the two sets share any variant (overlap); record loci where African data narrow the set and loci where they don't.
   - Why: answers hypothesis 1.
   - Output: `results/comparison.tsv`
6. **Showcase locus: 8q24.**
   - Do: extract the 8q24 region from both files; check whether rs72725854 is present and significant in the African file and absent or monomorphic in the European file.
   - Why: a known African-specific signal and positive control; answers hypothesis 2.
   - Output: `results/8q24_region.tsv`
7. **Make the figure and summary table.**
   - Do: build the two-panel display item (next section) with matplotlib.
   - Output: `figures/figure1.png`

**The fine-mapping formula (per variant, in step 4)**

```
z = beta / SE,   V = SE^2,   W = 0.04,   r = W / (V + W)
log ABF = 0.5 * [ log(1 - r) + r * z^2 ]
PP_i = ABF_i / sum_j ABF_j
```

W = 0.04 is the prior variance of the true effect (log odds ratios around ±0.2), the standard choice from Wakefield 2009. Compute the sum in log space to avoid overflow. The method assumes one causal variant per locus.

## Display item

One two-panel figure carries the result.

- **Panel A: credible-set size, European vs. African.** One dot per locus, x = European 95% credible-set size, y = African size, both on log scales, with a y = x line. Dots below the line are loci where African data pinpoint the signal more sharply. Colour dots by whether the two sets overlap.
- **Panel B: the 8q24 region in both ancestries.** Two stacked regional plots (position vs. −log10 P), European on top, African below, with rs72725854 highlighted. It shows a strong African ancestry signal that European data can't detect.

A small supporting table lists the number of loci, the median set size per ancestry, the Wilcoxon P value, and the share of loci with overlapping sets.

## Claims and limitations

The conclusions stay descriptive: how well each ancestry localizes signals, and which signals each can detect.

**Can claim**

- In African ancestry data, X% of loci had smaller 95% credible sets than in European data (or did not, and why).
- Y loci point to the same candidate variant in both ancestries; Z do not.
- Signals such as rs72725854 at 8q24 are detectable only in African ancestry data, so European-only studies miss them.

**Cannot claim**

- That causal effect sizes differ between populations.
- That any credible-set variant is proven causal.

**Limitations to state in the write-up**

- **One causal variant per locus.** ABF assumes this; 8q24 holds several independent signals, so it is treated descriptively.
- **Unequal sample sizes.** The African sample is much smaller, so its larger SEs push toward bigger credible sets. This works against the LD advantage, and the result reflects both.
- **Loci are defined from European data.** African-only loci are missed except where examined directly (8q24).
- **Imputation quality and variant coverage differ** between the two files; variants missing from one file are dropped.
- **Fine-mapping is an estimate.** Errors in it can bias the comparison, as the instructor noted.

## Repository and time estimate

The analysis takes about 4 hours of hands-on work, plus writing.

| Step | Script | Time |
| --- | --- | --- |
| 1. Download | `scripts/01_download.sh` | 30 min |
| 2. Clean and harmonise | `scripts/02_clean.py` | 1 hr |
| 3. Define loci | `scripts/03_define_loci.py` | 20 min |
| 4. Fine-map (ABF) | `scripts/04_finemap.py` | 45 min |
| 5. Compare ancestries | `scripts/05_compare.py` | 30 min |
| 6. 8q24 showcase | `scripts/06_8q24.py` | 30 min |
| 7. Figure | `scripts/07_figure.py` | 30 min |

## References

- Wang A, et al. Characterizing prostate cancer risk through multi-ancestry genome-wide discovery of 187 novel risk variants. *Nat Genet* 55:2065 (2023).
- Wakefield J. Bayes factors for genome-wide association studies. *Genet Epidemiol* 33:79 (2009).
- Maller JB, et al. Bayesian refinement of association signals for 14 loci in 3 common diseases. *Nat Genet* 44:1294 (2012).
- Uffelmann E, et al. Genome-wide association studies. *Nat Rev Methods Primers* 1:59 (2021).
- Darst BF, et al. A germline variant at 8q24 contributes to familial clustering of prostate cancer in men of African ancestry. *Eur Urol* 78:316 (2020).
