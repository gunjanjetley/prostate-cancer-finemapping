# Fine-mapping prostate cancer risk loci across ancestries

**BIOM 5350 / GCB 535 final project (University of Pennsylvania, Fall 2026)**

## Question

Does African ancestry genetic data locate prostate cancer risk variants more precisely than
European data, and are some risk signals invisible in European data altogether?

Prostate cancer incidence is about 75% higher in African American men than in non-Hispanic
White men, yet most prostate cancer GWAS participants are of European ancestry. Nearby
variants are inherited together (linkage disequilibrium, LD), so the top GWAS variant in a
region is often only a *tag* for the causal one. African ancestry genomes have shorter LD
blocks, which should make it easier to narrow down the likely causal variant. This project
fine-maps each European-discovered risk locus separately in European and African ancestry
data and compares how sharply each pinpoints candidate causal variants. It does **not**
claim that causal effect sizes differ between populations.

## Data

Public GWAS summary statistics from Wang et al. 2023 (*Nature Genetics* 55:2065), the
multi-ancestry prostate cancer GWAS, downloaded from the
[NHGRI-EBI GWAS Catalog](https://www.ebi.ac.uk/gwas/):

| Ancestry | Accession | Use |
| --- | --- | --- |
| European | [GCST90274714](https://www.ebi.ac.uk/gwas/studies/GCST90274714) | defines loci; fine-mapped |
| African | [GCST90274715](https://www.ebi.ac.uk/gwas/studies/GCST90274715) | fine-mapped at the same loci |

`scripts/01_download.sh` downloads both files (harmonised version, GRCh38, when available).
They are not stored in this repository because of their size. No individual-level data is used.

## How to run

Requires Python 3.8+ and bash. From the repository root:

```bash
git clone https://github.com/<your-username>/prostate-cancer-finemapping.git
cd prostate-cancer-finemapping
pip install -r requirements.txt

bash run_all.sh            # runs steps 1-7 in order
```

or one step at a time:

| Step | Command | What it does | Main output |
| --- | --- | --- | --- |
| 1 | `bash scripts/01_download.sh` | download EUR and AFR summary statistics | `data/raw/{EUR,AFR}.tsv.gz` |
| 2 | `python scripts/02_clean.py` | standard columns, SNVs only, drop bad rows (read in chunks to limit memory) | `data/clean/*_clean.pkl` |
| 3 | `python scripts/03_define_loci.py` | European loci: P < 5e-8, one lead per ±500 kb | `results/loci.tsv` |
| 4 | `python scripts/04_finemap.py` | ABF fine-mapping + 95% credible sets, per locus and ancestry | `results/finemap_summary.tsv`, `results/credible_sets.tsv` |
| 5 | `python scripts/05_compare.py` | compare set size and overlap; Wilcoxon signed-rank test | `results/comparison.tsv`, `results/comparison_summary.tsv` |
| 6 | `python scripts/06_8q24.py` | 8q24 showcase around rs72725854 | `results/8q24_region.tsv` |
| 7 | `python scripts/07_figure.py` | build the display item | `figures/figure1.png` |

## Methods in brief

- **Loci** (step 3): greedy distance-based clumping of European variants at P < 5×10⁻⁸ with
  ±500 kb windows. This replaces LD-based clumping, which would need an LD reference panel.
- **Fine-mapping** (step 4): Wakefield approximate Bayes factors (Wakefield 2009; Maller et al.
  2012) under a single-causal-variant assumption. For each variant, z = β/SE, V = SE²,
  W = 0.04, r = W/(V+W), log ABF = ½[log(1−r) + r·z²]; posterior PP = ABF / ΣABF within the
  locus; the 95% credible set is the smallest set of variants whose PPs sum to ≥ 0.95.
  A locus is fine-mapped in an ancestry only if its best P there is < 1×10⁻⁶.
- **Comparison** (step 5): paired credible-set sizes (EUR vs AFR) compared with a Wilcoxon
  signed-rank test; overlap = the two sets share at least one variant.
- **Positive control** (step 6): rs72725854 at 8q24, an African-ancestry-specific risk variant
  (~6% risk allele frequency, absent in other populations; Darst et al. 2020).

## Limitations

- ABF assumes one causal variant per locus; 8q24 has several independent signals.
- The African sample is much smaller, so larger standard errors push toward *bigger*
  credible sets, working against the shorter-LD advantage.
- Loci are defined from European data, so African-only loci are missed except 8q24.
- Variant coverage and imputation quality differ between the two files.

## Repository layout

```
prostate-cancer-finemapping/
├── README.md                 this file
├── IMPLEMENTATION_PLAN.md    analysis plan written with AI assistance (course requirement)
├── ai_chat_history/          exported AI chat history (course requirement)
├── requirements.txt          Python packages
├── run_all.sh                runs steps 1-7
├── scripts/                  one script per step, run in numeric order
├── src/gwas_utils.py         shared functions: loading, cleaning, clumping, ABF fine-mapping
├── data/raw, data/clean      created by steps 1-2 (not tracked in git)
├── results/                  tables created by steps 3-6
└── figures/                  figure created by step 7
```

## Use of AI

This project was planned and coded with help from Claude (Anthropic). The implementation plan is
in `IMPLEMENTATION_PLAN.md` and the chat history is in `ai_chat_history/`. All analytic choices
were reviewed, and the code was run and checked, by the author.

## References

1. Wang A, et al. Characterizing prostate cancer risk through multi-ancestry genome-wide discovery of 187 novel risk variants. *Nat Genet* 55:2065–2074 (2023).
2. Wakefield J. Bayes factors for genome-wide association studies: comparison with P-values. *Genet Epidemiol* 33:79–86 (2009).
3. Maller JB, et al. Bayesian refinement of association signals for 14 loci in 3 common diseases. *Nat Genet* 44:1294–1301 (2012).
4. Darst BF, et al. A germline variant at 8q24 contributes to familial clustering of prostate cancer in men of African ancestry. *Eur Urol* 78:316–320 (2020).
5. Uffelmann E, et al. Genome-wide association studies. *Nat Rev Methods Primers* 1:59 (2021).
