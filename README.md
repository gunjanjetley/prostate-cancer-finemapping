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

### Where the data is (CoCalc)

For grading, both files are stored in the course CoCalc data folder:

```
~/P00_Final_Project_Data/EUR.tsv.gz   (GCST90274714 harmonised, ~640 MB)
~/P00_Final_Project_Data/AFR.tsv.gz   (GCST90274715 harmonised, ~650 MB)
```

**The code reads them from that folder directly; nothing needs to be moved.** If the folder
does not have them, `scripts/01_download.sh` downloads both files from the GWAS Catalog into
`data/raw/` instead (about 15-30 min, depending on the server). No individual-level data is used.

## How to run (on CoCalc)

From a CoCalc terminal, in the home folder:

```bash
cd ~
git clone https://github.com/gunjanjetley/prostate-cancer-finemapping.git
cd prostate-cancer-finemapping
pip install -r requirements.txt      # pandas, numpy, scipy, matplotlib (already on CoCalc)
bash run_all.sh                      # runs steps 1-7 in order, about 10 minutes
```

`run_all.sh` runs these scripts in order (each can also be run on its own, from the repository root):

| Step | Command | What it does | Main output |
| --- | --- | --- | --- |
| 1 | `bash scripts/01_download.sh` | checks `~/P00_Final_Project_Data`; downloads the files only if they are missing | `data/raw/{EUR,AFR}.tsv.gz` (only if downloaded) |
| 2 | `python scripts/02_clean.py` | standard columns, SNVs only, drop bad rows (read in chunks to limit memory) | `data/clean/*_clean.pkl` |
| 3 | `python scripts/03_define_loci.py` | European loci: P < 5e-8, one lead per ±500 kb | `results/loci.tsv` |
| 4 | `python scripts/04_finemap.py` | ABF fine-mapping + 95% credible sets, per locus and ancestry | `results/finemap_summary.tsv`, `results/credible_sets.tsv` |
| 5 | `python scripts/05_compare.py` | compare set size and overlap, by African signal strength; Wilcoxon tests | `results/comparison.tsv`, `results/comparison_summary.tsv` (Table 1) |
| 6 | `python scripts/06_8q24.py` | 8q24 showcase around rs72725854 (allele-aware) | `results/8q24_region.tsv`, `results/8q24_rs72725854.tsv` |
| 7 | `python scripts/07_figure.py` | build the display item | **`figures/figure1.png`**, `figures/figure1.pdf` |

Memory: step 2 peaks at about 3 GB; each cleaned table is about 1.1 GB.

## Display item of merit (where it is written)

**Figure 1 is written to `figures/figure1.png` (and `figures/figure1.pdf`) by step 7.**
The numbers in the write-up's Table 1 are written to `results/comparison_summary.tsv` by step 5.
Copies from the full run are already committed in `figures/` and `results/`, so they can be
compared with a fresh run.

## Methods in brief

- **Loci** (step 3): greedy distance-based clumping of European variants at P < 5×10⁻⁸ with
  ±500 kb windows. This replaces LD-based clumping, which would need an LD reference panel.
- **Fine-mapping** (step 4): Wakefield approximate Bayes factors (Wakefield 2009; Maller et al.
  2012) under a single-causal-variant assumption. For each variant, z = β/SE, V = SE²,
  W = 0.04, r = W/(V+W), log ABF = ½[log(1−r) + r·z²]; posterior PP = ABF / ΣABF within the
  locus; the 95% credible set is the smallest set of variants whose PPs sum to ≥ 0.95.
  A locus is fine-mapped in an ancestry only if its best P there is < 1×10⁻⁶.
- **Comparison** (step 5): paired credible-set sizes (EUR vs AFR) compared with a Wilcoxon
  signed-rank test; overlap = the two sets share at least one variant. Because weaker signals
  give wider credible sets, loci are also split by African signal strength: strong
  (P < 5×10⁻⁸) vs moderate (5×10⁻⁸ to 10⁻⁶). This separates statistical power from LD.
- **Positive control** (step 6): rs72725854 at 8q24, a tri-allelic site (A>G/T) whose T allele
  (~6% frequency) is African-specific (Darst et al. 2020). It is matched on rsID *and* the
  A/T allele pair, because the European file contains only the site's A/G form.

## Main results

| African signal at locus | Loci | Median 95% set size, EUR | Median 95% set size, AFR | Wilcoxon P |
| --- | --- | --- | --- | --- |
| All (P < 10⁻⁶) | 65 | 4 | 7 | 4.9×10⁻⁴ |
| Strong (P < 5×10⁻⁸) | 48 | 2.5 | 3.5 | 0.61 |
| Moderate (5×10⁻⁸ to 10⁻⁶) | 17 | 6 | 193 | 1.5×10⁻⁵ |

African credible sets are wider only where the African signal is underpowered; where it is
strong, resolution does not differ detectably from European data. The rs72725854 T allele
(odds ratio 2.36, P = 5.9×10⁻²⁸⁹ in African ancestry data) is absent from the European data.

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
├── data/raw, data/clean      created by steps 1-2 (not tracked in git); raw data is read
│                             from ~/P00_Final_Project_Data on CoCalc when present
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
