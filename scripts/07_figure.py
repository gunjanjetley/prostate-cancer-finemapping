"""
Step 7: Build the display item (Figure 1).

Panel A - 95% credible-set size per locus, European (x) vs African (y), log scales.
          Points below the y = x line: African data pinpoint the signal more sharply.
          Colour = whether the two credible sets share at least one variant.
Panel B - Regional plot of 8q24 (+/- 1 Mb around rs72725854) in each ancestry,
          European on top, African below, rs72725854 highlighted.

Input : results/comparison.tsv, results/8q24_region.tsv
Output: figures/figure1.png (300 dpi) and figures/figure1.pdf

Usage:  python scripts/07_figure.py
"""
import os

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator
import numpy as np
import pandas as pd

os.makedirs("figures", exist_ok=True)

# Colours: first two slots of a colour-blind-validated categorical palette;
# grey for background points; text in near-black / grey.
BLUE, ORANGE = "#257de0", "#f47230"
GREY, INK, QUIET = "#b0b0b0", "#191919", "#666666"
RSID = "rs72725854"
GW_LINE = -np.log10(5e-8)

plt.rcParams.update({"font.size": 9, "axes.edgecolor": QUIET, "axes.labelcolor": INK,
                     "xtick.color": QUIET, "ytick.color": QUIET,
                     "axes.spines.top": False, "axes.spines.right": False})

comp = pd.read_csv("results/comparison.tsv", sep="\t")
region = pd.read_csv("results/8q24_region.tsv", sep="\t", dtype={"chr": str})

fig = plt.figure(figsize=(10, 4.4))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.25], hspace=0.35, wspace=0.28)
axA = fig.add_subplot(gs[:, 0])
axB1 = fig.add_subplot(gs[0, 1])
axB2 = fig.add_subplot(gs[1, 1], sharex=axB1)

# ---------------- Panel A ----------------
rng = np.random.default_rng(0)   # fixed seed: the figure is identical on every run
lim = [0.8, max(comp[["cs_size_EUR", "cs_size_AFR"]].max().max(), 10) * 1.5]
axA.plot(lim, lim, ls="--", lw=1, color=QUIET, zorder=1)
for overlap, colour, label in [(True, BLUE, "Sets share a variant"),
                               (False, ORANGE, "No shared variant")]:
    sub = comp[comp["sets_overlap"] == overlap]
    # Set sizes are whole numbers, so many loci land on the same point (e.g. 1,1).
    # A small fixed random jitter (+/-8%, display only) keeps them visible.
    jx = sub["cs_size_EUR"] * rng.uniform(0.92, 1.08, len(sub))
    jy = sub["cs_size_AFR"] * rng.uniform(0.92, 1.08, len(sub))
    axA.scatter(jx, jy, s=36, color=colour,
                edgecolor="white", linewidth=1, alpha=0.9, label=f"{label} (n={len(sub)})",
                zorder=2)
axA.set_xscale("log")
axA.set_yscale("log")
axA.set_xlim(lim)
axA.set_ylim(lim)
# Plain-number ticks (1, 2, 5, 10, ...) instead of 10^0, 10^1
ticks = [t for t in [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000] if lim[0] <= t <= lim[1]]
for axis in (axA.xaxis, axA.yaxis):
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FixedFormatter([str(t) for t in ticks]))
    axis.set_minor_locator(NullLocator())
axA.set_xlabel("European 95% credible-set size (variants)")
axA.set_ylabel("African 95% credible-set size (variants)")
axA.text(lim[1] / 1.15, lim[0] * 1.15, "African set smaller", ha="right", va="bottom",
         color=QUIET, fontsize=8)
axA.text(lim[0] * 1.15, lim[1] / 1.15, "African set larger", ha="left", va="top",
         color=QUIET, fontsize=8)
axA.legend(frameon=False, loc="upper left", bbox_to_anchor=(0, -0.16), fontsize=8,
           title="Do the EUR and AFR 95% credible sets overlap?", title_fontsize=8,
           alignment="left")
axA.set_title("A  Fine-mapping resolution by ancestry", loc="left", fontweight="bold",
              color=INK)

# ---------------- Panel B ----------------
for ax, anc, name in [(axB1, "EUR", "European"), (axB2, "AFR", "African")]:
    d = region[region["ancestry"] == anc]
    mb = d["pos"] / 1e6
    ax.scatter(mb, -np.log10(d["p"]), s=6, color=GREY, linewidth=0)
    ax.axhline(GW_LINE, ls="--", lw=0.8, color=QUIET)
    hit = d[d["rsid"] == RSID] if "rsid" in d.columns else d.iloc[0:0]
    if len(hit):
        ax.scatter(hit["pos"] / 1e6, -np.log10(hit["p"]), s=40, color=BLUE,
                   edgecolor="white", linewidth=1, zorder=3)
        ax.annotate(RSID, (hit["pos"].iloc[0] / 1e6, -np.log10(hit["p"].iloc[0])),
                    xytext=(6, 2), textcoords="offset points", fontsize=8, color=INK)
    else:
        ax.text(0.98, 0.9, f"{RSID} not present", transform=ax.transAxes, ha="right",
                va="top", fontsize=8, color=QUIET)
    ax.set_ylabel("−log10 P")
    ax.text(0.01, 0.9, name, transform=ax.transAxes, fontsize=8.5, color=INK,
            fontweight="bold", va="top")
chrom = region["chr"].iloc[0] if len(region) else "8"
axB2.set_xlabel(f"Chromosome {chrom} position (Mb)")
plt.setp(axB1.get_xticklabels(), visible=False)
axB1.set_title("B  8q24 region: an African-specific signal", loc="left",
               fontweight="bold", color=INK)

fig.savefig("figures/figure1.png", dpi=300, bbox_inches="tight")
fig.savefig("figures/figure1.pdf", bbox_inches="tight")
print("Saved figures/figure1.png and figures/figure1.pdf")
