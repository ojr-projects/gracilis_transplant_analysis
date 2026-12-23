"""Two working plots for the briefing (not manuscript figures).

exploratory_module_scores: library-level scores (03_module_scores.py) for eight modules, one dot per library.
exploratory_two_transplants: response of Furnas-origin against Macela-origin worms, per gene.
Colour = soil during the experiment (orange Furnas, blue Macela); filled = Furnas origin, open = Macela origin.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../analysis_scripts"))
from common import *

plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#8a8a86", "xtick.color": "#4a4a47", "ytick.color": "#4a4a47", "pdf.fonttype": 42})
FUR, MAC, INK = "#D55E00", "#0072B2", "#33332f"


def out(fig, name):
    for e in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{e}"), dpi=200, bbox_inches="tight", facecolor="white")


s = tsv(os.path.join(RAW, "module_scores_by_library.tsv"), index_col="module")
t = tsv(os.path.join(OUT, "module_library_tests.tsv"), index_col="module")
P = [("HSP70 family (Pfam)", "HSP70 family"), ("glutathione metabolism (GO:0006749)", "Glutathione metabolism"),
     ("SOX / HMG-box_2 (Pfam)", "HMG-box genes"), ("Toll-like receptor pathway (map04620)", "Toll-like receptor pathway"),
     ("cytochrome P450 (Pfam p450)", "Cytochrome P450"), ("axoneme assembly (GO:0035082)", "Axoneme assembly"),
     ("meiosis I (GO:0007127)", "Meiosis I"), ("proteasome (map03050)", "Proteasome")]
fig, ax = plt.subplots(2, 4, figsize=(9.2, 5.0), sharey=True)
off = {"1": -.14, "2": 0, "3": .14}
for a, (m, nm) in zip(ax.flat, P):
    a.axhline(0, color="#d8d8d3", lw=.8, zorder=0)
    for i, g in enumerate(GROUPS):
        c = FUR if g[1] == "V" else MAC
        cols = [k for k in s.columns if k.startswith(f"RNA_{g}_")]
        for j, k in enumerate(cols):
            a.plot(i + (j - 1) * .16, s.loc[m, k], "o", ms=6, mfc=c if g[0] == "V" else "white", mec=c, mew=1.4)
        a.plot([i - .28, i + .28], [s.loc[m, cols].mean()] * 2, color=INK, lw=1)
    a.set_xticks(range(4), ["V→V", "M→V", "V→M", "M→M"])
    a.set_title(f"{nm}\norigin p = {t.OvO_p[m]:.2g}\ndestination p = {t.DvD_p[m]:.2g}", fontsize=8, loc="left", color=INK)
for a in ax[:, 0]:
    a.set_ylabel("Module score (mean z)")
h = [plt.Line2D([], [], marker="o", ls="", ms=6, mfc=f, mec=c, mew=1.4) for f, c in [(FUR, FUR), ("white", FUR), (MAC, MAC), ("white", MAC)]]
fig.legend(h, ["Furnas origin, at Furnas", "Macela origin, at Furnas", "Furnas origin, at Macela", "Macela origin, at Macela"], ncol=4, frameon=False,
           loc="lower center", bbox_to_anchor=(.5, -.05))
fig.tight_layout()
out(fig, "exploratory_module_scores")

d = genes()
d = d[d.baseMean >= 10]
x, y = -d.lfc_VMvVV, d.lfc_MVvMM
b = d.single_class.eq("destination_both")
fig, a = plt.subplots(figsize=(4.6, 4.6))
a.axhline(0, color="#d8d8d3", lw=.8, zorder=0); a.axvline(0, color="#d8d8d3", lw=.8, zorder=0)
a.plot([-7, 9], [-7, 9], color="#8a8a86", lw=.8, ls="--", zorder=0)
a.scatter(x[~b], y[~b], s=2, color="#c9c9c4", lw=0, rasterized=True, label="other genes")
a.scatter(x[b & (x > 0)], y[b & (x > 0)], s=8, color=FUR, lw=0, label=f"higher at Furnas from both origins ({int((b & (x > 0)).sum())})")
a.scatter(x[b & (x < 0)], y[b & (x < 0)], s=8, color=MAC, lw=0, label=f"lower at Furnas from both origins ({int((b & (x < 0)).sum())})")
for g, l, dx, dy in [("AgraG002338", "HSC70", -6, 6), ("AgraG021196", "P4HA2-like", -6, 7), ("AgraG013891", "Rh protein", 7, -9), ("AgraG024944", "BAG3/4", -4, -11)]:
    a.annotate(l, (x[g], y[g]), xytext=(dx, dy), textcoords="offset points", ha="right" if dx < 0 else "left", fontsize=7, color=INK)
a.set(xlim=(-7, 9), ylim=(-7, 7), xlabel="Furnas-origin worms: log2 (at Furnas / at Macela)", ylabel="Macela-origin worms: log2 (at Furnas / at Macela)")
a.legend(frameon=False, fontsize=7, loc="upper left", markerscale=1.5)
out(fig, "exploratory_two_transplants")
print("both-significant genes drawn:", int(b.sum()), "of 571")
