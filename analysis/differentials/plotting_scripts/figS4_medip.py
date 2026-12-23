"""Supplementary Figure S4: exploratory MeDIP fold changes.

a, pooled log2 fold change against mean normalised signal, per element and contrast;
b, the two matched-pair fold changes against each other, gene bodies.
Four pooled libraries, one per group: no replication, no tests."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, "..", "..", "common"))
sys.path.insert(0, os.path.join(_here, "..", "analysis_scripts"))
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, LogNorm

import contrasts as c
import style as s

RAW, OUT = s.topic_dirs(__file__)
NS = "#B9B9B9"
GREYS = LinearSegmentedColormap.from_list("density", ["#E4E4E4", "#4A4A4A"])
HEIGHT = 217                                     # mm
Y, PAIR = 3.8, 5.2                               # axis limits, log2


def minus(v):
    return f"{v:+.3f}".replace("-", "−")


def listed_points(ax, x, y, up, size):
    for m, colour in ((up, s.POS), (~up, s.NEG)):
        ax.scatter(x[m], y[m], s=size, color=colour, lw=0, zorder=4)


if __name__ == "__main__":
    counts = pd.read_csv(os.path.join(RAW, "medip_counts.tsv"), sep="\t").set_index(["element", "contrast"])
    fig = s.plt.figure(figsize=(s.FULL, HEIGHT * s.MM))
    for i, (element, label) in enumerate(c.ELEMENTS.items()):
        for j, key in enumerate(c.MEDIP_CONTRASTS):
            d, r = c.load_medip(key, element), counts.loc[(element, key)]
            ax = s.axes_mm(fig, 21 + 54 * j, 8 + 32 * i, 48, 28)
            if d["log2FC_pooled"].abs().max() > Y:
                raise SystemExit(f"{key} {element}: points outside the y axis")
            ax.scatter(d["baseMean"], d["log2FC_pooled"], s=1.3, color=NS, lw=0, rasterized=True)
            h = d[d["listed"]]
            listed_points(ax, h["baseMean"], h["log2FC_pooled"], h["log2FC_consistent"] > 0, 5)
            ax.axhline(0, color=s.INK2, lw=0.6, zorder=3)
            ax.set(xscale="log", xlim=(9, 3000), ylim=(-Y, Y), yticks=[-2, 0, 2])
            ax.xaxis.set_minor_locator(s.plt.NullLocator())
            ax.grid(axis="y", color=s.GRID, lw=0.5)
            ax.set_xticks([10, 100, 1000], ["10", "100", "1,000"] if i == 3 else [])
            ax.text(0.98, 0.97, f"{r.consistent} same direction\n{r.discordant} opposite",
                    transform=ax.transAxes, ha="right", va="top", fontsize=6.5, linespacing=1.15)
            if i == 0:
                n, name, a, b = c.CONTRASTS[key]
                s.panel_note(ax, f"{n}  {name}: ({a}) / ({b})")
            if i == 3:
                ax.set_xlabel("Mean normalised count")
            if j == 0:
                ax.set_ylabel(f"{label}\n(n = {r.tested:,})\nlog$_2$ fold change", linespacing=1.2)
                if i == 0:
                    s.panel_letter(ax, "a", dx_mm=-20)
    for j, key in enumerate(c.MEDIP_CONTRASTS):
        d, r = c.load_medip(key, "genebody"), counts.loc[("genebody", key)]
        if d[["pair1", "pair2"]].abs().max().max() > PAIR:
            raise SystemExit(f"{key}: pairs outside the axes")
        ax = s.axes_mm(fig, 21 + 54 * j, 156, 44, 44)
        hb = ax.hexbin(d["pair1"], d["pair2"], gridsize=60, extent=(-PAIR, PAIR, -PAIR, PAIR),
                       cmap=GREYS, norm=LogNorm(1, 1000), mincnt=1, lw=0.1)
        o = d[d["call"] == "discordant"]
        ax.scatter(o["pair1"], o["pair2"], s=7, facecolor="white", edgecolor=s.INK, lw=0.5, zorder=4)
        h = d[d["listed"]]
        listed_points(ax, h["pair1"], h["pair2"], h["log2FC_consistent"] > 0, 7)
        for v in (-c.FOLD, c.FOLD):
            ax.axhline(v, color=s.INK2, lw=0.4, ls=":")
            ax.axvline(v, color=s.INK2, lw=0.4, ls=":")
        ax.set(xlim=(-PAIR, PAIR), ylim=(-PAIR, PAIR), xticks=[-4, -2, 0, 2, 4],
               yticks=[-4, -2, 0, 2, 4], aspect="equal")
        ax.set_xlabel(f"Pair 1: log$_2$ ({r.pair1})")
        ax.set_ylabel(f"Pair 2: log$_2$ ({r.pair2})", labelpad=1)
        s.panel_note(ax, f"Gene body: Spearman ρ = {minus(r.pair_spearman)}")
        if j == 0:
            s.panel_letter(ax, "b", dx_mm=-20)
    dot = dict(marker="o", ls="", ms=3.5)
    key = [s.Line2D([], [], color=s.POS, mew=0, label="Listed, up in group A", **dot),
           s.Line2D([], [], color=s.NEG, mew=0, label="Listed, down in group A", **dot),
           s.Line2D([], [], mfc="white", mec=s.INK, mew=0.5, label="≥ 2-fold in both pairs, opposite directions (b)", **dot)]
    fig.legend(handles=key, ncols=3, loc="lower left", bbox_to_anchor=(20 / 180, 0.5 / HEIGHT),
               borderaxespad=0, handletextpad=0.2, columnspacing=1.8)
    s.save(fig, OUT, "Supplementary_Figure_S4")
