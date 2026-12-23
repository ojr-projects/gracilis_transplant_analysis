"""Supplementary Figure S14: gene-body methylation threshold calibrated on intronic CpG depletion.

a, MeDIP over Input per gene with the threshold; b, intronic CpG o/e with the class boundary;
c, the two measures against each other; d, fraction called methylated under each variant.
Data: outputs_raw/ tables of methylation_threshold.py.
"""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from scipy.stats import norm

import style as s

RAW, OUT = s.topic_dirs(__file__)
CUT = "#B5468B"
VARIANTS = (("primary: MeDIP over Input", "Primary"),
            ("density (reads per kb, log10)", "Read density, not over Input"),
            ("MeDIP alone: minimum between modes", "Minimum between MeDIP modes"),
            ("CpG boundary - 0.05", "CpG boundary − 0.05"),
            ("CpG boundary + 0.05", "CpG boundary + 0.05"),
            ("CpG boundary: two-component crossing", "CpG boundary, two components"),
            ("CpG o/e from introns 1 and 2, primary boundary", "CpG o/e of introns 1 and 2"),
            ("Input reads >= 20", "At least 20 Input reads"),
            ("Input reads >= 50", "At least 50 Input reads"),
            ("Input density 0.5-2x median", "Input density 0.5–2 × median"),
            ("duplicates kept", "Duplicates kept"),
            ("VV library alone", "V → V library alone"), ("VM library alone", "V → M library alone"),
            ("MV library alone", "M → V library alone"), ("MM library alone", "M → M library alone"))


def histogram(ax, x, mix, lim, width, cut, label, sides):
    edges = np.arange(lim[0], lim[1] + width / 2, width)
    ax.hist(x, edges, weights=np.full(len(x), 1 / (len(x) * width)), color="#D9D9D9", lw=0)
    g = np.linspace(*lim, 600)
    parts = [m.weight * norm.pdf(g, m["mean"], m["sd"]) for _, m in mix.iterrows()]
    for y in parts:
        ax.plot(g, y, color="#8C8C8C", lw=0.8)
    ax.plot(g, np.sum(parts, axis=0), color=s.INK, lw=s.LW)
    top = ax.get_ylim()[1] * 1.22
    ax.set(xlim=lim, ylim=(0, top), xlabel=label, ylabel="Density of genes")
    ax.axvline(cut, color=CUT, lw=s.LW, ls=(0, (3.2, 1.6)))
    for (txt, ha), dx in zip(sides, (-3, 3)):
        ax.annotate(txt, (cut, top), xytext=(dx, -2), textcoords="offset points", ha=ha, va="top", fontsize=7)


if __name__ == "__main__":
    g = pd.read_csv(os.path.join(RAW, "methylation_threshold_genes.tsv.gz"), sep="\t", index_col=0)
    m = pd.read_csv(os.path.join(RAW, "methylation_threshold_mixtures.tsv"), sep="\t")
    m = m[m["selected"]]
    r = pd.read_csv(os.path.join(RAW, "methylation_threshold_sensitivity.tsv"), sep="\t").set_index("variant")
    p = r.loc[VARIANTS[0][0]]
    fig = s.plt.figure(figsize=(s.FULL, 138 * s.MM))
    a, b = s.axes_mm(fig, 15, 8, 70, 48), s.axes_mm(fig, 105, 8, 70, 48)
    c, d = s.axes_mm(fig, 15, 76, 57, 50), s.axes_mm(fig, 127, 76, 48, 50)
    pct = lambda v: f"{100 * v:.0f}%"
    histogram(a, g["level"], m[m["variable"] == "level"], (-5, 3.5), 0.1, p.threshold,
              "Gene-body MeDIP over Input (log$_2$)",
              ((f"Unmethylated\n{pct(1 - p.methylated)}", "right"), (f"Methylated\n{pct(p.methylated)}", "left")))
    v = g[g["cpg_oe"].notna()]
    histogram(b, v["cpg_oe"], m[m["variable"] == "cpg_oe"], (0, 1.5), 0.02, p.cpg_boundary,
              "Intronic CpG observed / expected",
              ((f"CpG-depleted\n{pct(p.cpg_depleted)}", "right"), (f"Not depleted\n{pct(1 - p.cpg_depleted)}", "left")))
    cmap = LinearSegmentedColormap.from_list("n", ["#EDEDED", "#8C8C8C", "#1A1A1A"])
    h = c.hexbin(v["cpg_oe"], v["level"], gridsize=(46, 40), extent=(0, 1.5, -5, 3.5), norm=LogNorm(1, 200),
                 cmap=cmap, mincnt=1, lw=0.1)
    c.set(xlim=(0, 1.5), ylim=(-5, 3.5), xlabel="Intronic CpG observed / expected", ylabel="MeDIP over Input (log$_2$)")
    c.axvline(p.cpg_boundary, color=CUT, lw=s.LW, ls=(0, (3.2, 1.6)))
    c.axhline(p.threshold, color=CUT, lw=s.LW, ls=(0, (3.2, 1.6)))
    lo, hi = v["cpg_oe"] < p.cpg_boundary, v["level"] >= p.threshold
    for x, y, k in ((.03, .97, lo & hi), (.97, .97, ~lo & hi), (.03, .03, lo & ~hi), (.97, .03, ~lo & ~hi)):
        c.text(x, y, pct(k.mean()), transform=c.transAxes, ha="left" if x < .5 else "right",
               va="top" if y > .5 else "bottom", fontsize=7.5, fontweight="bold")
    cb = fig.colorbar(h, cax=s.axes_mm(fig, 74, 86, 2.2, 30), ticks=[1, 10, 100])
    cb.ax.set_yticklabels(["1", "10", "100"])
    cb.outline.set_visible(False)
    cb.ax.minorticks_off()
    cb.ax.set_title("Genes", fontsize=7, loc="left", pad=4)
    y = -np.arange(len(VARIANTS))
    f = r.loc[[k for k, _ in VARIANTS], "methylated"].to_numpy()
    d.axvline(100 * f[0], color=CUT, lw=0.8, ls=(0, (3.2, 1.6)), zorder=1)
    d.plot(100 * f, y, "o", ms=4, color=s.INK)
    d.plot([100 * p.methylated_lo, 100 * p.methylated_hi], [0, 0], color=s.INK, lw=s.LW)
    d.set_yticks(y, [n for _, n in VARIANTS])
    d.tick_params(axis="y", length=0)
    d.spines["left"].set_visible(False)
    d.grid(axis="x", color=s.GRID, lw=0.5)
    d.set(xlim=(40, 70), xlabel="Genes called methylated (%)", ylim=(y[-1] - .7, .7))
    for ax, k, dx in ((a, "a", -13), (b, "b", -13), (c, "c", -13), (d, "d", -42)):
        s.panel_letter(ax, k, dx_mm=dx)
    s.save(fig, OUT, "figS14_methylation_threshold")
