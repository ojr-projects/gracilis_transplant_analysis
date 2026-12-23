"""Figure 1d: number of differential features per contrast.

RNA-seq genes and miRNAs at adjusted p < 0.05, up and down in group A; gene-body MeDIP
(exploratory) as genes changing >= 2-fold in both matched pairs, same against opposite
direction. Reads outputs_raw/{de,medip}_counts.tsv."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, "..", "..", "common"))
sys.path.insert(0, os.path.join(_here, "..", "analysis_scripts"))
import pandas as pd
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch

import contrasts as c
import style as s

RAW, OUT = s.topic_dirs(__file__)
TOP, HEIGHT = 9, 38                      # mm


def tint(colour, f=0.55):
    """Colour mixed with white."""
    return tuple(1 - (1 - v) * (1 - f) for v in to_rgb(colour))


def draw_de(ax, t, title):
    peak = t[["up", "down"]].max().max()
    for x, r in enumerate(t.itertuples()):
        for sign, n, big, colour in ((1, r.up, r.up_2fold, s.POS), (-1, r.down, r.down_2fold, s.NEG)):
            ax.bar(x, sign * big, 0.68, color=colour, lw=0)
            ax.bar(x, sign * (n - big), 0.68, bottom=sign * big, color=tint(colour), lw=0)
            ax.annotate(f"{n:,}", (x, sign * n), xytext=(0, sign * 2), textcoords="offset points",
                        ha="center", va="bottom" if sign > 0 else "top", fontsize=6.5)
    ax.axhline(0, color=s.INK2, lw=0.6)
    ax.set(ylim=(-1.2 * peak, 1.2 * peak), xlim=(-0.55, len(t) - 0.45))
    ax.set_xticks(range(len(t)), t["number"])
    ax.yaxis.set_major_locator(s.plt.MaxNLocator(5, integer=True))
    ax.yaxis.set_major_formatter(lambda v, _: f"{abs(v):,.0f}")
    ax.tick_params(axis="x", length=0)
    ax.spines["bottom"].set_visible(False)
    ax.grid(axis="y", color=s.GRID, lw=0.5)
    ax.set_xlabel("Contrast")
    s.panel_note(ax, title)


def draw_medip(ax, t):
    for x, r in enumerate(t.itertuples()):
        kw = dict(width=0.36, lw=0.8, fill=False)
        ax.bar(x - 0.2, r.consistent_up, edgecolor=s.POS, hatch="//////", **kw)
        ax.bar(x - 0.2, r.consistent_down, bottom=r.consistent_up, edgecolor=s.NEG,
               hatch="//////", **kw)
        ax.bar(x + 0.2, r.discordant, 0.36, color=s.RULE, lw=0)
        for dx, n in ((-0.2, r.consistent), (0.2, r.discordant)):
            ax.annotate(f"{n}", (x + dx, n), xytext=(0, 2), textcoords="offset points",
                        ha="center", va="bottom", fontsize=6.5)
    ax.set(ylim=(0, 58), xlim=(-0.55, len(t) - 0.45))
    ax.set_xticks(range(len(t)), t["number"])
    ax.tick_params(axis="x", length=0)
    ax.grid(axis="y", color=s.GRID, lw=0.5)
    ax.set_xlabel("Contrast")
    s.panel_note(ax, "Gene-body MeDIP, exploratory")
    ax.set_ylabel("Genes (no p-values)", labelpad=2)


if __name__ == "__main__":
    s.plt.rcParams["hatch.linewidth"] = 0.6
    de = pd.read_csv(os.path.join(RAW, "de_counts.tsv"), sep="\t")
    me = pd.read_csv(os.path.join(RAW, "medip_counts.tsv"), sep="\t")
    fig = s.plt.figure(figsize=(s.FULL, 67 * s.MM))
    a = s.axes_mm(fig, 16, TOP, 47, HEIGHT)
    b = s.axes_mm(fig, 76, TOP, 43, HEIGHT)
    m = s.axes_mm(fig, 131, TOP, 46, HEIGHT)
    draw_de(a, de[de.assay == "rna"], "RNA-seq genes, adjusted p < 0.05")
    draw_de(b, de[de.assay == "mirna"], "miRNAs, adjusted p < 0.05")
    draw_medip(m, me[me.element == "genebody"])
    a.set_ylabel("Down          Up", labelpad=2)
    s.panel_letter(a, "d", dx_mm=-15, dy_mm=2.2)
    key = [Patch(color=s.POS, lw=0, label="Up in group A, ≥ 2-fold"),
           Patch(color=tint(s.POS), lw=0, label="Up, < 2-fold"),
           Patch(color=s.NEG, lw=0, label="Down in group A, ≥ 2-fold"),
           Patch(color=tint(s.NEG), lw=0, label="Down, < 2-fold")]
    opts = dict(loc="upper left", handlelength=1.1, handleheight=0.9, labelspacing=0.3,
                borderaxespad=0, columnspacing=1.2)
    H = fig.get_figheight() / s.MM
    fig.legend(handles=key, ncols=2, bbox_to_anchor=(16 / 180, 1 - 56.5 / H), **opts)
    key = [Patch(fill=False, edgecolor=s.POS, hatch="//////", label="≥ 2-fold in both pairs, up in A"),
           Patch(fill=False, edgecolor=s.NEG, hatch="//////", label="≥ 2-fold in both pairs, down in A"),
           Patch(color=s.RULE, lw=0, label="≥ 2-fold in both pairs, opposite directions")]
    fig.legend(handles=key, bbox_to_anchor=(123 / 180, 1 - 56.5 / H), **opts)
    s.save(fig, OUT, "Figure_1d")
