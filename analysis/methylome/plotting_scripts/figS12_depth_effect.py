"""Supplementary Figure S12: the contrasts in MeDIP occurrence are a library-depth effect.

a-d, odds ratios of occurrence as observed and at a common depth, with the ratio of MeDIP over Input
depth as a cross-check; e, template-wide occurrence against library depth; f, genes with at least one
read against library depth, with the expectation if the largest library is thinned.
Data: outputs_raw/ tables of occurrence_at_common_depth.py.
"""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis_scripts"))
import numpy as np
import pandas as pd

import occurrence_at_common_depth as o
import style as s

RAW, OUT = s.topic_dirs(__file__)
VERSIONS = (("unadjusted", "Odds ratio of occurrence, as observed", dict(color="#A0A0A0", lw=s.LW)),
            ("common_depth", "The same at a common depth", dict(color=s.INK, lw=s.LW)),
            ("over_input", "Ratio of MeDIP over Input depth", dict(color="#B5468B", lw=0.9)))
NAMES = {"promoter": "Promoter (1 kb)", "exon": "Exons", "genebody": "Gene body"}
TICKS = (0.7, 1, 1.4)


def points(ax, x, y):
    for g, a, b in zip(s.GROUPS, x, y):
        ax.plot(a / 1e6, b, "o" if g[1] == "V" else "s", ms=5, mew=1.1, color=s.ORIGIN_COLOUR[g[0]],
                mfc=s.ORIGIN_COLOUR[g[0]] if g[1] == "V" else "white", zorder=4)


if __name__ == "__main__":
    t = pd.read_csv(os.path.join(RAW, "occurrence_odds_ratios_common_depth.tsv"), sep="\t")
    s.check_template(t, "occurrence_odds_ratios_common_depth.tsv")
    H = 197
    fig = s.plt.figure(figsize=(s.FULL, H * s.MM))
    for k, (c, note, _) in enumerate(o.d.CONTRASTS):
        ax = s.axes_mm(fig, 20, 13 + 27 * k, 154, 21)
        ax.axhline(0, color=s.INK2, lw=0.6, zorder=1)
        for v, _, st in VERSIONS:
            s.template_line(ax, t[f"{c}_{v}"], **st)
        ax.set_ylim(-0.6, 0.6)
        ax.set_yticks(np.log2(TICKS), [f"{v:g}" for v in TICKS])
        ax.set_ylabel("Ratio of ratios" if c == "interaction" else "Ratio")
        ax.yaxis.set_label_coords(-0.05, 0.5)
        last = k == 3
        s.template_axis(ax, names=last)
        if not last:
            ax.spines["bottom"].set_visible(False)
        s.panel_note(ax, note)
        s.panel_letter(ax, "abcd"[k], dx_mm=-18)
    fig.legend(handles=[s.Line2D([], [], label=l, **st) for _, l, st in VERSIONS], ncol=3, loc="upper left",
               bbox_to_anchor=(20 / 180, 1 - 2 / H), borderaxespad=0, borderpad=0, handlelength=2.6, columnspacing=2)

    # e: per-bin occurrence, template mean, with the fitted model
    p = pd.read_csv(os.path.join(RAW, "occurrence_common_depth.tsv"), sep="\t")
    slope, x = o.template()[2:]
    N = o.reads()
    a = p[[f"{g}_common_depth" for g in s.GROUPS]].mean(axis=1).to_numpy()      # occurrence at the common depth
    grid = np.linspace(1.1e6, 2.35e6, 100)
    centre = np.log(N).mean()
    curve = [o.adjust(a, slope, centre - np.log(m)).mean() for m in grid]
    e = s.axes_mm(fig, 20, 134, 60, 46)
    e.plot(grid / 1e6, curve, color=s.INK, lw=s.LW, ls=(0, (1.2, 1.6)), zorder=2)
    points(e, N, [p[f"{g}_observed"].mean() for g in s.GROUPS])
    e.set(xlim=(1.1, 2.35), ylim=(0, 0.4), xlabel="Usable reads (millions)", ylabel="Fraction of gene-bins with signal")
    e.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
    s.panel_note(e, "All template bins")
    s.panel_letter(e, "e", dx_mm=-18)

    # f: genes with at least one read, with the thinning expectation
    pts = pd.read_csv(os.path.join(RAW, "occurrence_vs_reads.tsv"), sep="\t")
    cur = pd.read_csv(os.path.join(RAW, "occurrence_vs_reads_curve.tsv"), sep="\t")
    f = s.axes_mm(fig, 100, 134, 54, 46)
    for el, name in NAMES.items():
        c = cur[(cur["element"] == el) & (cur["reads"] >= 1.1e6)]
        f.plot(c["reads"] / 1e6, c["expected"], color=s.INK, lw=s.LW, zorder=2)
        q = pts[pts["element"] == el]
        points(f, q["reads"], q["observed"])
    f.set(xlim=(1.1, 2.35), ylim=(0.4, 1), xlabel="Usable reads (millions)", ylabel="Fraction of genes with a read")
    s.panel_note(f, "Whole elements")
    s.panel_letter(f, "f", dx_mm=-13)
    s.end_labels(f, {NAMES[el]: pts[(pts["element"] == el) & (pts["group"] == "MM")]["observed"].iloc[0] for el in NAMES}, 2.24)
    for ax in (e, f):
        ax.grid(axis="y", color=s.GRID, lw=0.5)
        ax.set_xticks([1.25, 1.5, 1.75, 2, 2.25])
    h = [s.Line2D([], [], ls="", marker="o" if g[1] == "V" else "s", ms=5, mew=1.1, color=s.ORIGIN_COLOUR[g[0]],
                  mfc=s.ORIGIN_COLOUR[g[0]] if g[1] == "V" else "white", label=f"{g[0]} → {g[1]}") for g in s.GROUPS]
    h += [s.Line2D([], [], color=s.INK, lw=s.LW, ls=(0, (1.2, 1.6)), label=f"Model fitted to the four points (slope {slope:.3f})"),
          s.Line2D([], [], color=s.INK, lw=s.LW, label="M → M thinned (calculated)")]
    fig.legend(handles=h, ncol=6, loc="lower left", bbox_to_anchor=(20 / 180, 2 / H), borderaxespad=0, borderpad=0,
               handlelength=2, columnspacing=1.1, handletextpad=0.5)
    s.save(fig, OUT, "figS12_depth_effect")
