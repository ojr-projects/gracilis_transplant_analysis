"""Supplementary Figure S10: occurrence over the last 200 bp of introns, per library.

a, as observed, with the Input library; b, at a common library depth; c, rise from 200 bp to the
junction on the read-rate scale, where depth cancels.
Data: outputs_raw/intron_3prime_common_depth.tsv (occurrence_at_common_depth.py).
"""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis_scripts"))
import pandas as pd

import occurrence_at_common_depth as o
import style as s

RAW, OUT = s.topic_dirs(__file__)
INPUT = dict(color="#7A7A7A", linestyle="-", linewidth=s.LW)

if __name__ == "__main__":
    t = pd.read_csv(os.path.join(RAW, "intron_3prime_common_depth.tsv"), sep="\t")
    fig = s.plt.figure(figsize=(s.FULL, 74 * s.MM))
    x = t["dist_to_3ss"]
    axes = [s.axes_mm(fig, 14 + 58 * k, 8, 44, 44) for k in range(3)]
    for ax, col, note in zip(axes, ("observed", "common_depth", "log2_rise"),
                             ("As observed", "Common depth", "Rise towards the junction")):
        for g in s.GROUPS:
            ax.plot(x, t[f"{g}_{col}"], **s.GROUP_STYLE[g])
        ax.set_xlim(200, 1)
        ax.set_xticks([200, 150, 100, 50, 1])
        ax.set_xlabel("Distance to 3′ splice site (bp)")
        ax.grid(axis="y", color=s.GRID, lw=0.5)
        s.panel_note(ax, note)
    axes[0].plot(x, t["Input_observed"], **INPUT)
    axes[2].plot(x, t["Input_log2_rise"], **INPUT)
    for ax in axes[:2]:
        ax.set_ylim(0, 0.75)
        ax.set_yticks([0, 0.2, 0.4, 0.6])
        ax.set_ylabel("Fraction of introns with signal")
    axes[2].set_ylim(-0.02, 0.75)
    axes[2].set_yticks([0, 0.2, 0.4, 0.6])
    axes[2].set_ylabel("log$_2$ read rate, relative to 200 bp")
    for ax, k in zip(axes, "abc"):
        s.panel_letter(ax, k, dx_mm=-12)
    h = [s.Line2D([], [], label=f"{g[0]} → {g[1]}  ({n / 1e6:.2f} M)", **s.GROUP_STYLE[g])
         for g, n in zip(s.GROUPS, o.reads())]
    n = pd.read_csv(o.d.MAPPING, sep="\t").set_index("library").loc["MeDIP_Input", o.d.DEPTH_COLUMN]
    h.append(s.Line2D([], [], label=f"Input  ({n / 1e6:.2f} M)", **INPUT))
    fig.legend(handles=h, ncol=5, loc="lower left", bbox_to_anchor=(14 / 180, 1.5 / 74), borderaxespad=0,
               borderpad=0, handlelength=2.6, columnspacing=1.8, title="Origin → destination (usable reads)",
               title_fontsize=7, alignment="left")
    s.save(fig, OUT, "figS10_intron_3prime_occurrence")
