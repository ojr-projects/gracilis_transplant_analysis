"""Figure 6: per-base occurrence over the last 200 bp of introns (1 and 2 pooled)."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import style as s

RAW, OUT = s.topic_dirs(__file__)

if __name__ == "__main__":
    t = s.load("intron3p_occurrence_ncbi.tsv")
    if list(t["dist_to_3ss"]) != list(range(200, 0, -1)):
        raise SystemExit("intron3p table: expected 200 positions, 5' to 3'")
    fig = s.plt.figure(figsize=(s.SINGLE, 66 * s.MM))
    ax = s.axes_mm(fig, 14, 4, 66, 50)
    for g in s.GROUPS:
        ax.plot(t["dist_to_3ss"], t[g], **s.GROUP_STYLE[g])
    ax.set_xlim(200, 1)
    ax.set_xticks([200, 150, 100, 50, 1])
    ax.set_ylim(0, 0.5)
    ax.set_xlabel("Distance to 3′ splice site (bp)")
    ax.set_ylabel("Fraction of introns with signal")
    ax.grid(axis="y", color=s.GRID, lw=0.5)
    s.group_legend(ax, loc="lower left", bbox_to_anchor=(0.04, 0.04), ncol=2, columnspacing=1.5)
    s.save(fig, OUT, "fig6_intron_3prime")
