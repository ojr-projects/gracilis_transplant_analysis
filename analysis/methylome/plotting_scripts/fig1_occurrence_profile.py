"""Figure 1: fraction of genes with MeDIP signal along the gene template, per group."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import style as s

RAW, OUT = s.topic_dirs(__file__)


def draw(ax, names=True):
    t = s.load_profile("occurrence_profile_ncbi.tsv")
    for g in s.GROUPS:
        s.template_line(ax, t[g], **s.GROUP_STYLE[g])
    ax.set_ylim(0, 0.5)
    ax.set_ylabel("Fraction of genes\nwith signal")
    s.template_axis(ax, names)
    s.end_labels(ax, {g: t[g].iloc[-1] for g in s.GROUPS}, s.NBINS)


if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, 64 * s.MM))
    ax = s.axes_mm(fig, 15, 4, 153, 50)
    draw(ax)
    s.group_legend(ax, loc="lower right", bbox_to_anchor=(0.99, 0.03), ncol=4,
                   columnspacing=1.6)
    s.save(fig, OUT, "fig1_occurrence_profile")
