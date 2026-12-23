"""Figure 5: CpG observed/expected along the gene template (genome only, no MeDIP)."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import style as s

RAW, OUT = s.topic_dirs(__file__)


def draw(ax, names=True):
    t = s.load_profile("cpg_oe_profile.tsv")
    ax.axhline(1, color=s.INK2, lw=0.6, zorder=1)
    s.template_line(ax, t["cpg_oe"], color=s.INK, lw=s.LW)
    ax.set_ylim(0.6, 1.25)
    ax.set_yticks([0.6, 0.8, 1.0, 1.2])
    ax.set_ylabel("CpG observed /\nexpected")
    s.template_axis(ax, names)


if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, 40 * s.MM))
    draw(s.axes_mm(fig, 15, 4, 153, 26))      # same left edge and width as figures 1 and 2
    s.save(fig, OUT, "fig5_cpg_oe")
