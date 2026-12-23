"""Figure 2: log2 MeDIP over Input depth along the gene template, per group."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import style as s

RAW, OUT = s.topic_dirs(__file__)


def draw(ax, names=True):
    t = s.load_profile("mean_depth_profile_ncbi_over_input.tsv")
    ax.axhline(0, color=s.INK2, lw=0.6, zorder=1)
    for g in s.GROUPS:
        s.template_line(ax, t[g], **s.GROUP_STYLE[g])
        s.mark_thin(ax, t[g], t["input_thin"])
    ax.set_ylim(-1.75, 1.25)
    ax.set_yticks([-1.5, -1, -0.5, 0, 0.5, 1])
    ax.set_ylabel("MeDIP / Input\n(log$_2$ depth ratio)")
    s.template_axis(ax, names)


if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, 64 * s.MM))
    ax = s.axes_mm(fig, 15, 4, 153, 50)
    draw(ax)
    s.group_legend(ax, loc="lower right", bbox_to_anchor=(0.99, 0.03), ncol=2,
                   columnspacing=1.6)
    s.save(fig, OUT, "fig2_depth_over_input")
