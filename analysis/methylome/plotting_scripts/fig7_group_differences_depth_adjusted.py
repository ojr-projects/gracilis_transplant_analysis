"""Figure 7: the group differences of figure 3 after adjusting for library depth.

Method and table: analysis_scripts/depth_adjusted_differences.py.
"""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis_scripts"))
import depth_adjusted_differences as d
import style as s

RAW, OUT = s.topic_dirs(__file__)
VERSIONS = (("unadjusted", "Unadjusted", dict(color="#9A9A9A", lw=0.8)),
            ("fixed_offset", "Fixed offset (slope 1)", dict(color="#B5468B", lw=s.LW)),
            ("fitted_slope", "Fitted slope", dict(color=s.INK, lw=s.LW)))


if __name__ == "__main__":
    t = d.compute()[0]              # unrounded values of outputs_raw/depth_adjusted_differences.tsv
    fig = s.plt.figure(figsize=(s.FULL, 126 * s.MM))
    for k, (c, note, _) in enumerate(d.CONTRASTS):
        ax = s.axes_mm(fig, 20, 14 + 27 * k, 154, 21)
        ax.axhline(0, color=s.INK2, lw=0.6, zorder=1)
        for v, _, st in VERSIONS:
            s.template_line(ax, t[f"{c}_{v}"], **st)
        ax.set_ylim(-0.6, 0.6)                          # as figure 3
        ax.set_yticks([-0.5, 0, 0.5])
        lo, hi = t.filter(regex=f"^{c}_").min().min(), t.filter(regex=f"^{c}_").max().max()
        if lo < -0.6 or hi > 0.6:
            raise SystemExit(f"{c}: values {lo:.2f} to {hi:.2f} leave the axis")
        ax.set_ylabel("log$_2$ difference\n(cloglog scale)")
        ax.yaxis.set_label_coords(-0.052, 0.5)
        last = k == len(d.CONTRASTS) - 1
        s.template_axis(ax, names=last)
        if not last:
            ax.spines["bottom"].set_visible(False)
        s.panel_note(ax, note)
        s.panel_letter(ax, "abcd"[k], dx_mm=-18)
    fig.legend(handles=[s.Line2D([], [], label=l, **st) for _, l, st in VERSIONS], ncol=3,
               loc="upper left", bbox_to_anchor=(20 / 180, 1 - 2 / 126), borderaxespad=0,
               borderpad=0, handlelength=2.6, columnspacing=2)
    s.save(fig, OUT, "fig7_group_differences_depth_adjusted")
