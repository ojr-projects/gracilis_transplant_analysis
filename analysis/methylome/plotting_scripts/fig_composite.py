"""Composite: occurrence, depth over Input, expression deciles and CpG o/e on one template."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import fig1_occurrence_profile as f1
import fig2_depth_over_input as f2
import fig4_expression_deciles as f4
import fig5_cpg_oe as f5
import style as s

RAW, OUT = s.topic_dirs(__file__)

if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, 187 * s.MM))
    left, width = 17, 132
    rows = ((5, 40), (52, 42), (101, 48), (156, 21))      # top, height in mm
    a, b, c, d = (s.axes_mm(fig, left, top, width, h) for top, h in rows)
    f1.draw(a, names=False)
    f2.draw(b, names=False)
    f4.draw(c, "bygene", names=False)
    f5.draw(d)
    s.group_legend(a, loc="lower right", bbox_to_anchor=(0.99, 0.03), ncol=4, columnspacing=1.4)
    s.decile_key(s.axes_mm(fig, 156, 109, 4, 40))
    for ax, letter in zip((a, b, c, d), "abcd"):
        s.panel_letter(ax, letter, dx_mm=-16, dy_mm=1.5)
    s.save(fig, OUT, "fig_composite")
