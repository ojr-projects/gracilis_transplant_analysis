"""Main Figure 3, panels a and b.

fig3a_expression_deciles    log2 MeDIP over Input by expression decile (per gene; as figure 4a)
fig3b_occurrence_profile    fraction of genes with signal per library: as observed, and at a common
                            library depth, so the vertical offsets are not read as biology
fig3_main_ab                both, with 58 mm left free below for panel c
fig3_main_abc               the same with panel c, drawn by ../../mirna_network's own function
Data: stage 09 tables; outputs_raw/occurrence_common_depth.tsv (occurrence_at_common_depth.py).
"""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis_scripts"))
import pandas as pd

import fig4_expression_deciles as f4
import occurrence_at_common_depth as o
import style as s

RAW, OUT = s.topic_dirs(__file__)
LEFT, WIDTH = 15, 134
H_A, H_B, H_C = 61, 88, 58          # mm


def reads_legend(ax, title="Library (usable reads)", **kw):
    """The four groups with their library size."""
    h = [s.Line2D([], [], label=f"{g[0]} → {g[1]} ({n / 1e6:.2f} M)", **s.GROUP_STYLE[g])
         for g, n in zip(s.GROUPS, o.reads())]
    opts = dict(title=title, title_fontsize=7, handlelength=2.1, handletextpad=0.5, labelspacing=0.45,
                borderaxespad=0, borderpad=0, alignment="left", loc="upper left")
    opts.update(kw)
    return ax.legend(handles=h, **opts)


def panel_a(fig, top, letter=True):
    ax = s.axes_mm(fig, LEFT, top + 5, WIDTH, 45)
    f4.draw(ax, "bygene")
    s.decile_key(s.axes_mm(fig, LEFT + WIDTH + 5, top + 12, 4, 37))
    if letter:
        s.panel_letter(ax, "a", dy_mm=2.6)
    return ax


def panel_b(fig, top, letter=True):
    t = pd.read_csv(os.path.join(RAW, "occurrence_common_depth.tsv"), sep="\t")
    s.check_template(t, "occurrence_common_depth.tsv")
    for k, (col, note) in enumerate((("observed", "As observed: heights follow library depth"),
                                     ("common_depth", "Adjusted to a common depth"))):
        ax = s.axes_mm(fig, LEFT, top + 7 + 39 * k, WIDTH, 32)
        for g in s.GROUPS:
            s.template_line(ax, t[f"{g}_{col}"], **s.GROUP_STYLE[g])
        ax.set_ylim(0, 0.5)
        ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
        ax.set_ylabel("Fraction of genes\nwith signal")
        s.template_axis(ax, names=k == 1)
        if k == 0:
            ax.spines["bottom"].set_visible(False)
            reads_legend(ax, title="Origin → destination\n(usable reads)", bbox_to_anchor=(1.025, 1))
            if letter:
                s.panel_letter(ax, "b", dy_mm=2.6)
        s.panel_note(ax, note)


def panel_c():
    """Drawing function of panel c, from the network topic; None until that topic has made the panel."""
    topic = os.path.join(s.REPO, "analysis", "mirna_network")
    if not os.path.exists(os.path.join(topic, "plots_and_tables", "fig3c_network_degree.png")):
        return None
    sys.path.insert(0, os.path.join(topic, "plotting_scripts"))
    import fig_target_network
    return fig_target_network.degree


if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, H_A * s.MM))
    panel_a(fig, 0, letter=False)
    s.save(fig, OUT, "fig3a_expression_deciles")

    fig = s.plt.figure(figsize=(s.FULL, H_B * s.MM))
    panel_b(fig, 0, letter=False)
    s.save(fig, OUT, "fig3b_occurrence_profile")

    fig = s.plt.figure(figsize=(s.FULL, (H_A + H_B + H_C) * s.MM))
    panel_a(fig, 0)
    panel_b(fig, H_A)
    s.save(fig, OUT, "fig3_main_ab")

    draw_c = panel_c()
    if draw_c is None:
        print("panel c not drawn yet by analysis/mirna_network: fig3_main_abc not made")
    else:
        fig = s.plt.figure(figsize=(s.FULL, (H_A + H_B + H_C) * s.MM))
        panel_a(fig, 0)
        panel_b(fig, H_A)
        ax = s.axes_mm(fig, LEFT + 2, H_A + H_B + 5, 68, 41)        # the size it is drawn at there
        draw_c(ax)
        s.panel_letter(ax, "c", dx_mm=-15, dy_mm=2.6)
        s.save(fig, OUT, "fig3_main_abc")
