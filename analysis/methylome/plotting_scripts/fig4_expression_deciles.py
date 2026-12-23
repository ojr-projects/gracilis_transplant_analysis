"""Figure 4: methylation along the template by expression decile.

fig4_expression_deciles         log2 MeDIP / Input; a, per gene; b, rank-aligned
fig4_expression_deciles_as_published   rank-aligned summed MeDIP depth, no Input, the
                                quantity of the original Fig. 3a
"""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import style as s

RAW, OUT = s.topic_dirs(__file__)


def draw(ax, mode, names=True):
    name = f"expr_decile_over_input_{mode}.tsv"
    t = s.load(name)
    ax.axhline(0, color=s.INK2, lw=0.6, zorder=1)
    for d in s.DECILES:
        u = t[t["decile"] == d].reset_index(drop=True)
        s.check_template(u, f"{name}, decile {d}")
        y = u["log2_ip_over_input"]
        s.template_line(ax, y, color=s.DECILE_COLOUR[d], lw=s.LW)
        s.mark_thin(ax, y, u["input_thin"])
    ax.set_ylim(-1.75, 1.25)
    ax.set_yticks([-1.5, -1, -0.5, 0, 0.5, 1])
    ax.set_ylabel("MeDIP / Input\n(log$_2$ depth ratio)")
    s.template_axis(ax, names)


def draw_published(ax):
    t = s.load("expr_decile_depth_rankaligned.tsv").set_index("decile")
    if list(t.columns) != [f"{k}_{b:02d}" for k in s.KEYS for b in range(1, s.NB + 1)]:
        raise SystemExit("expr_decile_depth_rankaligned.tsv: unexpected columns")
    for d in s.DECILES:
        s.template_line(ax, t.loc[d], color=s.DECILE_COLOUR[d], lw=s.LW)
    ax.set_ylim(0, 4)
    ax.set_ylabel("Summed MeDIP depth\n(rescaled CPM, 4 libraries)")
    s.template_axis(ax)


if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, 123 * s.MM))
    a = s.axes_mm(fig, 15, 7, 138, 48)
    b = s.axes_mm(fig, 15, 65, 138, 48)
    draw(a, "bygene", names=False)
    draw(b, "rankaligned")
    s.panel_note(a, "Per gene")
    s.panel_note(b, "Rank-aligned across libraries, as in the original publication (here over Input)")
    s.panel_letter(a, "a")
    s.panel_letter(b, "b")
    s.decile_key(s.axes_mm(fig, 158, 14, 4, 40))
    s.save(fig, OUT, "fig4_expression_deciles")

    fig = s.plt.figure(figsize=(s.FULL, 67 * s.MM))
    ax = s.axes_mm(fig, 15, 7, 138, 50)
    draw_published(ax)
    s.panel_note(ax, "Rank-aligned across libraries, as in the original publication (not divided by Input)")
    s.decile_key(s.axes_mm(fig, 158, 14, 4, 40))
    s.save(fig, OUT, "fig4_expression_deciles_as_published")
