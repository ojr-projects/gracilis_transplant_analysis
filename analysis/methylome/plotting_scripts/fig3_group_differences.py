"""Figure 3: per-bin log2 odds ratios of occurrence for the three contrasts and the
interaction. Descriptive: one pooled library per group, no replication, no tests."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import numpy as np

import style as s

RAW, OUT = s.topic_dirs(__file__)

PANELS = (("log2OR_OvO", "Origin: (VV, VM) over (MV, MM)"),
          ("log2OR_DvD", "Destination: (VV, MV) over (VM, MM)"),
          ("log2OR_SvC", "Change vs Static: (VM, MV) over (VV, MM)"),
          ("log2ROR_interaction", "Interaction: (VV / VM) over (MV / MM)"))


def draw(ax, y, note, names):
    x = np.arange(s.NBINS) + 0.5
    for j in range(len(s.FEATURES)):                # fill per feature, like the line
        i = slice(j * s.NB, (j + 1) * s.NB)
        for sign, colour in ((1, s.POS), (-1, s.NEG)):
            ax.fill_between(x[i], 0, np.where(sign * y[i] > 0, y[i], 0), color=colour,
                            alpha=0.22, lw=0)
    s.template_line(ax, np.where(y >= 0, y, np.nan), color=s.POS, lw=s.LW)
    s.template_line(ax, np.where(y <= 0, y, np.nan), color=s.NEG, lw=s.LW)
    ax.axhline(0, color=s.INK2, lw=0.6, zorder=3)
    ax.set_ylim(-0.6, 0.6)
    ax.set_yticks([-0.5, 0, 0.5])
    s.template_axis(ax, names)
    s.panel_note(ax, note)


if __name__ == "__main__":
    t = s.load_profile("odds_ratios_ncbi.tsv")
    fig = s.plt.figure(figsize=(s.FULL, 118 * s.MM))
    for k, (col, note) in enumerate(PANELS):
        ax = s.axes_mm(fig, 20, 6 + 27 * k, 154, 21)
        draw(ax, t[col].to_numpy(), note, names=k == len(PANELS) - 1)
        ax.set_ylabel("log$_2$ ratio of\nodds ratios" if col.startswith("log2ROR")
                      else "log$_2$ odds\nratio")
        ax.yaxis.set_label_coords(-0.052, 0.5)
        s.panel_letter(ax, "abcd"[k], dx_mm=-18)
        if k < len(PANELS) - 1:
            ax.spines["bottom"].set_visible(False)
    s.save(fig, OUT, "fig3_group_differences")
