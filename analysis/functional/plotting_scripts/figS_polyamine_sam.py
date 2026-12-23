"""Supplementary: destination fold changes of the polyamine-synthesis and methionine/SAM-cycle genes."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from panels import *

ENZYMES = {"Methionine / SAM cycle": [("MAT", "MAT"), ("GNMT", "GNMT"), ("AHCY", "AHCY / AHCYL"), ("MTR", "MTR"), ("BHMT", "BHMT"),
                                      ("MTHFR", "MTHFR"), ("CBS", "CBS")],
           "Polyamine synthesis": [("ODC", "ODC"), ("OAZ1", "OAZ (ODC antizyme)"), ("AMD1", "AMD1"),
                                   ("spermidine synthase", "Spermidine synthase"), ("spermine synthase", "Spermine synthase"),
                                   ("MTAP", "MTAP"), ("DHPS", "DHPS"), ("DOHH", "DOHH")]}

if __name__ == "__main__":
    t = raw("polyamine_SAM_destination.tsv")
    rows, y = [], 0
    for path, es in ENZYMES.items():
        rows.append((y, path, None))
        y += 1
        for e, label in es:
            q = t[(t.pathway == path) & (t.enzyme == e)].sort_values("lfc_DvD", ascending=False)
            for k, r in enumerate(q.itertuples()):
                rows.append((y, label if k == 0 else "", r))
                y += 1
        y += 0.5
    assert sum(r is not None for *_, r in rows) == len(t)
    H = 3.6 * y + 24
    fig = s.plt.figure(figsize=(120 * s.MM, H * s.MM))
    ax = s.axes_mm(fig, 56, 5, 60, 3.6 * y)
    for yy, lab, r in rows:
        if r is None:
            ax.annotate(lab, (0, yy), xycoords=("axes fraction", "data"), xytext=(-54 * 72 * s.MM, 0), textcoords="offset points",
                        va="center", fontsize=7.5, fontweight="bold")
            continue
        ax.annotate(lab, (0, yy), xycoords=("axes fraction", "data"), xytext=(-54 * 72 * s.MM, 0), textcoords="offset points", va="center", fontsize=7)
        ax.annotate(r.gene, (0, yy), xycoords=("axes fraction", "data"), xytext=(-2, 0), textcoords="offset points", va="center", ha="right",
                    fontsize=6.3, color=s.INK2)
        c = (s.POS if r.lfc_DvD > 0 else s.NEG) if r.significant else "#8C8C8C"
        e = 1.96 * r.se_DvD
        ax.plot([r.lfc_DvD - e, r.lfc_DvD + e], [yy, yy], color=c, lw=1.1, solid_capstyle="butt", zorder=2)
        ax.plot(r.lfc_DvD, yy, "o", ms=3.8, mew=0.8, mec=c, mfc=c if r.significant else "white", zorder=3)
    assert (t.lfc_DvD.abs() + 1.96 * t.se_DvD).max() < 2.2
    ax.axvline(0, color=s.INK2, lw=0.6, zorder=1)
    ax.set(xlim=(-2.2, 2.2), ylim=(y - 0.6, -0.6), xticks=[-2, -1, 0, 1, 2], yticks=[])
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", color=s.GRID, lw=0.5)
    ax.set_xlabel("Destination: log$_2$ Furnas / Macela soil")
    dot = dict(marker="o", ls="", ms=3.8, mew=0.8)
    fig.legend(handles=[s.Line2D([], [], color=s.POS, label="Higher, adj. p < 0.05", **dot),
                        s.Line2D([], [], color=s.NEG, label="Lower, adj. p < 0.05", **dot),
                        s.Line2D([], [], mec="#8C8C8C", mfc="white", label="Not significant", **dot)],
               ncol=3, loc="lower left", bbox_to_anchor=(2 / 120, 2 / H), borderaxespad=0, borderpad=0, handletextpad=0.1, columnspacing=1.2)
    s.save(fig, OUT, "Supplementary_polyamine_SAM")
