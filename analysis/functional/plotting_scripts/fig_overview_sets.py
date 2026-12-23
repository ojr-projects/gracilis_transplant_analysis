"""Overview: gene-set scores in the 12 libraries, with the share of each score's variance by soil and origin."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from matplotlib.colors import LinearSegmentedColormap, Normalize

from panels import *

CMAP = LinearSegmentedColormap.from_list("score", ["#6E4F08", s.NEG, "#EAD9AE", "#FFFFFF", "#A9D8D0", s.POS, "#0B4F45"])
LIM = 1.25
BROAD = ["Epithelium development", "Circulatory system development", "Neuron development", "Ion transport", "Signal transduction"]
CELL_H, GAP = 5, 0.7                     # mm; rows

if __name__ == "__main__":
    t = raw("set_scores_by_library.tsv")
    t["part"] = np.where(t.block != "Follow neither", t.block, np.where(t.set.isin(BROAD), "broad", "library"))
    names = {"Follow the soil": "Follow the soil", "Differs by origin": "Differs by origin",
             "broad": "Follow neither:\nlittle change", "library": "Follow neither:\nvary between\nlibraries"}
    libs = [x for g in ORDER for x in t.columns if x.startswith("RNA_") and group(x) == g]
    xs = np.array([i + 0.35 * (i // 3) + 0.35 * (i // 6) for i in range(12)])
    ys, y, last = [], 0, None
    for p in t.part:
        y += GAP if last not in (None, p) else 0
        ys.append(y)
        y, last = y + 1, p
    H = 24 + CELL_H * y + 25
    fig = s.plt.figure(figsize=(s.FULL, H * s.MM))
    ax = s.axes_mm(fig, 70, 24, 78, CELL_H * y)
    norm = Normalize(-LIM, LIM)
    for yy, (_, r) in zip(ys, t.iterrows()):
        for x, l in zip(xs, libs):
            ax.add_patch(s.Rectangle((x, yy), 1, 1, facecolor=CMAP(norm(r[l])), edgecolor="white", lw=0.8))
    ax.set(xlim=(0, xs[-1] + 1), ylim=(y, 0), xticks=[])
    ax.set_yticks([v + 0.5 for v in ys], [f"{a} ({n:,})" for a, n in zip(t.set, t.genes)])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    W = xs[-1] + 1
    up = lambda mm: -mm / CELL_H
    for i, g in enumerate(ORDER):
        c = xs[3 * i + 1] + 0.5
        ax.plot(c - 1.0, up(9.5), clip_on=False, **marker(g, 4))
        ax.text(c - 0.55, up(9.5), ARROW[g], va="center", fontsize=7.5)
        for k in range(3):
            ax.text(xs[3 * i + k] + 0.5, up(1), libs[3 * i + k].split("_")[2], ha="center", va="bottom", fontsize=6.3, color=s.INK2)
    for a, b, lab in ((0, 5, "Living in Furnas soil"), (6, 11, "Living in Macela soil")):
        ax.plot([xs[a], xs[b] + 1], [up(13)] * 2, color=s.INK2, lw=0.7, clip_on=False)
        ax.text((xs[a] + xs[b] + 1) / 2, up(14), lab, ha="center", va="bottom", fontsize=7.5)
    for p in dict.fromkeys(t.part):
        q = [v for v, w in zip(ys, t.part) if w == p]
        ax.annotate(names[p], (0, (q[0] + q[-1] + 1) / 2), xycoords=("axes fraction", "data"), xytext=(-67 * 72 * s.MM, 0),
                    textcoords="offset points", va="center", fontsize=7.5, fontweight="bold", linespacing=1.15)
    # variance shares
    b = s.axes_mm(fig, 151, 24, 25, CELL_H * y)
    for yy, r in zip(ys, t.itertuples()):
        left = 0
        for v, c in ((r.share_destination, "#4D4D4D"), (r.share_origin, "#9A9A9A"), (r.share_interaction, "#C9C9C9"),
                     (r.share_within_group, "#EFEFEF")):
            b.add_patch(s.Rectangle((left, yy + 0.18), v, 0.64, facecolor=c, edgecolor="white", lw=0.5))
            left += v
    b.set(xlim=(0, 1), ylim=(y, 0), yticks=[])
    b.set_xticks([0, 0.5, 1], ["0", "50", "100"])
    b.spines["left"].set_visible(False)
    b.annotate("Share of the score's\nvariance (%)", (0, 1), xycoords="axes fraction", xytext=(0, 3), textcoords="offset points", fontsize=7, va="bottom")
    fig.legend(handles=[s.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="#BBBBBB", lw=0.4, label=l) for c, l in
                        (("#4D4D4D", "Soil (destination)"), ("#9A9A9A", "Origin"), ("#C9C9C9", "Soil × origin"),
                         ("#EFEFEF", "Between libraries of a group"))],
               ncol=2, loc="upper right", bbox_to_anchor=(178 / 180, 1 - (H - 17) / H), borderaxespad=0, borderpad=0, handlelength=1,
               handleheight=0.9, columnspacing=1.2, labelspacing=0.5)
    cax = s.axes_mm(fig, 70, H - 16, 34, 2.6)
    fig.colorbar(s.plt.cm.ScalarMappable(norm, CMAP), cax=cax, orientation="horizontal", ticks=[-1, 0, 1], extend="both")
    cax.set_xticklabels(["−1", "0", "+1"])
    cax.tick_params(length=2)
    cax.set_xlabel("Set score (mean z of its genes)", labelpad=2)
    print("scores beyond the colour range:", [(r.set, l, round(getattr(r, l), 2)) for r in t.itertuples() for l in libs if abs(getattr(r, l)) > LIM])
    s.save(fig, OUT, "Overview_gene_sets_by_library")
