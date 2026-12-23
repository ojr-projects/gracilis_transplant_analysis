"""Supplementary Figures S2 (RNA) and S3 (miRNA): MA plots of the five contrasts.

y is stage 11's log2FC_shrunk (DESeq2 lfcShrink, type "normal"); nothing is re-fitted."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, "..", "..", "common"))
sys.path.insert(0, os.path.join(_here, "..", "analysis_scripts"))
import contrasts as c
import style as s

RAW, OUT = s.topic_dirs(__file__)
FIGURES = {"rna": dict(stem="Supplementary_Figure_S2", unit="genes", ylim=3.5, size=1.3),
           "mirna": dict(stem="Supplementary_Figure_S3", unit="miRNAs", ylim=2.2, size=3.5)}
NS = "#B9B9B9"


def draw(ax, d, key, size, unit):
    n, name, a, b = c.CONTRASTS[key]
    for direction, colour, z in (("ns", NS, 1), ("up", s.POS, 3), ("down", s.NEG, 3)):
        h = d[d["direction"] == direction]
        ax.scatter(h["baseMean"], h["log2FC_shrunk"], s=size if direction == "ns" else 1.6 * size,
                   color=colour, lw=0, zorder=z, rasterized=True)
        if direction != "ns":
            up = direction == "up"
            ax.text(0.03, 0.97 if up else 0.03, f"{len(h):,} {direction}", transform=ax.transAxes,
                    ha="left", va="top" if up else "bottom", fontsize=7,
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.8), zorder=2)
    ax.axhline(0, color=s.INK2, lw=0.6, zorder=4)
    s.panel_note(ax, f"{n}  {name}: ({a}) over ({b})" if n < 4 else f"{n}  {name}")


if __name__ == "__main__":
    for assay, f in FIGURES.items():
        fig = s.plt.figure(figsize=(s.FULL, 126 * s.MM))
        axes = [s.axes_mm(fig, 14 + 57 * (k % 3), 8 + 60 * (k // 3), 49, 46) for k in range(5)]
        for k, (ax, key) in enumerate(zip(axes, c.CONTRASTS)):
            d = c.load_de(assay, key)
            if d["log2FC_shrunk"].abs().max() > f["ylim"]:
                raise SystemExit(f"{assay} {key}: points outside the y axis")
            ax.set(xscale="log", xlim=(0.4, 2e5 if assay == "rna" else 2e6),
                   ylim=(-f["ylim"], f["ylim"]))
            ax.xaxis.set_major_locator(s.plt.LogLocator(numticks=4))
            ax.yaxis.set_major_locator(s.plt.MultipleLocator(1))
            ax.xaxis.set_minor_locator(s.plt.NullLocator())
            ax.grid(axis="y", color=s.GRID, lw=0.5)
            draw(ax, d, key, f["size"], f["unit"])
            if k % 3 == 0:
                ax.set_ylabel("Shrunken log$_2$ fold change")
            ax.set_xlabel("Mean normalised count")
        dot = dict(marker="o", ls="", ms=3.5, mew=0)
        key = [s.Line2D([], [], color=s.POS, label="Up in group A, adjusted p < 0.05", **dot),
               s.Line2D([], [], color=s.NEG, label="Down in group A, adjusted p < 0.05", **dot),
               s.Line2D([], [], color=NS, label=f"Other {f['unit']}", **dot)]
        fig.legend(handles=key, loc="upper left", borderaxespad=0, handletextpad=0.3,
                   bbox_to_anchor=((14 + 57 * 2) / 180, 1 - 76 / 126))
        s.save(fig, OUT, f["stem"])
