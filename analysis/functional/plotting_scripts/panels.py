"""Panel elements shared by the figures of analysis/functional."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import numpy as np
import pandas as pd

import style as s

RAW, OUT = s.topic_dirs(__file__)
NS = "#B9B9B9"
ORDER = ("VV", "MV", "VM", "MM")          # the two groups in Furnas soil, then the two in Macela soil
ARROW = {g: f"{g[0]}→{g[1]}" for g in s.GROUPS}


def raw(name, **k):
    return pd.read_csv(os.path.join(RAW, name), sep="\t", **k)


def group(library):
    return library.split("_")[1]


def marker(g, ms=4):
    """Origin by hue; destination by marker: filled circle Furnas, open square Macela."""
    c = s.ORIGIN_COLOUR[g[0]]
    return dict(marker="o" if g[1] == "V" else "s", ms=ms, mew=0.9, mec=c, mfc=c if g[1] == "V" else "white", ls="")


def group_key(fig, x_mm, y_mm, ncol=4, **kw):
    """Legend of the four treatments, placed in mm from the top-left corner of the figure."""
    W, H = fig.get_figwidth() / s.MM, fig.get_figheight() / s.MM
    h = [s.Line2D([], [], label=ARROW[g], **marker(g)) for g in ORDER]
    o = dict(ncol=ncol, loc="upper left", bbox_to_anchor=(x_mm / W, 1 - y_mm / H), borderaxespad=0, borderpad=0,
             handletextpad=0.1, columnspacing=1.4)
    fig.legend(handles=h, **{**o, **kw})


def by_library(ax, v, floor=None, ms=4, names=True):
    """One gene, 12 libraries, log axis; dash = mean of the three libraries. v: Series by library.
    With floor, values below it are drawn at the floor (for libraries without reads)."""
    v = v.astype(float)
    if floor:
        v = v.clip(lower=floor)
    for i, g in enumerate(ORDER):
        y = v[[x for x in v.index if group(x) == g]].to_numpy()
        ax.plot([i - 0.32, i + 0.32], [y.mean()] * 2, color=s.INK2, lw=0.9, zorder=2, solid_capstyle="butt")
        ax.plot(i + np.array([-0.17, 0, 0.17]), y, zorder=3, **marker(g, ms))
    lo, hi = v.min(), v.max()
    pad = max(0.12, 0.1 * np.log10(hi / lo))
    ax.set(yscale="log", xlim=(-0.6, 3.6), ylim=(lo / 10 ** pad, hi * 10 ** pad))
    span = np.log10(hi / lo) + 2 * pad
    subs = (1,) if span > 2 else (1, 3) if span > 1.1 else (1, 2, 5) if span > 0.75 else (1, 1.5, 2, 3, 4, 5, 6, 8)
    a, b = ax.get_ylim()
    t = [m * 10.0 ** e for e in range(-1, 6) for m in subs if a <= m * 10.0 ** e <= b]
    ax.set_yticks(t, [f"{x:,.0f}" if x >= 1 else f"{x:g}" for x in t])
    ax.yaxis.set_minor_locator(s.plt.NullLocator())
    ax.grid(axis="y", color=s.GRID, lw=0.5)
    ax.set_xticks(range(4), [ARROW[g] for g in ORDER] if names else [])
    ax.tick_params(axis="x", length=0, labelsize=6.3)
    ax.tick_params(axis="y", labelsize=6.3, pad=1.5)


def title(ax, name, sub, dy=1.6):
    """Gene name and, below it in grey, its identifier."""
    ax.annotate(name, (0, 1), xycoords="axes fraction", xytext=(0, (dy + 3) * 72 * s.MM), textcoords="offset points",
                fontsize=7, va="center")
    ax.annotate(sub, (0, 1), xycoords="axes fraction", xytext=(0, dy * 72 * s.MM), textcoords="offset points",
                fontsize=6, color=s.INK2, va="center")


def ptext(p):
    """Adjusted p for a label."""
    if not np.isfinite(p):
        return "not tested"
    if p >= 0.001:
        return f"{p:.2g}"
    m, e = f"{p:.0e}".split("e")
    return f"{m} × 10$^{{{int(e)}}}$".replace("-", "−")


def signed(v, d=2):
    return f"{v:+.{d}f}".replace("-", "−")
