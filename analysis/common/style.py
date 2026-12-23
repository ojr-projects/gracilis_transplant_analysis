"""Shared palette, type, gene-template axis, stage 09 table loading and saving for analysis/ figures.

Every plotting script imports this module, so an entity looks the same in every figure:
  groups      hue = origin (V blue, M vermillion); line = destination (V solid, M dashed)
  deciles     one purple ramp, light = lowest expression, dark = highest
  log2 ratios two hues around a neutral zero (teal above, ochre below)

At the top of a script in analysis/<topic>/{analysis_scripts,plotting_scripts}/:

    import os, sys
    sys.dont_write_bytecode = True      # no __pycache__ directories
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
    import style as s
    RAW, OUT = s.topic_dirs(__file__)   # the topic's outputs_raw/ and plots_and_tables/
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
MODELS = os.path.join(REPO, "09_methylome_models", "results", "models")   # read only


def topic_dirs(script):
    """(outputs_raw, plots_and_tables) of the topic a script belongs to; pass __file__."""
    topic = os.path.dirname(os.path.dirname(os.path.abspath(script)))
    return os.path.join(topic, "outputs_raw"), os.path.join(topic, "plots_and_tables")


# ---- type and chrome -------------------------------------------------------------------
# Arial if the machine has it (here: the Windows fonts seen from WSL), else a lookalike.
for _f in ("arial.ttf", "arialbd.ttf"):
    _p = os.path.join("/mnt/c/Windows/Fonts", _f)
    if os.path.exists(_p):
        font_manager.fontManager.addfont(_p)
_have = {f.name for f in font_manager.fontManager.ttflist}
FONT = next(f for f in ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans") if f in _have)

INK, INK2, RULE, GRID = "#222222", "#555555", "#C9C9C9", "#ECECEC"
LW = 1.2
MM = 1 / 25.4
FULL, SINGLE = 180 * MM, 88 * MM     # two-column and one-column widths, inches

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": [FONT], "font.size": 7.5,
    "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.cal": FONT,
    "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.edgecolor": INK2, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "legend.frameon": False, "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round",
    "pdf.fonttype": 42, "ps.fonttype": 42, "figure.facecolor": "white",
})

# ---- entities --------------------------------------------------------------------------
GROUPS = ("VV", "VM", "MV", "MM")                     # origin, then destination
ORIGIN_COLOUR = {"V": "#0072B2", "M": "#D55E00"}      # Okabe-Ito blue, vermillion
DEST_DASH = {"V": "-", "M": (0, (3.2, 1.6))}
GROUP_STYLE = {g: dict(color=ORIGIN_COLOUR[g[0]], linestyle=DEST_DASH[g[1]], linewidth=LW)
               for g in GROUPS}

DECILES = range(1, 11)
_ramp = LinearSegmentedColormap.from_list("decile", ["#CDBFE6", "#8A63BF", "#2B0A57"])
DECILE_COLOUR = {d: _ramp((d - 1) / 9) for d in DECILES}

POS, NEG = "#1B8A7A", "#B98A1D"                       # log2 ratio above / below zero

# ---- template --------------------------------------------------------------------------
NB = 20
FEATURES = (("promoter", "Promoter"), ("utr5", "5′ UTR"), ("cds1", "CDS 1"),
            ("intron1", "Intron 1"), ("cds2", "CDS 2"), ("intron2", "Intron 2"),
            ("cds3", "CDS 3"), ("utr3", "3′ UTR"), ("flank3", "3′ flank"))
KEYS = [k for k, _ in FEATURES]
NBINS = NB * len(FEATURES)


def load(name):
    """A stage 09 model table by file name."""
    return pd.read_csv(os.path.join(MODELS, name), sep="\t")


def load_profile(name):
    """A 180-row bin table, checked to be the template in order."""
    t = load(name)
    check_template(t, name)
    return t


def check_template(t, name):
    want = [k for k in KEYS for _ in range(NB)]
    if (list(t["feature"]) != want or list(t["bin"]) != list(range(1, NBINS + 1))
            or list(t["bin_in_feature"]) != list(range(1, NB + 1)) * len(KEYS)):
        raise SystemExit(f"{name}: rows are not the 9 x {NB} template in order")


def template_line(ax, y, **kw):
    """Draw a 180-bin profile, one stroke per feature.

    Features are binned and averaged separately (a gene may lack one), so the line is
    broken at each boundary rather than joined across it.
    """
    y = np.asarray(y, float)
    x = np.arange(NBINS) + 0.5
    if len(y) != NBINS:
        raise SystemExit(f"expected {NBINS} bins, got {len(y)}")
    at = np.arange(NB, NBINS, NB)
    return ax.plot(np.insert(x, at, at), np.insert(y, at, np.nan), **kw)


def mark_thin(ax, y, thin):
    """Small open crosses on cells whose Input support is flagged thin."""
    i = np.flatnonzero(np.asarray(thin) == 1)
    if len(i):
        ax.plot(i + 0.5, np.asarray(y)[i], "x", color=INK2, ms=2.5, mew=0.5, zorder=5)


def template_axis(ax, names=True, grid=True):
    """Feature boundaries as light rules; optionally gene model and names under the axis."""
    ax.set_xlim(0, NBINS)
    ax.set_xticks([])
    for b in range(NB, NBINS, NB):
        ax.axvline(b, color=RULE, lw=0.5, zorder=0)
    if grid:
        ax.grid(axis="y", color=GRID, lw=0.5)
    if names:
        gene_model(ax)


def gene_model(ax):
    """Gene model drawn in points below the axis, so its size is the same in every figure."""
    ax.spines["bottom"].set_visible(False)
    h = ax.get_position().height * ax.figure.get_figheight() * 72    # axes height, pt
    tr = blended_transform_factory(ax.transData, ax.transAxes)
    y0 = -8 / h
    ax.plot([0, NBINS], [y0, y0], color=INK2, lw=0.7, transform=tr, clip_on=False, zorder=1)
    for j, (key, label) in enumerate(FEATURES):
        half = {"cds": 3.6, "utr": 2.0}.get(key[:3], 0) / h
        if half:
            ax.add_patch(Rectangle((j * NB, y0 - half), NB, 2 * half, transform=tr,
                                   facecolor="#8C8C8C" if key[:3] == "cds" else "#D0D0D0",
                                   edgecolor="white", lw=0.6, clip_on=False, zorder=2))
        ax.text((j + 0.5) * NB, y0 - 6 / h, label, transform=tr, ha="center", va="top",
                fontsize=7, color=INK)
    for x, s, ha in ((-1.5, "5′", "right"), (NBINS + 1.5, "3′", "left")):
        ax.text(x, y0, s, transform=tr, ha=ha, va="center", fontsize=7, color=INK2)


def group_legend(ax, **kw):
    """Legend of the four groups, identical wherever it appears."""
    h = [Line2D([], [], label=f"{g} ({g[0]} → {g[1]})", **GROUP_STYLE[g]) for g in GROUPS]
    opts = dict(title="Origin → destination", title_fontsize=7, handlelength=2.6,
                labelspacing=0.35, borderaxespad=0, alignment="left",
                frameon=True, facecolor="white", edgecolor="none", framealpha=1, borderpad=0.2)
    opts.update(kw)
    return ax.legend(handles=h, **opts)


def end_labels(ax, ends, x, gap_pt=7.5):
    """Labels right of the line ends, spread to gap_pt, with a leader back to each line."""
    h = ax.get_position().height * ax.figure.get_figheight() * 72
    lo, hi = ax.get_ylim()
    gap = gap_pt * (hi - lo) / h
    items = sorted(ends.items(), key=lambda kv: kv[1])
    pos = [v for _, v in items]
    for _ in range(200):                      # push close neighbours apart symmetrically
        for i in range(len(pos) - 1):
            d = gap - (pos[i + 1] - pos[i])
            if d > 0:
                pos[i] -= d / 2
                pos[i + 1] += d / 2
    span = ax.get_xlim()[1] - ax.get_xlim()[0]
    for (g, v), p in zip(items, pos):
        ax.plot([x, x + 0.018 * span], [v, p], color=INK2, lw=0.4, clip_on=False)
        ax.text(x + 0.022 * span, p, g, va="center", ha="left", fontsize=7, clip_on=False)


def decile_key(cax):
    """Discrete colour key, decile 1 at the bottom."""
    for d in DECILES:
        cax.add_patch(Rectangle((0, d - 1), 1, 1, facecolor=DECILE_COLOUR[d],
                                edgecolor="white", lw=0.6))
    cax.set(xlim=(0, 1), ylim=(0, 10), xticks=[])
    cax.yaxis.tick_right()
    cax.set_yticks([d - 0.5 for d in DECILES],
                   ["1 (lowest)"] + [str(d) for d in range(2, 10)] + ["10 (highest)"])
    cax.tick_params(length=0, pad=2)
    for s in cax.spines.values():
        s.set_visible(False)
    cax.set_title("Expression\ndecile", fontsize=7, loc="left", pad=4)


def axes_mm(fig, left, top, width, height, **kw):
    """Axes placed in mm from the top-left corner of the figure."""
    W, H = fig.get_figwidth() / MM, fig.get_figheight() / MM
    return fig.add_axes([left / W, 1 - (top + height) / H, width / W, height / H], **kw)


def panel_letter(ax, letter, dx_mm=-13, dy_mm=2.2):
    ax.annotate(letter, (0, 1), xycoords="axes fraction", textcoords="offset points",
                xytext=(dx_mm * 72 * MM, dy_mm * 72 * MM), fontsize=9, fontweight="bold",
                ha="left", va="center")


def panel_note(ax, text):
    """Short descriptor above the panel's top-left corner."""
    ax.annotate(text, (0, 1), xycoords="axes fraction", textcoords="offset points",
                xytext=(0, 2.2 * 72 * MM), fontsize=7.5, ha="left", va="center")


def save(fig, outdir, stem):
    """PNG (300 dpi) and PDF in outdir, normally the topic's plots_and_tables/."""
    fig.savefig(os.path.join(outdir, stem + ".png"), dpi=300)
    fig.savefig(os.path.join(outdir, stem + ".pdf"), metadata={"CreationDate": None})
    plt.close(fig)
    print("wrote", stem)
