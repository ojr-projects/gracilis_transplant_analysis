"""Figures: medip_vs_rna_level_flux (main result), medip_vs_rna_variance_signed (what the four libraries can and cannot show)."""
import os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); MM = 1 / 25.4
for f in ("arial.ttf", "arialbd.ttf"):                     # conventions copied from analysis/methylome/style.py
    if os.path.exists(p := os.path.join("/mnt/c/Windows/Fonts", f)): font_manager.fontManager.addfont(p)
FONT = next(f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in {x.name for x in font_manager.fontManager.ttflist})
INK, INK2, GRID, BLUE, GREY = "#222222", "#555555", "#ECECEC", "#0072B2", "#8C8C8C"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": [FONT], "font.size": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": INK2, "axes.linewidth": .6,
    "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False,
    "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42})
DIV = LinearSegmentedColormap.from_list("d", ["#B98A1D", "#F2F2F2", "#1B8A7A"])
r = pd.read_csv(f"{HERE}/results_tests.tsv", sep="\t"); x = pd.read_csv(f"{HERE}/results_exploratory.tsv", sep="\t")


def title(ax, k, t): ax.text(0, 1.06, k, transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right"); ax.text(.03, 1.06, t, transform=ax.transAxes)


def save(fig, s):
    fig.savefig(f"{HERE}/{s}.png", dpi=300); fig.savefig(f"{HERE}/{s}.pdf", metadata={"CreationDate": None}); plt.close(fig)


fig, (a, b, c) = plt.subplots(1, 3, figsize=(180 * MM, 68 * MM), gridspec_kw=dict(width_ratios=[1, .72, .8]))
fig.subplots_adjust(left=.055, right=.985, bottom=.17, top=.84, wspace=.95)
q = pd.read_csv(f"{HERE}/results_flux_by_level.tsv", sep="\t"); q = q[q.measure == "flux_total"]
g = pd.read_csv(f"{HERE}/results_grid.tsv", sep="\t"); g = g[g.x == "level"].pivot(index="flux_decile", columns="x_decile", values="log2_enrichment")
im = a.pcolormesh(np.arange(11) + .5, np.arange(11) + .5, g, cmap=DIV, vmin=-1.8, vmax=1.8, edgecolor="white", lw=.6)
a.set(xlabel="Gene-body methylation level, decile", ylabel="Expression variability, decile", xticks=range(1, 11), yticks=range(1, 11)); a.tick_params(length=0)
cb = fig.colorbar(im, ax=a, fraction=.05, pad=.03); cb.outline.set_visible(False); cb.set_label("log2 observed / expected", fontsize=7, labelpad=1); title(a, "a", "Genes per cell, both adjusted")
b.plot(q.quintile, q.unadjusted, "o--", color=GREY, ms=4, lw=1.2); b.errorbar(q.quintile, q.adjusted, [q.adjusted - q.lo, q.hi - q.adjusted], fmt="o-", color=BLUE, ms=4, lw=1.2)
b.text(3.25, -.55, "adjusted", ha="left", va="bottom"); b.text(2.75, -1.25, "unadjusted", ha="right", va="top")
b.set(xlabel="Methylation level, quintile", ylabel="log2 expression variance,\nrelative to quintile 1", xticks=range(1, 6)); b.grid(axis="y", color=GRID, lw=.5); title(b, "b", "Size of the difference")
R = lambda t, e="genebody": r[(r.test == t) & (r.element == e)].iloc[0]
rows = [("Gene body", R("level v total flux"), 1), ("Exons", R("level v total flux", "exon"), 1), ("Introns", R("level v total flux", "intron"), 1), ("Promoter (1 kb)", R("level v total flux", "promoter"), 1),
        ("Between groups", R("level v flux_between"), 1), ("Within groups", R("level v flux_within"), 1), ("Between, given within", R("level v between flux given within"), 1),
        ("CpG depletion (sequence)", R("minus CpG o/e v total flux, C_base"), 1), ("Control: Input reads", R("Input density v total flux"), 0), ("Control: simulated RNA", R("level v simulated constant-dispersion flux"), 0)]
for i, (l, v, real) in enumerate(rows): c.errorbar(v.rho, -i, xerr=[[v.rho - v.lo], [v.hi - v.rho]], fmt="o", ms=4, color=BLUE if real else GREY, lw=1.2)
c.axvline(0, color=INK2, lw=.6); c.set_yticks([-i for i in range(len(rows))], [l for l, *_ in rows]); c.tick_params(axis="y", length=0); c.spines["left"].set_visible(False); c.grid(axis="x", color=GRID, lw=.5)
c.set(xlabel="Partial Spearman ρ with\nexpression variability", xlim=(-.42, .06)); title(c, "c", "Tests and controls")
save(fig, "medip_vs_rna_level_flux")

fig, ax = plt.subplots(1, 3, figsize=(180 * MM, 68 * MM)); fig.subplots_adjust(left=.075, right=.985, bottom=.25, top=.86, wspace=.42)
n = pd.read_csv(f"{HERE}/medip_noise.tsv", sep="\t"); n = n[(n.element == "genebody") & (n.variant == "primary") & n.model.str.contains("trends") & ~((n.total_lo == 8) & (n.total_hi > 1e8))]
k = np.arange(len(n)); a, b, c = ax
a.plot(k, n.poisson_cv, "o--", color=GREY, ms=4, lw=1.2); a.plot(k, n.excess_cv, "o-", color=BLUE, ms=4, lw=1.2); a.text(1.3, .42, "counting noise"); a.text(.1, .115, "excess", va="top")
a.set_xticks(k, ["8–20", "20–40", "40–80", "80–160", "160–400", ">400"], rotation=30); a.set(xlabel="MeDIP reads per gene body, four libraries", ylabel="Between-library CV", ylim=(0, .6)); title(a, "a", "MeDIP variance is mostly noise")
v = [("raw CV v raw CV,\nno covariates", R("NAIVE CV v CV, no covariates, real MeDIP").rho, R("NAIVE CV v CV, no covariates, simulated noise only MeDIP").rho), ("excess variance,\nadjusted", R("excess MeDIP variance v total flux").rho, R("simulated noise-only MeDIP, adjusted").rho)]
for i, (l, re, si) in enumerate(v):
    b.bar(i - .19, re, .34, color=BLUE, label="real MeDIP" if i == 0 else None); b.bar(i + .19, si, .34, color="#C9C9C9", label="simulated, noise only" if i == 0 else None)
    for dx, y in ((-.19, re), (.19, si)): b.text(i + dx, max(y, 0) + .008, f"{y:.2f}".replace("-0.00", "0.00"), ha="center", fontsize=7)
b.axhline(0, color=INK2, lw=.6); b.set_xticks([0, 1], [l for l, *_ in v]); b.set(ylabel="Spearman ρ with\nexpression variability", ylim=(-.02, .58)); b.legend(loc="upper right", borderaxespad=0); title(b, "b", "Variance against variance")
z = np.load(f"{HERE}/_signed_nulls.npz"); names = [("all genes", "all genes"), ("methylated class", "methylated"), ("unmethylated class", "unmethylated")]
for i, (key, lab) in enumerate(names):
    s = z[key]; vp = c.violinplot(s[1:], [-i], orientation="horizontal", widths=.7, showextrema=False); vp["bodies"][0].set(facecolor="#C9C9C9", alpha=1); c.plot(s[0], -i, "o", color=BLUE, ms=5)
c.set_yticks([0, -1, -2], [l for _, l in names]); c.axvline(0, color=INK2, lw=.6); c.set_xlabel("Signed co-variation (pooled r);\ngrey: 1,944 re-pairings of libraries"); c.tick_params(axis="y", length=0); c.spines["left"].set_visible(False); title(c, "c", "Paired libraries move together")
save(fig, "medip_vs_rna_variance_signed")
