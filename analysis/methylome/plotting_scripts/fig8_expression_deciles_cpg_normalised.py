"""Figure 8: does the expression-decile pattern survive once CpG content is accounted for?

fig8_expression_deciles_cpg_normalised   a, log2 MeDIP / Input per gene (as figure 4a); b, the
                                         same minus log2 of the cell's CpG density relative to
                                         the template-wide density (signal per CpG)
fig8_expression_deciles_cpg_stratified   log2 MeDIP / Input against decile, within tertiles of
                                         local CpG density, per feature

The stratified view splits gene-bins by CpG density in the 201 bp window around each base,
averaged over the bin. The bins themselves are too short (about 7-10 bp in CDS): half or more
hold no CpG, so tertiles of in-bin density do not exist, and reads extended to 200 bp do not
resolve them. Cut points are per feature, pooled over the ten deciles.
Prints the descriptive tables.
"""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis_scripts"))
import numpy as np
import pandas as pd

import cpg_deciles as c
import style as s

RAW, OUT = s.topic_dirs(__file__)

TERTILES = (("Low", "#9CCB8F"), ("Middle", "#4C9A52"), ("High", "#134A24"))
MIN_GENES = 25                      # distinct genes with Input coverage in a stratified cell


def table(title, a, fmt=2):
    print(title)
    print(pd.DataFrame(a, index=list(s.DECILES), columns=s.KEYS).round(fmt).to_string())


def per_feature(a):
    return np.asarray(a).reshape(-1, len(s.KEYS), s.NB).mean(axis=2)


def normalised(d):
    """Decile x 180: raw log2 over Input, and per CpG."""
    raw, dens = [], []
    for i in s.DECILES:
        m = c.rows_of(d, i)
        raw.append(c.log2_ratio(d, *c.cell_means(d, i)))
        dens.append(np.nansum(np.where(m, d["n_cpg"], np.nan), 0)
                    / np.nansum(np.where(m, d["length"], np.nan), 0))
    template = np.nansum(d["n_cpg"]) / np.nansum(d["length"])
    raw, dens = np.array(raw), np.array(dens)
    print(f"template-wide CpG density {100 * template:.3f} per 100 bp")
    table("log2 over Input, feature means", per_feature(raw))
    table("log2 over Input per CpG, feature means", per_feature(raw - np.log2(dens / template)))
    return raw, raw - np.log2(dens / template)


def stratified(d):
    rows = []
    for j, key in enumerate(s.KEYS):
        k = slice(j * s.NB, (j + 1) * s.NB)
        w, ip, inp = d["window"][:, k], d["ip"][:, k], d["input"][:, k]
        dec = d["decile"][:, j]
        used = dec > 0
        cut = np.quantile(w[used], [1 / 3, 2 / 3])
        tert = np.digitize(w, cut)                      # 0 low, 1 middle, 2 high
        for t in range(3):
            for i in s.DECILES:
                m = (tert == t) & (dec == i)[:, None]
                cov = m & (inp > 0)
                rows.append(dict(feature=key, tertile=t, decile=i, genebins=m.sum(),
                                 genes=m.any(1).sum(), input_genebins=cov.sum(),
                                 input_genes=cov.any(1).sum(), density=100 * w[m].mean(),
                                 cut_low=100 * cut[0], cut_high=100 * cut[1],
                                 log2=c.log2_ratio(d, ip[m].mean(), inp[m].mean())))
    r = pd.DataFrame(rows)
    r["thin"] = (r["input_genebins"] < d["min_support"]) | (r["input_genes"] < MIN_GENES)
    return r


def describe(d, r):
    mean = lambda f: [[f(d["decile"][:, j] == i, slice(j * s.NB, (j + 1) * s.NB))
                       for j in range(len(s.KEYS))] for i in s.DECILES]
    dens = lambda m, k: 100 * d["n_cpg"][m, k].sum() / d["length"][m, k].sum()
    table("CpG per 100 bp, ratio of sums", mean(dens))
    table("CpG o/e, ratio of sums per bin, mean of bins", mean(
        lambda m, k: np.mean(d["n_cpg"][m, k].sum(0) * d["length"][m, k].sum(0)
                             / (d["n_c"][m, k].sum(0) * d["n_g"][m, k].sum(0)))))
    lr = c.log2_ratio(d, d["ip"], d["input"])
    rho = {}
    for j, key in enumerate(s.KEYS):
        k = slice(j * s.NB, (j + 1) * s.NB)
        ok = ~np.isnan(lr[:, k])
        y = pd.Series(lr[:, k][ok])
        rho[key] = [pd.Series(x[:, k][ok]).corr(y, method="spearman")
                    for x in (d["n_cpg"] / d["length"], d["window"])]
    print("Spearman, gene-bins, CpG density with log2 over Input")
    print(pd.DataFrame(rho, index=["in-bin", "201 bp window"]).round(2).to_string())
    print("stratified: cells", len(r), "thin", int(r["thin"].sum()))
    print(r[["genebins", "genes", "input_genebins", "input_genes"]].agg(["min", "median", "max"]).to_string())
    for v in ("log2", "density"):
        print(v, "by feature and tertile (rows), decile (columns)")
        print(r.pivot(index=["feature", "tertile"], columns="decile", values=v)
              .reindex(s.KEYS, level=0).round(2).to_string())
    print(r.drop_duplicates("feature")[["feature", "cut_low", "cut_high"]].round(2).to_string(index=False))


def draw_profile(ax, y, ylabel, names):
    ax.axhline(0, color=s.INK2, lw=0.6, zorder=1)
    for i in s.DECILES:
        s.template_line(ax, y[i - 1], color=s.DECILE_COLOUR[i], lw=s.LW)
    ax.set_ylim(-3, 1.75)
    ax.set_yticks([-3, -2, -1, 0, 1])
    if y.min() < -3 or y.max() > 1.75:
        raise SystemExit(f"profile {y.min():.2f} to {y.max():.2f} leaves the axis")
    ax.set_ylabel(ylabel)
    s.template_axis(ax, names)


if __name__ == "__main__":
    d = c.load()
    raw, norm = normalised(d)
    r = stratified(d)
    describe(d, r)
    print("profile ranges", raw.min().round(2), raw.max().round(2), norm.min().round(2), norm.max().round(2))

    fig = s.plt.figure(figsize=(s.FULL, 131 * s.MM))
    a, b = (s.axes_mm(fig, 15, top, 138, 52) for top in (7, 69))
    draw_profile(a, raw, "MeDIP / Input\n(log$_2$ depth ratio)", False)
    draw_profile(b, norm, "MeDIP / Input per CpG\n(log$_2$, relative)", True)
    s.panel_note(a, "Not normalised for CpG content")
    s.panel_note(b, "Divided by CpG density relative to the whole template")
    s.panel_letter(a, "a")
    s.panel_letter(b, "b")
    s.decile_key(s.axes_mm(fig, 158, 14, 4, 40))
    s.save(fig, OUT, "fig8_expression_deciles_cpg_normalised")

    fig = s.plt.figure(figsize=(s.FULL, 134.5 * s.MM))
    for j, (key, label) in enumerate(s.FEATURES):
        ax = s.axes_mm(fig, 15 + 56 * (j % 3), 14.5 + 38 * (j // 3), 49, 31)
        ax.axhline(0, color=s.INK2, lw=0.6, zorder=1)
        for t, (_, colour) in enumerate(TERTILES):
            u = r[(r["feature"] == key) & (r["tertile"] == t)]
            ax.plot(u["decile"], u["log2"].where(~u["thin"]), color=colour, lw=s.LW,
                    marker="o", ms=2.6, mew=0)
        lo, hi = r["log2"].min(), r["log2"].max()
        ax.set_ylim(-2, 1.75)
        if lo < -2 or hi > 1.7:
            raise SystemExit(f"stratified values {lo:.2f} to {hi:.2f} leave the axis")
        ax.set_yticks([-2, -1, 0, 1])
        ax.set_xlim(0.6, 10.4)
        ax.set_xticks(range(1, 11), [str(i) for i in s.DECILES] if j > 5 else [])
        ax.grid(axis="y", color=s.GRID, lw=0.5)
        if j % 3:
            ax.set_yticklabels([])
        s.panel_note(ax, label)
        if j == 3:
            ax.set_ylabel("MeDIP / Input (log$_2$ depth ratio)")
        if j == 7:
            ax.set_xlabel("Expression decile (1 lowest, 10 highest)")
    fig.legend(handles=[s.Line2D([], [], color=col, lw=s.LW, marker="o", ms=2.6, mew=0, label=n)
                        for n, col in TERTILES], ncol=3, loc="upper left",
               bbox_to_anchor=(15 / 180, 1 - 2 / 134.5), borderaxespad=0, borderpad=0,
               title="Local CpG density, tertile within feature", title_fontsize=7,
               alignment="left", handlelength=2.6, columnspacing=2)
    s.save(fig, OUT, "fig8_expression_deciles_cpg_stratified")
