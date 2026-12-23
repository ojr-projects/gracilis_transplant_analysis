"""Replacements for Supplementary Figures S5 (Origin) and S6 (Destination): the differential mature-arm miRNAs,
their predicted targets, and how many of those targets change in the opposite direction, against control seeds.
Needs analysis_scripts/01_stream_networks.py."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from nstyle import *

np, pd = s.np, s.pd
DIR = {"up": s.POS, "down": s.NEG}
HIGHER = {"OvO": {"up": "Furnas (V) origin", "down": "Macela (M) origin"},
          "DvD": {"up": "Furnas (V) soil", "down": "Macela (M) soil"}}


def draw(contrast, stem, nmax, row_mm):
    r = raw("mirna_opposite.tsv")
    r = r[r["contrast"] == contrast]
    pool = raw("mirna_opposite_pooled.tsv")
    pool = pool[pool["contrast"] == contrast].set_index("mirna_direction")
    show = pd.concat([r[r["mirna_direction"] == d].nsmallest(nmax, "padj").sort_values("log2FC", ascending=False)
                      for d in ("up", "down")])
    gap = 2.6
    y = np.arange(len(show)) + gap * (show["mirna_direction"] == "down").to_numpy()
    n = y[-1] + 1
    top, h = 13, (n + 1.9) * row_mm
    foot = 46
    fig = s.plt.figure(figsize=(s.FULL, (top + h + foot) * s.MM))
    A = [s.axes_mm(fig, x, top, w, h) for x, w in ((38, 44), (88, 36), (130, 46))]
    a, b, c = A
    for ax in A:
        ax.set_ylim(n - 0.4, -2.3)
        ax.tick_params(axis="y", length=0)
        ax.set_yticks([])
        ax.grid(axis="x", color=s.GRID, lw=0.5)
    col = show["mirna_direction"].map(DIR)
    a.hlines(y, show["log2FC"] - 1.96 * show["lfcSE"], show["log2FC"] + 1.96 * show["lfcSE"], color=col, lw=1.1)
    a.scatter(show["log2FC"], y, s=13, color=col, zorder=3)
    a.axvline(0, color=s.INK2, lw=0.6)
    a.set_yticks(y, show["mirna"].str.replace("Agra-", ""), fontsize=6.5 if row_mm > 3 else 6)
    a.set_xlabel("miRNA log$_2$ fold change\n(95% interval)")
    b.hlines(y, 0, show["targets"], color=REAL, lw=1.1)
    b.scatter(show["targets"], y, s=13, color=REAL, zorder=3)
    b.plot(show["control_mean_targets"], y, "|", color=s.INK2, ms=5, mew=1)
    b.set_xlabel("Predicted target genes")
    b.set_xlim(0, None)
    c.hlines(y, 100 * show["control_lo"], 100 * show["control_hi"], color=CONTROL_LIGHT, lw=3.2)
    c.plot(100 * show["control_mean"], y, "|", color=s.INK2, ms=4.5, mew=1)
    c.scatter(100 * show["fraction"], y, s=13, color=REAL, zorder=3, clip_on=False)
    c.set_xlabel("Targets that change in the\nopposite direction (%)")
    c.set_xlim(0, None)
    for d in ("up", "down"):
        w = np.flatnonzero((show["mirna_direction"] == d).to_numpy())
        tot = int((r["mirna_direction"] == d).sum())
        txt = f"Higher in {HIGHER[contrast][d]}" + (f"\n{len(w)} of {tot} shown" if len(w) < tot else f"\n{tot} miRNAs")
        a.text(-0.80, y[w[0]] - 0.6, txt, transform=a.get_yaxis_transform(), fontsize=7, fontweight="bold", va="bottom", color=s.INK)
    for ax, l, dx in zip(A, "abc", (-35, -3.5, -3.5)):
        s.panel_letter(ax, l, dx_mm=dx, dy_mm=2.5)
    # d: pooled over every significant mature arm; e: distribution of the empirical p
    d = s.axes_mm(fig, 38, top + h + 23, 62, 14)
    for i, k in enumerate(("up", "down")):
        q = pool.loc[k]
        d.plot([100 * q["control_lo"], 100 * q["control_hi"]], [i, i], color=CONTROL_LIGHT, lw=6, solid_capstyle="butt")
        d.plot(100 * q["control_mean"], i, "|", color=s.INK2, ms=7, mew=1)
        d.plot(100 * q["fraction"], i, "o", color=REAL, ms=5)
        d.text(1.02, i, f"p = {q['p_empirical']:.2f}", transform=d.get_yaxis_transform(), va="center", fontsize=7)
    d.set_yticks([0, 1], [f"All {pool.loc[k, 'mirnas']} higher in\n{HIGHER[contrast][k].split()[0]}" for k in ("up", "down")])
    d.tick_params(axis="y", length=0)
    d.set_ylim(1.6, -0.6)
    lo, hi = 100 * min(pool["control_lo"].min(), pool["fraction"].min()), 100 * max(pool["control_hi"].max(), pool["fraction"].max())
    d.set_xlim(lo - 0.15 * (hi - lo), hi + 0.15 * (hi - lo))
    d.set_xlabel("Target pairs that change in the opposite direction (%)")
    s.panel_letter(d, "d", dx_mm=-35, dy_mm=3)
    e = s.axes_mm(fig, 134, top + h + 23, 42, 14)
    e.hist(r["p_empirical"], np.linspace(0, 1, 11), color=REAL, edgecolor="white", lw=0.6)
    e.axhline(len(r) / 10, color=s.INK2, lw=0.8, ls=(0, (3, 2)))
    e.set(xlim=(0, 1), xlabel="Empirical p, one per miRNA", ylabel="miRNAs")
    s.panel_letter(e, "e", dx_mm=-11, dy_mm=3)
    fig.legend(handles=[s.Line2D([], [], marker="o", ls="", color=REAL, ms=4, label="Predicted targets"),
                        s.Line2D([], [], marker="|", ls="", color=s.INK2, ms=6, label="Mean of the control seeds"),
                        s.Line2D([], [], color=CONTROL_LIGHT, lw=4, label="Central 95% of the control seeds")],
               loc="upper right", bbox_to_anchor=(177 / 180, 1 - 1.5 / (top + h + foot)), ncol=3, columnspacing=1.4, handlelength=1.4)
    s.save(fig, OUT, stem)
    print(f"{contrast}: {len(r)} mature arms ({(r['mirna_direction'] == 'up').sum()} up); p < 0.05: {(r['p_empirical'] < .05).sum()}, "
          f"smallest BH {r['p_bh'].min():.3f}; targets {r['targets'].min()}-{r['targets'].max()}, median {r['targets'].median():.0f}")
    print(pool[["mirnas", "fraction", "control_mean", "control_lo", "control_hi", "z", "p_empirical", "all_genes_fraction"]].round(4).to_string())
    print(r.nsmallest(5, "p_empirical")[["mirna", "targets_tested", "targets_opposite", "fraction", "control_mean", "p_empirical", "p_bh"]].round(4).to_string(index=False))


draw("OvO", "supp_S5_origin_mirnas", 40, 4.0)
draw("DvD", "supp_S6_destination_mirnas", 20, 3.5)
raw("mirna_opposite.tsv").to_csv(os.path.join(OUT, "differential_mirna_targets.tsv"), sep="\t", index=False, na_rep="NA")
