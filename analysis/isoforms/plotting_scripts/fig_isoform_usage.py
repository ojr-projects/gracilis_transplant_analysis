"""Supplementary figure: differential transcript usage. Needs analysis_scripts/build_tables.py."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
from matplotlib.patches import Patch

import style as s

np, pd = s.np, s.pd
RAW, OUT = s.topic_dirs(__file__)
REAL, CONTROL, LIGHT = "#A3246B", "#8C8C8C", "#E1E1E1"      # as in the miRNA network figures
NAMES = {"SvC": "Change vs Static", "OvO": "Origin", "DvD": "Destination", "VMvVV": "VM vs VV", "MVvMM": "MV vs MM"}
SET_NAMES = {"splicing_union": "Splicing genes (union)", "GO:0008380": "RNA splicing, GO:0008380",
             "GO:0006397": "mRNA processing, GO:0006397", "GO:0005681": "Spliceosomal complex, GO:0005681",
             "map03040": "Spliceosome, KEGG map03040"}
W, H = 180, 203     # mm


def raw(name):
    return pd.read_csv(os.path.join(RAW, name), sep="\t")


def spread(v, gap):
    """Deterministic beeswarm offsets (integers): points closer than `gap` go to different offsets."""
    off, placed = np.zeros(len(v)), []
    for i in np.argsort(v, kind="stable"):
        off[i] = next(o for o in (k * sgn for k in range(50) for sgn in (1, -1))
                      if all(abs(v[i] - w) >= gap or p != o for w, p in placed))
        placed.append((v[i], off[i]))
    return off


def column(ax, x, head, values, **kw):
    """Text column beside a panel with one row per value."""
    tr = ax.get_yaxis_transform()
    for i, v in values:
        ax.text(x, i, v, transform=tr, va="center", ha="center", fontsize=7, **kw)
    ax.annotate(head, (x, 1), xycoords="axes fraction", xytext=(0, 2), textcoords="offset points",
                ha="center", va="bottom", fontsize=6.5, color=s.INK2, linespacing=1.05)


def rows(ax, labels, bottom=0.55):
    ax.set_ylim(len(labels) - 1 + bottom, -0.6)
    ax.set_yticks(range(len(labels)), labels)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=s.GRID, lw=0.5)


def calibration(ax, bx):
    t = raw("dtu_calibration.tsv")
    r = pd.read_csv(os.path.join(s.REPO, "13_isoform_usage", "results", "calibration_runs.tsv"), sep="\t")
    y = np.arange(len(t))
    ax.barh(y - 0.17, t["dtu_genes"], 0.3, color=REAL, lw=0)
    ax.barh(y + 0.17, t["mock_max"], 0.3, color=CONTROL, lw=0)
    ax.plot(t["dtu_genes_empirical_null"], y - 0.17, "D", ms=3.6, mfc="white", mec=s.INK, mew=0.7, zorder=5, clip_on=False)
    for i, n in enumerate(t["dtu_genes"]):
        ax.text(max(n, t["dtu_genes_empirical_null"][i]) + 2.2, i - 0.17, n, va="center", fontsize=7, color=REAL, fontweight="bold")
    i = list(t["contrast"]).index("DvD")
    ax.annotate("1 gene with the\nempirical null", (1.6, i + 0.0), xytext=(17, i + 0.62), fontsize=6.5, va="center",
                linespacing=1.05, arrowprops=dict(arrowstyle="-", lw=0.5, color=s.INK2, shrinkB=1, shrinkA=1))
    rows(ax, [NAMES[k] for k in t["contrast"]])
    ax.set(xlim=(0, 58), xlabel="DTU genes (adjusted p < 0.05)")
    column(ax, 1.10, "Mock\nruns", enumerate(t["mocks"]))
    column(ax, 1.36, "Empirical\np", ((i, "1" if p == 1 else f"{p:.2f}") for i, p in enumerate(t["p_empirical"])))
    for i, k in enumerate(t["contrast"]):
        v = 100 * r.loc[(r["contrast"] == k) & (r["mock"] > 0), "frac_p05"].to_numpy()
        assert len(v) == t["mocks"][i]
        bx.plot(v, i + 0.062 * spread(v, 0.17), "o", ms=1.7, color=CONTROL, mew=0, alpha=0.85)
        bx.plot([100 * t["frac_p05_true"][i]] * 2, [i - 0.33, i + 0.33], color=REAL, lw=2, zorder=4)
    rows(bx, [""] * len(t))
    bx.axvline(5, color=s.INK2, lw=0.6, ls=(0, (3, 2)), zorder=0)
    bx.set(xlim=(2, 11), xticks=[2.5, 5, 7.5, 10], xlabel="Transcripts with\nraw p < 0.05 (%)")
    bx.set_xticklabels(["2.5", "5", "7.5", "10"])


def within_origins(ax):
    t = pd.read_csv(os.path.join(OUT, "dtu_genes_destination.tsv"), sep="\t").set_index("gene_id")
    x, y = 100 * t["usage_change_furnas_origin"], 100 * t["usage_change_macela_origin"]
    sp = t["splicing_annotated"] == "yes"
    ax.axhline(0, color=s.RULE, lw=0.6, zorder=0)
    ax.axvline(0, color=s.RULE, lw=0.6, zorder=0)
    ax.plot([-75, 75], [-75, 75], color=s.INK2, lw=0.6, ls=(0, (3, 2)), zorder=0)
    ax.plot(x[~sp], y[~sp], "o", ms=3.6, mfc="#BDBDBD", mec="white", mew=0.4)
    ax.plot(x[sp], y[sp], "o", ms=4.4, mfc=s.INK, mec="white", mew=0.4, zorder=4)
    for g, name, dx, dy, ha in (("AgraG013594", "TRA2B .t1", -14, 11, "left"), ("AgraG001349", "HNRNPAB .t1", -8, 9, "right"),
                                ("AgraG023518", "LUC7L .t1", -8, 12, "right"), ("AgraG022559", "PPIB .t1", -8, 11, "right"),
                                ("AgraG013360", "NNT .t1", 2, -10, "center"), ("AgraG002949", "AgraG002949 .t1", 7, -4, "left")):
        ax.annotate(name, (x[g], y[g]), xytext=(dx, dy), textcoords="offset points", fontsize=6.5, ha=ha, va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.4, color=s.INK2, shrinkA=0, shrinkB=2))
    tick = [-60, -30, 0, 30, 60]
    ax.set(xlim=(-72, 72), ylim=(-72, 72), xticks=tick, yticks=tick,
           xlabel="Furnas-origin worms,\nVV − VM (percentage points)", ylabel="Macela-origin worms,\nMV − MM (percentage points)")
    ax.yaxis.labelpad = 1
    ax.legend(handles=[s.Line2D([], [], marker="o", ls="", ms=4.4, mfc=s.INK, mec="white", label="Splicing gene (6)"),
                       s.Line2D([], [], marker="o", ls="", ms=3.6, mfc="#BDBDBD", mec="white", label="Other (45)")],
              loc="upper left", bbox_to_anchor=(-0.02, 1.03), handletextpad=0.1, labelspacing=0.25, borderaxespad=0)


def hypothesis(ax, bx):
    t = raw("splicing_destination.tsv")
    y = np.array([0, 1.35, 2.35, 3.35, 4.35])
    shade = [1] + [0.55] * 4
    for i, r in t.iterrows():
        ax.barh(y[i] - 0.17, r["observed"], 0.32, color=REAL, alpha=shade[i], lw=0)
        ax.barh(y[i] + 0.17, r["expected"], 0.32, color=CONTROL, alpha=shade[i] if i == 0 else 0.7, lw=0)
        ax.text(r["observed"] + 0.12, y[i] - 0.17, r["observed"], va="center", fontsize=7)
        ax.text(r["expected"] + 0.12, y[i] + 0.19, f"{r['expected']:.1f}", va="center", fontsize=6.5, color=s.INK2)
        bx.plot([r["ci_low"], r["ci_high"]], [y[i]] * 2, color=REAL, lw=1.4, alpha=shade[i])
        bx.plot(r["odds_ratio"], y[i], "o", ms=5 if i == 0 else 4, mfc=REAL if i == 0 else "white", mec=REAL, mew=1)
    for a in (ax, bx):
        a.set_ylim(4.9, -0.6)
        a.axhline(0.68, color=s.RULE, lw=0.6, zorder=0)
        a.tick_params(axis="y", length=0)
        a.grid(axis="x", color=s.GRID, lw=0.5)
    ax.set_yticks(y, [SET_NAMES[g] for g in t["gene_set"]])
    ax.get_yticklabels()[0].set(color=s.INK, fontweight="bold")
    ax.set(xlim=(0, 7), xticks=[0, 2, 4, 6], xlabel="Genes among 38 annotated\nDTU genes")
    bx.set_yticks([])
    bx.set_xscale("log")
    bx.set(xlim=(0.7, 32), xlabel="Odds ratio\n(95% interval)")
    bx.set_xticks([1, 3, 10, 30], ["1", "3", "10", "30"])
    bx.minorticks_off()
    bx.axvline(1, color=s.INK2, lw=0.6, ls=(0, (3, 2)), zorder=0)
    column(bx, 1.17, "p", ((y[i], f"{p:.4f}" if p < 0.001 else f"{p:.3f}") for i, p in enumerate(t["pvalue"])))
    column(bx, 1.45, "Holm p", [(y[0], f"{t['p_holm'][0]:.3f}")] + [(v, "–") for v in y[1:]])


def expression(ax):
    t = raw("overlap_destination.tsv")
    share = 100 * t["differentially_expressed"] / t["n"]
    for i, r in t.iterrows():
        ax.bar(i, share[i], 0.62, color="#6E6E6E", lw=0)
        ax.bar(i, 100 - share[i], 0.62, bottom=share[i], color=LIGHT, lw=0)
        ax.text(i, share[i] / 2, f"{r['differentially_expressed']:,}", ha="center", va="center", fontsize=7, color="white")
        ax.text(i, (100 + share[i]) / 2, f"{r['n'] - r['differentially_expressed']:,}", ha="center", va="center", fontsize=7)
    ax.set_xticks([0, 1], [f"DTU\n({t['n'][0]})", f"Other tested\n({t['n'][1]:,})"])
    ax.tick_params(axis="x", length=0)
    ax.set(xlim=(-0.5, 1.5), ylim=(0, 100), ylabel="Genes (%)")
    ax.yaxis.labelpad = 1


def examples(fig, top):
    t = raw("example_genes_usage.tsv")
    label = {"AgraG013594": "TRA2B", "AgraG001349": "HNRNPAB", "AgraG023518": "LUC7L",
             "AgraG002949": "no annotation", "AgraG022559": "PPIB", "AgraG013360": "NNT"}
    first = None
    for j, (g, name) in enumerate(label.items()):
        ax = s.axes_mm(fig, 16 + 27.6 * j, top, 24, 38)
        first = first or ax
        d = t[(t["gene_id"] == g) & (t["isoform"] == f"{g}.t1")]
        assert len(d) == 12
        for k, group in enumerate(("VV", "MV", "VM", "MM")):         # Furnas soil left, Macela soil right
            v = 100 * d[d["group"] == group].sort_values("replicate")["share"].to_numpy()
            x = 3.7 * k + 1.0 * (k > 1) + np.arange(3)
            colour = s.ORIGIN_COLOUR[group[0]]
            ax.bar(x, 100 - v, 0.86, bottom=v, color=LIGHT, lw=0)
            if group[1] == "V":
                ax.bar(x, v, 0.86, color=colour, lw=0)
            else:
                ax.bar(x, v - 0.8, 0.74, bottom=0.4, facecolor="white", edgecolor=colour, lw=0.9)
            ax.text(x[1], -3, group, ha="center", va="top", fontsize=6.5)
        ax.set(xlim=(-0.7, 14.8), ylim=(0, 100), xticks=[])
        ax.spines["bottom"].set_visible(False)
        ax.set_yticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100"] if j == 0 else [""] * 5)
        for x0, x1, soil in ((-0.45, 6.15, "Furnas"), (7.95, 14.55, "Macela")):
            ax.plot([x0, x1], [-12, -12], color=s.INK2, lw=0.6, clip_on=False)
            ax.text((x0 + x1) / 2, -14, soil, ha="center", va="top", fontsize=6.5, color=s.INK2)
        ax.annotate(name, (0, 1), xycoords="axes fraction", xytext=(0, 11), textcoords="offset points", fontsize=7.5,
                    fontweight="normal" if g == "AgraG002949" else "bold")
        ax.annotate(f"{g}.t1", (0, 1), xycoords="axes fraction", xytext=(0, 3), textcoords="offset points", fontsize=6.5,
                    color=s.INK2)
    first.set_ylabel("Share of the gene's\ntranscripts (%)", labelpad=1)
    return first


if __name__ == "__main__":
    fig = s.plt.figure(figsize=(W * s.MM, H * s.MM))

    a = s.axes_mm(fig, 25, 18, 32, 46)
    a2 = s.axes_mm(fig, 78, 18, 29, 46)
    calibration(a, a2)
    s.panel_letter(a, "a", dx_mm=-23, dy_mm=9)
    a.legend(handles=[Patch(color=REAL, label="True labels"), Patch(color=CONTROL, label="Mock labels (left, maximum; right, each run)"),
                      s.Line2D([], [], marker="D", ls="", ms=3.6, mfc="white", mec=s.INK, mew=0.7, label="True labels, empirical null")],
             loc="lower left", bbox_to_anchor=(-0.05, 1.12), ncol=1, handlelength=1, labelspacing=0.2, borderaxespad=0)

    b = s.axes_mm(fig, 127, 18, 49, 49)
    within_origins(b)
    s.panel_letter(b, "b", dx_mm=-17, dy_mm=9)
    s.panel_note(b, "Usage change, Furnas minus Macela soil")

    c = s.axes_mm(fig, 47, 91, 30, 36)
    c2 = s.axes_mm(fig, 81, 91, 28, 36)
    hypothesis(c, c2)
    s.panel_letter(c, "c", dx_mm=-45, dy_mm=5)
    c.legend(handles=[Patch(color=REAL, label="Observed"), Patch(color=CONTROL, label="Expected")], loc="lower left",
             bbox_to_anchor=(-0.05, 1.01), ncol=2, handlelength=1, columnspacing=1, borderaxespad=0)

    d = s.axes_mm(fig, 142, 91, 34, 36)
    expression(d)
    s.panel_letter(d, "d", dx_mm=-15, dy_mm=5)
    d.legend(handles=[Patch(color="#6E6E6E", label="Differentially expressed"), Patch(color=LIGHT, label="Not significant")],
             loc="lower left", bbox_to_anchor=(-0.05, 1.01), handlelength=1, labelspacing=0.2, borderaxespad=0)

    e = examples(fig, 148)
    fig.legend(handles=[Patch(color=s.ORIGIN_COLOUR["V"], label="Furnas origin"), Patch(color=s.ORIGIN_COLOUR["M"], label="Macela origin"),
                        Patch(color="#6E6E6E", label="Filled, Furnas soil"),
                        Patch(facecolor="white", edgecolor="#6E6E6E", lw=0.9, label="Open, Macela soil"),
                        Patch(color=LIGHT, label="Other isoform (.t2)")],
               loc="lower center", bbox_to_anchor=(0.53, 0.004), ncol=5, handlelength=1, columnspacing=1.6)
    s.panel_letter(e, "e", dx_mm=-14, dy_mm=4)
    s.save(fig, OUT, "Supplementary_isoform_usage")
