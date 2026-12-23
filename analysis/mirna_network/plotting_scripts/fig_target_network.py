"""Supplementary figure: target network building, real against composition-matched control seeds; and its
degree panel alone (fig3c_network_degree). Needs analysis_scripts/01_stream_networks.py."""
from matplotlib.lines import Line2D

import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from nstyle import *

np, pd = s.np, s.pd
S06 = "06_miRNA_targets_network"
cls = stage(S06, "mirna_classes.tsv", index_col="mirna")
null = stage(S06, "null_shuffled_seed_counts.tsv", index_col="mirna")
work = null.loc[cls.index[cls["working"] == 1]]


def pair_legend(ax, control="Control seeds", **kw):
    return ax.legend(handles=[s.Rectangle((0, 0), 1, 1, color=REAL, label="Real seeds"),
                              s.Rectangle((0, 0), 1, 1, color=CONTROL, label=control)],
                     handlelength=1, handleheight=1, **kw)


def site_types(ax):
    y, print_ = [], []
    for i, k in enumerate(("8mer", "7mer_m8", "7mer_A1")):
        r, c = work[f"real_{k}"].sum() / 1e6, work[f"null_mean_{k}"].sum() / 1e6
        ax.bar(i - 0.2, r, 0.36, color=REAL)
        ax.bar(i + 0.2, c, 0.36, color=CONTROL)
        ax.text(i, max(r, c) + 0.025, f"×{r / c:.2f}", ha="center", fontsize=7)
        print(f"sites {k}: real {r * 1e6:,.0f}, control {c * 1e6:,.0f}, ratio {r / c:.3f}")
    ax.set_xticks(range(3), ["8mer", "7mer-m8", "7mer-A1"])
    ax.set(ylabel="Sites in 3′ UTRs (millions)", ylim=(0, 1.35))
    pair_legend(ax, loc="upper left")


def edge_counts(ax):
    c = stage(S06, "control_network_edge_counts.tsv")["edges"] / 1e3
    real = work["real_targets_8mer"].sum() / 1e3
    ax.hist(c, np.arange(275, 350, 2.5), color=CONTROL, edgecolor="white", lw=0.4)
    ax.plot([real, real], [0, 11], color=REAL, lw=1.6)
    ax.text(real, 11.6, f"real\n{real:.0f}k", ha="center", va="bottom", fontsize=7)
    ax.text(277, 18.6, f"100 control networks\nmean {c.mean():.0f}k", ha="left", va="bottom", fontsize=7)
    ax.set(xlabel="miRNA–gene pairs (thousands)", ylabel="Control networks", xlim=(270, 355), ylim=(0, 24))
    print(f"edges real {real * 1e3:,.0f}, controls {c.min():.0f}-{c.max():.0f}k, ratio {real / c.mean():.3f}")


def per_mirna_ratio(ax):
    ctl = stage(S06, "null_shuffled_seed_controls.tsv.gz", usecols=["mirna", "targets_8mer"])
    ctl = ctl[ctl["mirna"].isin(work.index)]
    g = ctl.groupby("mirna")["targets_8mer"]
    n, tot = g.transform("size"), g.transform("sum")
    cr = np.log2(ctl["targets_8mer"] / ((tot - ctl["targets_8mer"]) / (n - 1)))      # each control against the others
    rr = np.log2(work["real_targets_8mer"] / work["null_mean_targets_8mer"])
    edges = np.arange(-3, 3.01, 0.25)
    assert np.isfinite(cr).all() and rr.between(-3, 3).all()
    h = 100 * np.histogram(rr, edges)[0] / len(rr)
    hc = 100 * np.histogram(cr.clip(-2.99, 2.99), edges, weights=1 / n)[0] / len(rr)
    ax.stairs(hc, edges, fill=True, color=CONTROL_LIGHT)
    ax.stairs(h, edges, color=REAL, lw=1.3)
    ax.plot([0, 0], [0, 21], color=s.INK2, lw=0.6, ls=(0, (3, 2)))
    ax.set_xticks([-2, -1, 0, 1, 2], ["¼", "½", "1", "2", "4"])
    ax.set(xlabel="Targets, real / mean control (log scale)", ylabel="Mature arms (%)", xlim=(-3, 3), ylim=(0, 28))
    ax.legend(handles=[Line2D([], [], color=REAL, lw=1.3, label="Real seeds"),
                       s.Rectangle((0, 0), 1, 1, color=CONTROL_LIGHT, label="Control seeds")], loc="upper left", handlelength=1.1,
              borderaxespad=0)
    order = cr.sort_values().index
    cw = (1 / n)[order].cumsum()
    cmed = cr[order][cw >= cw.iloc[-1] / 2].iloc[0]
    print(f"per-miRNA ratio: median {2 ** rr.median():.2f} (controls {2 ** cmed:.2f}); above 1: {100 * (rr > 0).mean():.0f}% "
          f"(controls {100 * np.average(cr > 0, weights=1 / n):.0f}%); p < 0.05: {(work['p_targets_8mer'] < .05).sum()} of {len(work)}")


def by_class(ax):
    t = stage(S06, "network_enrichment_by_class.tsv")
    order = [("mature", "conserved", "expressed"), ("mature", "conserved", "low"), ("mature", "novel", "expressed"),
             ("mature", "novel", "low"), ("star", "conserved", "expressed"), ("star", "conserved", "low"),
             ("star", "novel", "expressed"), ("star", "novel", "low"), ("mature", "all", "all"), ("star", "all", "all")]
    t = t.set_index(["arm_type", "conservation", "expression"])
    ylab, ypos = [], []
    for i, k in enumerate(order):
        r = t.loc[k]
        y = i + 0.5 * (i > 3) + 0.5 * (i > 7)
        ax.plot([r["ratio_lo95"], r["ratio_hi95"]], [y, y], color=REAL, lw=1.4)
        ax.plot(r["ratio"], y, "D" if k[1] == "all" else "o", ms=4.5, color=REAL if k[0] == "mature" else "white",
                mec=REAL, mew=1)
        what = f"All {k[0]} arms" if k[1] == "all" else f"{k[0].capitalize()}, {k[1]}, CPM {'≥' if k[2] == 'expressed' else '<'} 10"
        ylab.append(f"{what} ({r['n_mirnas']})")
        ypos.append(y)
        ax.text(1.50, y, f"{100 * r['edge_share']:.0f}%", va="center", ha="right", fontsize=7)
    ax.text(1.50, -0.85, "share of 8mer pairs", ha="right", va="center", fontsize=6.5, color=s.INK2)
    ax.axvline(1, color=s.INK2, lw=0.6, ls=(0, (3, 2)), zorder=0)
    ax.set_yticks(ypos, ylab)
    ax.tick_params(axis="y", length=0)
    ax.set(ylim=(10.6, -1.3), xlim=(0.84, 1.5), xlabel="8mer targets, real / control")


def node_bins():
    lo = [1, 2, 3, 4, 6, 8, 12, 16, 23, 32, 45, 64, 91, 128, 181, 256, 362, 512, 724, 1024, 1448, 2048, 2896, 4096, 5793, 8192]
    return np.array(lo) - 0.5


def degree(ax, small=False):
    """Edges per node: both node types on one axis. Height = share of nodes per doubling of the edge number."""
    h = raw("degree_histograms.tsv")
    b = node_bins()
    w = np.diff(np.log2(b))
    for node, name, (x, y) in (("gene", "Genes", (7, 35)), ("mirna", "miRNAs", (450, 39))):
        t = h[(h["node"] == node) & (h["edges"] > 0)]
        out = []
        for col, kw in (("control_mean_nodes", dict(fill=True, color=CONTROL_LIGHT)), ("real_nodes", dict(color=REAL, lw=1.3))):
            v = np.histogram(t["edges"], b, weights=t[col])[0]
            assert abs(v.sum() - t[col].sum()) < 1e-3 * t[col].sum()
            v = 100 * v / v.sum() / w
            keep = np.flatnonzero(v > 0)
            a, z = keep[0], keep[-1] + 1
            ax.stairs(v[a:z], b[a:z + 1], **kw)
            c = t.sort_values("edges")
            out.append(int(c["edges"][c[col].cumsum() >= c[col].sum() / 2].iloc[0]))
        ax.text(x, y, f"{name}\nmedian {out[1]} (control {out[0]})", ha="center", va="bottom", fontsize=7)
        print(f"{node}: median control, real {out}, nodes real {t['real_nodes'].sum():.0f} control {t['control_mean_nodes'].sum():.0f}")
    ax.set_xscale("log")
    ax.set_xticks([1, 10, 100, 1000], ["1", "10", "100", "1,000"])
    ax.set(xlim=(0.5, 8200), ylim=(0, 64), xlabel="Edges per node", ylabel="Nodes per doubling\nof edge number (%)")
    ax.legend(handles=[Line2D([], [], color=REAL, lw=1.3, label="Predicted network"),
                       s.Rectangle((0, 0), 1, 1, color=CONTROL_LIGHT, label="Control networks (mean)")], loc="upper left",
              handlelength=1.1, borderaxespad=0)


def utr_length(ax):
    g = raw("gene_degree.tsv.gz")
    edges = np.array([0, 100, 200, 400, 499.5, 500.5, 800, 1600, 3200, 6400, 1e9])
    b = np.digitize(g["utr3_length"], edges) - 1
    print(f"3'UTR < 100 nt, not drawn: {(b == 0).sum()} genes, mean edges {g['edges'][b == 0].mean():.2f}")
    g, b = g[b > 0], b[b > 0]
    x = g.groupby(b)["utr3_length"].median()
    m = g.groupby(b)[["edges", "control_mean_edges"]].mean()
    q = g.groupby(b)["edges"].quantile([0.25, 0.75]).unstack()
    ax.fill_between(x, q[0.25], q[0.75], color=REAL, alpha=0.15, lw=0)
    ax.plot(x, m["control_mean_edges"], "-o", color=CONTROL, ms=3.5, lw=s.LW, label="Control networks (mean)")
    ax.plot(x, m["edges"], "-o", color=REAL, ms=3.5, lw=s.LW, label="Predicted network")
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1, linscale=0.3)
    ax.set_yticks([0, 1, 10, 100], ["0", "1", "10", "100"])
    ax.set_xticks([200, 500, 1000, 2000, 5000], ["0.2", "0.5", "1", "2", "5"])
    ax.set(xlim=(120, 10000), ylim=(0, 130), xlabel="3′ UTR length (kb)", ylabel="Edges per gene (mean)")
    ax.legend(*(x[::-1] for x in ax.get_legend_handles_labels()), loc="upper left", handlelength=1.6, borderaxespad=0.2)
    from scipy.stats import spearmanr
    print("bins n:", pd.Series(b).value_counts().sort_index().tolist(), "length", x.round().tolist())
    print("mean edges", m.round(2).to_numpy().tolist())
    print(f"Spearman edges vs length {spearmanr(g['edges'], g['utr3_length']).statistic:.3f}; edges vs control mean "
          f"{spearmanr(g['edges'], g['control_mean_edges']).statistic:.3f}")


if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, 172 * s.MM))
    P = [s.axes_mm(fig, *q) for q in ((14, 8, 42, 40), (74, 8, 42, 40), (134, 8, 42, 40),
                                      (50, 65, 126, 44), (18, 126, 68, 36), (108, 126, 68, 36))]
    for ax, f, let, dx in zip(P, (site_types, edge_counts, per_mirna_ratio, by_class, degree, utr_length), "abcdef",
                              (-12, -12, -12, -48, -16, -14)):
        f(ax)
        s.panel_letter(ax, let, dx_mm=dx, dy_mm=3)
    s.save(fig, OUT, "supp_target_network")

    fig = s.plt.figure(figsize=(s.SINGLE, 58 * s.MM))
    degree(s.axes_mm(fig, 17, 5, 68, 41))
    s.save(fig, OUT, "fig3c_network_degree")
