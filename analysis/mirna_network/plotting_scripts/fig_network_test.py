"""Supplementary figure: the network signal test (stage 12, null in every contrast) and why the miRNA-target
enrichment tables are not interpreted. Needs analysis_scripts/01_stream_networks.py.
gate() and thresholded() are also used by fig_network_signal.py."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from nstyle import *

np, pd = s.np, s.pd
S12 = "12_functional_enrichment"
rows = [(k, d) for k in CONTRASTS[1:] for d in ("up", "down")]


def strip(ax, y, controls, real, gap):
    off = spread(controls, gap)
    ax.plot(controls, y + 0.075 * off, "o", ms=2.2, color=CONTROL, mew=0, alpha=0.8)
    ax.plot([real, real], [y - 0.36, y + 0.36], color=REAL, lw=2, zorder=4)


def style_rows(ax, labels, p, right, xlim, xlabel):
    ax.set(xlim=xlim, ylim=(len(labels) - 0.45, -0.75), xlabel=xlabel)
    ax.set_yticks(range(len(labels)), labels)
    ax.tick_params(axis="y", length=0)
    ax.axvline(0, color=s.INK2, lw=0.6, ls=(0, (3, 2)), zorder=0)
    for i, v in enumerate(p):
        ax.text(1.02, i, v, transform=ax.get_yaxis_transform(), va="center", fontsize=7)
    ax.text(1.02, -0.72, right, transform=ax.get_yaxis_transform(), va="bottom", fontsize=7, color=s.INK2)


def gate(ax):
    """Pre-registered test, one row per contrast."""
    t = stage(S12, "network_test.tsv", index_col="contrast")
    c = stage(S12, "network_test_controls.tsv")
    for i, k in enumerate(CONTRASTS):
        v = c.loc[c["contrast"] == k, "statistic"].to_numpy()
        assert len(v) == 100
        strip(ax, i, v, t.loc[k, "statistic"], 0.0011)
    style_rows(ax, [CONTRAST_NAME[k] for k in CONTRASTS], [f"{t.loc[k, 'p_empirical']:.2f}" for k in CONTRASTS], "p",
               (-0.042, 0.042), "Spearman correlation, miRNA\npressure and target expression change")
    ax.annotate("", (-0.040, -0.6), (-0.027, -0.6), arrowprops=dict(arrowstyle="->", lw=0.7, color=s.INK2))
    ax.text(-0.0255, -0.6, "expected", fontsize=6.5, color=s.INK2, va="center")


def thresholded(ax):
    """Secondary test, one row per contrast and miRNA direction."""
    t2 = stage(S12, "network_test_thresholded.tsv").set_index(["contrast", "mirna_direction"])
    c2 = stage(S12, "network_test_thresholded_controls.tsv")
    for i, (k, d) in enumerate(rows):
        v = c2.loc[(c2["contrast"] == k) & (c2["mirna_direction"] == d), "statistic"].to_numpy()
        strip(ax, i, v, t2.loc[(k, d), "statistic"], 0.0042)
    style_rows(ax, [f"{CONTRAST_NAME[k]}, {d} ({t2.loc[(k, d), 'mirnas']}) {'←' if d == 'up' else '→'}" for k, d in rows],
               [f"{t2.loc[r, 'p_empirical']:.2f}" for r in rows], "p", (-0.215, 0.06),
               "Mean RNA Wald statistic,\ntargets minus non-targets")


if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, 176 * s.MM))

    ax = s.axes_mm(fig, 27, 10, 46, 62)
    gate(ax)
    s.panel_letter(ax, "a", dx_mm=-25, dy_mm=4)

    ax = s.axes_mm(fig, 118, 10, 48, 62)
    thresholded(ax)
    s.panel_letter(ax, "b", dx_mm=-34, dy_mm=4)
    ax.legend(handles=[s.Line2D([], [], color=REAL, lw=2, label="Predicted network"),
                       s.Line2D([], [], marker="o", ls="", ms=3, color=CONTROL, label="Control networks (100)")],
              loc="lower right", bbox_to_anchor=(1.18, 1.03), ncol=2, handlelength=1, columnspacing=1.2)

    # c: confound, GO blocks
    tot = raw("network_target_totals.tsv")
    glob = stage(S12, "mirna_target_global.tsv").set_index(["contrast", "source", "mirna_direction"])
    gc = stage(S12, "mirna_target_global_controls.tsv.gz")
    print("GO sets with z >= 2 against number of targets, over the control networks")
    for j, (k, d) in enumerate(rows):
        q = tot[(tot["contrast"] == k) & (tot["source"] == "GO") & (tot["mirna_direction"] == d)].set_index("network")["targets"]
        y = gc[(gc["contrast"] == k) & (gc["source"] == "GO") & (gc["mirna_direction"] == d)].set_index("network")["sets_beyond_z"]
        r = glob.loc[(k, "GO", d)]
        ax = s.axes_mm(fig, 16 + 41.5 * (j // 2), 100 + 34 * (j % 2), 35, 24)
        x = q.loc[1:] / 1e3
        ax.plot(x, y.loc[x.index], "o", ms=2.4, color=CONTROL, mew=0, alpha=0.8)
        ax.plot(q[0] / 1e3, r["sets_beyond_z"], "D", ms=5, color=REAL, mec="white", mew=0.6, zorder=4)
        ax.set_yscale("symlog", linthresh=10, linscale=0.5)
        ax.set_ylim(-1, 9000)
        ax.set_yticks([0, 10, 100, 1000], ["0", "10", "100", "1,000"] if j < 2 else [""] * 4)
        ax.margins(x=0.08)
        s.panel_note(ax, f"{CONTRAST_NAME[k]}, {d}")
        rho = s.pd.Series(x).corr(y.loc[x.index], method="spearman")
        ax.text(0.04, 0.95, f"ρ = {rho:.2f}", transform=ax.transAxes, va="top", fontsize=7)
        print(f"  {k} {d}: rho {rho:.3f}; real targets {q[0]}, controls {q.loc[1:].mean():.0f} (max {q.loc[1:].max()}); "
              f"sets {r['sets_beyond_z']:.0f}, BH {r['sets_bh_lt_0_05']:.0f}")
        if j == 0:
            s.panel_letter(ax, "c", dy_mm=6)
    fig.text((16 + 41.5 * 2 - 3) / 180, 1 - 169.5 / 176, "Genes targeted by the contrast's up or down miRNAs (thousands, GO background)",
             ha="center", va="center", fontsize=7.5)
    fig.text(3.5 / 180, 1 - 129 / 176, "GO sets with overlap z ≥ 2", rotation=90, ha="center", va="center", fontsize=7.5)
    s.save(fig, OUT, "supp_network_test")
