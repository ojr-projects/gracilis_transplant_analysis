"""Supplementary figure: does the predicted miRNA-target network carry an expression signal? One compact figure of the
network test, the targets of the differential miRNAs, co-enrichment and the target-number confound. The detailed
versions are fig_network_test.py, fig_differential_mirnas.py and fig_coenrichment.py, whose functions and tables it
uses. Needs analysis_scripts/01_stream_networks.py and 02_coenrichment.py."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from nstyle import *

import fig_coenrichment as co
import fig_network_test as nt

np, pd = s.np, s.pd


def opposite(ax):
    """Pooled share of targets that change in the opposite direction, relative to the control mean."""
    t = raw("mirna_opposite_pooled.tsv").set_index(["contrast", "mirna_direction"])
    rows = [(k, d) for k in ("OvO", "DvD") for d in ("up", "down")]
    for i, k in enumerate(rows):
        r = t.loc[k]
        m = r["control_mean"]
        ax.plot([r["control_lo"] / m, r["control_hi"] / m], [i, i], color=CONTROL_LIGHT, lw=6, solid_capstyle="butt")
        ax.plot(r["fraction"] / m, i, "o", ms=5, color=REAL, mew=0, zorder=4)
        for x, v in ((1.04, f"{100 * r['fraction']:.2f}"), (1.28, f"{100 * m:.2f}"), (1.58, f"{r['p_empirical']:.2f}")):
            ax.text(x, i, v, transform=ax.get_yaxis_transform(), va="center", fontsize=7)
        print(f"opposite {k}: {100 * r['fraction']:.2f}% against {100 * m:.2f}%, ratio {r['fraction'] / m:.3f} "
              f"({r['control_lo'] / m:.2f}-{r['control_hi'] / m:.2f}), p {r['p_empirical']:.2f}")
    for x, v in ((1.04, "real\n%"), (1.28, "control\n%"), (1.58, "p")):
        ax.text(x, -0.72, v, transform=ax.get_yaxis_transform(), va="bottom", fontsize=7, color=s.INK2, linespacing=1)
    ax.axvline(1, color=s.INK2, lw=0.6, ls=(0, (3, 2)))
    ax.set(xlim=(0.45, 1.7), ylim=(3.6, -0.7), xticks=[0.5, 1, 1.5],
           xlabel="Targets that change opposite to\nthe miRNA, relative to control mean")
    ax.set_yticks(range(4), [f"{CONTRAST_NAME[k]}, {d} ({t.loc[(k, d), 'mirnas']})" for k, d in rows])
    ax.tick_params(axis="y", length=0)


def confound(ax):
    """GO sets called on raw overlap against the number of targets; every contrast and direction on one axis."""
    tot = raw("network_target_totals.tsv")
    tot = tot[tot["source"] == "GO"].set_index(["contrast", "mirna_direction", "network"])["targets"].sort_index()
    real = stage(nt.S12, "mirna_target_global.tsv").set_index(["contrast", "source", "mirna_direction"])["sets_beyond_z"]
    ctl = stage(nt.S12, "mirna_target_global_controls.tsv.gz")
    ctl = ctl[ctl["source"] == "GO"].set_index(["contrast", "mirna_direction", "network"])["sets_beyond_z"].sort_index()
    rho = []
    for k, d in nt.rows:
        n, y = tot.loc[(k, d)], ctl.loc[(k, d)]
        c = n.loc[1:]
        assert len(c) == len(y) == 100
        ax.plot((c - c.mean()) / c.std(), y.loc[c.index], "o", ms=1.9, color=CONTROL, mew=0, alpha=0.5)
        z = (n[0] - c.mean()) / c.std()
        ax.plot(z, real.loc[(k, "GO", d)], "D", ms=4.8, color=REAL, mec="white", mew=0.6, zorder=4)
        rho.append(c.corr(y.loc[c.index], method="spearman"))
        print(f"confound {k} {d}: target number z {z:.2f}, sets {real.loc[(k, 'GO', d)]:.0f}, rho {rho[-1]:.3f}")
    ax.set_yscale("symlog", linthresh=10, linscale=0.5)
    ax.set_ylim(-1, 9000)
    ax.set_yticks([0, 10, 100, 1000], ["0", "10", "100", "1,000"])
    ax.set(xlabel="Number of target genes\n(SD from control mean)", ylabel="GO sets with\noverlap z ≥ 2")
    ax.text(0.04, 0.97, f"ρ = {min(rho):.2f} to {max(rho):.2f}", transform=ax.transAxes, va="top", fontsize=7)


if __name__ == "__main__":
    H = 194
    fig = s.plt.figure(figsize=(s.FULL, H * s.MM))
    a = s.axes_mm(fig, 27, 15, 46, 55)
    nt.gate(a)
    b = s.axes_mm(fig, 118, 15, 48, 55)
    nt.thresholded(b)
    c = s.axes_mm(fig, 31, 96, 32, 32)
    opposite(c)
    d = s.axes_mm(fig, 112, 93, 60, 35)
    co.panel(d, "primary", "GO", 5, "GO sets, RNA and target side (primary test)", adjusted=True)
    d.set_ylabel("Sets enriched\non both sides")
    e = s.axes_mm(fig, 27, 148, 56, 33)
    confound(e)
    f = s.axes_mm(fig, 112, 148, 60, 33)
    co.panel(f, "opposite_directions", "GO", 10, "")
    f.set_facecolor("#F3F3F3")
    f.set_ylabel("Sets enriched\non both sides")
    for ax, let, dx, dy in ((a, "a", -25, 4), (b, "b", -34, 4), (c, "c", -29, 5.2), (d, "d", -28, 2.2), (e, "e", -25, 2.2), (f, "f", -28, 2.2)):
        s.panel_letter(ax, let, dx_mm=dx, dy_mm=dy)
    s.panel_note(f, "EXPLORATORY: opposite directions only")
    fig.legend(handles=[s.Rectangle((0, 0), 1, 1, color=REAL, label="Predicted network"),
                        s.Rectangle((0, 0), 1, 1, color=CONTROL, label="Control networks (100)"),
                        s.Rectangle((0, 0), 1, 1, color=CONTROL_LIGHT, label="Central 95% of controls (c)")],
               loc="upper right", bbox_to_anchor=(177 / 180, 1 - 1 / H), ncol=3, handlelength=1, handleheight=1, columnspacing=1.6)
    s.save(fig, OUT, "supp_network_signal")
