"""Detailed co-enrichment figure: gene sets enriched both among RNA-seq differential genes and among
predicted targets of differential miRNAs, against the control networks. Exploratory. Needs 02_coenrichment.py.
panel() is also used by fig_network_signal.py."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from nstyle import *

np, pd = s.np, s.pd
CON = ("OvO", "DvD", "VMvVV", "MVvMM")
t = raw("coenrichment.tsv").set_index(["definition", "contrast", "source"])
c = raw("coenrichment_controls.tsv").set_index(["definition", "source"]).sort_index()


def panel(ax, definition, src, step, note, adjusted=False):
    for i, k in enumerate(CON):
        q = c.loc[(definition, src)]
        v = q.loc[q["contrast"] == k, "co_enriched"].to_numpy()
        assert len(v) == 100
        val, n = np.unique(v, return_counts=True)
        for a, b in zip(val, n):                      # one row of dots per integer count
            w = min(0.62, 0.045 * (b - 1))
            ax.plot(i + 0.08 + np.linspace(-w / 2, w / 2, b), np.full(b, a), "o", ms=1.9, color=CONTROL, mew=0)
        r = t.loc[(definition, k, src)]
        ax.plot(i - 0.36, r["co_enriched"], ">", ms=5.5, color=REAL, mew=0, zorder=4)
        p = r["p_adjusted"] if adjusted else r["p_empirical"]
        ax.text(i, 1.0, f"{p:.2f}", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=7)
    top = max(c.loc[(definition, src), "co_enriched"].max(), t.loc[(definition, slice(None), src), "co_enriched"].max())
    ax.set(xlim=(-0.6, 3.6), ylim=(-0.04 * max(top, 3), 1.22 * max(top, 3)), yticks=np.arange(0, top + 1, step))
    ax.set_xticks(range(4), ["Origin", "Destin.", "VM/VV", "MV/MM"], fontsize=6.5)
    ax.tick_params(axis="x", length=0)
    ax.text(-0.02, 1.0, "$p_{adj}$" if adjusted else "p", transform=ax.transAxes, ha="right", va="top", fontsize=7, color=s.INK2)
    s.panel_note(ax, note)


if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, 122 * s.MM))
    W, H = 46, 38
    X = (15, 73, 131)
    for x, src, step, let, name in zip(X, ("GO", "KEGG", "Pfam"), (5, 2, 1), "abc", ("GO (primary)", "KEGG", "Pfam")):
        ax = s.axes_mm(fig, x, 17, W, H)
        panel(ax, "primary", src, step, name, adjusted=True)
        s.panel_letter(ax, let, dx_mm=-12)
        if let == "a":
            ax.set_ylabel("Sets enriched on both sides")
    for x, d, step, let, name in zip(X, ("target_side_bh", "rna_side_camera", "opposite_directions"), (5, 20, 10), "def",
                                     ("GO, target side at BH < 0.05", "GO, RNA side from CAMERA", "GO, opposite directions only")):
        ax = s.axes_mm(fig, x, 73, W, H)
        panel(ax, d, "GO", step, name)
        s.panel_letter(ax, let, dx_mm=-12)
        if let == "d":
            ax.set_ylabel("Sets enriched on both sides")
    fig.legend(handles=[s.Line2D([], [], marker=">", ls="", ms=5.5, color=REAL, mew=0, label="Predicted network"),
                        s.Line2D([], [], marker="o", ls="", ms=3, color=CONTROL, label="Control networks (100)")],
               loc="upper right", bbox_to_anchor=(177 / 180, 1 - 2 / 122), ncol=2, handlelength=1.4)
    s.save(fig, OUT, "supp_coenrichment")
    t.reset_index().to_csv(os.path.join(OUT, "coenrichment.tsv"), sep="\t", index=False, na_rep="NA")
