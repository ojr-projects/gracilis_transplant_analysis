"""Supplementary: the Rh gene family."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Polygon

from panels import *

CMAP = LinearSegmentedColormap.from_list("lfc", ["#6E4F08", s.NEG, "#EAD9AE", "#FFFFFF", "#A9D8D0", s.POS, "#0B4F45"])
COLS = [("DvD", "Destination"), ("MVvMM", "M→V vs\nM→M"), ("VMvVV", "V→M vs\nV→V"), ("OvO", "Origin"), ("SvC", "Change vs\nStatic")]
GENES = ["AgraG013891", "AgraG013892", "AgraG018006", "AgraG007575", "AgraG013604", "AgraG028749", "AgraG007574", "AgraG028748"]
A, B = "JBTVQG010000245.1", "JBTVQG010000752.1"
GENE_C = {"AgraG007575": "#7A5195", "AgraG013604": "#C2539A", "AgraG028749": "#C2539A"}
H = 186


def heat(ax, r):
    norm = Normalize(-4, 4)
    for i, g in enumerate(GENES):
        for j, (c, _) in enumerate(COLS):
            v, p, pa = r.loc[g, f"lfc_{c}"], r.loc[g, f"p_{c}"], r.loc[g, f"padj_{c}"]
            low = not np.isfinite(pa)
            ax.add_patch(s.Rectangle((j, i), 1, 1, facecolor="#EFEFEF" if low else CMAP(norm(v)), edgecolor="white", lw=1))
            t = "–" if low else signed(v, 1) + ("*" if pa < 0.05 else "")
            ax.text(j + 0.5, i + 0.5, t, ha="center", va="center", fontsize=6.6, fontweight="bold" if pa < 0.05 else "normal",
                    color="white" if not low and abs(v) > 2.5 else s.INK)
    ax.set(xlim=(0, len(COLS)), ylim=(len(GENES), 0))
    ax.set_yticks(np.arange(len(GENES)) + 0.5, [f"{g}  ({r.baseMean[g]:,.0f})" for g in GENES])
    ax.set_xticks(np.arange(len(COLS)) + 0.5, [b for _, b in COLS], fontsize=6.5)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)


def track(ax, y, chrom, genes, cds, gaps, x0, x1, pos, colour, below):
    ax.plot([pos(x0), pos(x1)], [y, y], color=s.INK2, lw=0.8, zorder=2)
    for g in gaps[gaps.chrom == chrom].itertuples():
        if x0 <= g.start and g.end <= x1:
            ax.add_patch(s.Rectangle((min(pos(g.start), pos(g.end)), y - 0.06), abs(pos(g.end) - pos(g.start)), 0.12, facecolor="white",
                                     edgecolor=s.INK2, lw=0.5, hatch="//////", zorder=2.5))
    for g in genes:
        q = cds[cds.gene == g]
        for e in q.itertuples():
            ax.add_patch(s.Rectangle((min(pos(e.start), pos(e.end)), y - 0.13), abs(pos(e.end) - pos(e.start)), 0.26,
                                     facecolor=colour.get(g, "#8C8C8C"), lw=0, zorder=3))
        m = (pos(q.start.min()) + pos(q.end.max())) / 2
        ax.text(m, y + (0.2 if not below else -0.2), g, ha="center", va="bottom" if not below else "top", fontsize=6.5)


if __name__ == "__main__":
    s.plt.rcParams["hatch.linewidth"] = 0.4
    r = raw("rh_genes.tsv", index_col="gene")
    v = raw("rh_by_library.tsv", index_col="id")
    fig = s.plt.figure(figsize=(s.FULL, H * s.MM))
    a = s.axes_mm(fig, 16, 13, 42, 48)
    by_library(a, v.loc["AgraG013891"], ms=4.5)
    title(a, "Rh channel AgraG013891", f"Destination {signed(r.lfc_DvD['AgraG013891'])}, adj. p {ptext(r.padj_DvD['AgraG013891'])}")
    a.set_ylabel("Normalised count")
    s.panel_letter(a, "a", dx_mm=-15, dy_mm=4.6)
    b = s.axes_mm(fig, 100, 13, 78, 48)
    heat(b, r)
    s.panel_note(b, "log$_2$ fold change; * adjusted p < 0.05")
    s.panel_letter(b, "b", dx_mm=-32, dy_mm=4.6)

    m = raw("rh_near_identical_sum.tsv", index_col="model")
    w = raw("rh_near_identical_origin.tsv", index_col="model")
    for i, (g, name, sub) in enumerate((("AgraG007575", "AgraG007575", "full-length model"), ("AgraG013604", "AgraG013604", "residues 135–488"),
                                        ("AgraG028749", "AgraG028749", "residues 1–119"), ("sum", "Sum of the three", "counts added"))):
        ax = s.axes_mm(fig, 16 + 43 * i, 84, 33, 30)
        by_library(ax, m.loc[g], ms=4)
        title(ax, name, sub)
        ax.annotate(f"V / M origin: {2 ** w.log2_ratio[g]:.2f}×", (0, 0), xycoords="axes fraction", xytext=(0, -7.6 * 72 * s.MM),
                    textcoords="offset points", fontsize=6.6, color=s.INK2, va="center")
        if i == 0:
            ax.set_ylabel("Normalised count")
            s.panel_letter(ax, "c", dx_mm=-15, dy_mm=4.6)
    group_key(fig, 16, 126)

    d = s.axes_mm(fig, 16, 141, 162, 36)
    cds, gaps, al = raw("rh_cds.tsv"), raw("rh_assembly_gaps.tsv"), raw("rh_scaffold_alignment.tsv")
    L = 39000
    pa = lambda x: 21000 - x              # scaffold 245 reversed, so that genes read left to right
    pb = lambda x: x + 5000
    for q in al.itertuples():
        d.add_patch(Polygon([(pa(q.a_start), 0.83), (pa(q.a_end), 0.83), (pb(q.b_end), 0.17), (pb(q.b_start), 0.17)], closed=True,
                            facecolor="#D9D2E3", lw=0, alpha=0.8, zorder=1))
    track(d, 1, A, ["AgraG007575", "AgraG007574"], cds, gaps, 1, 19500, pa, GENE_C, False)
    track(d, 0, B, ["AgraG013604", "AgraG028748", "AgraG028749"], cds, gaps, 1, 39000, pb, GENE_C, True)
    d.set(xlim=(0, 44600), ylim=(-0.62, 1.5))
    d.axis("off")
    d.text(21300, 1.0, "Scaffold …0245.1\n(reversed; its end at right)", fontsize=6.6, va="center", color=s.INK2, linespacing=1.15)
    d.text(4600, 0.0, "Scaffold\n…0752.1", fontsize=6.6, va="center", ha="right", color=s.INK2, linespacing=1.15)
    d.plot([39000, 44000], [1.3, 1.3], color=s.INK, lw=1)
    d.text(41500, 1.35, "5 kb", ha="center", va="bottom", fontsize=6.6)
    ident = np.average(al.identity, weights=al.length)
    d.text(29000, 0.62, f"shaded: aligned DNA, {ident:.0f}% identical", fontsize=6.6, va="center", color="#5E4B7A")
    s.panel_note(d, "Two scaffolds carry near-identical sequence at this locus")
    s.panel_letter(d, "d", dx_mm=-15)
    h = [s.Rectangle((0, 0), 1, 1, facecolor=c, lw=0, label=l) for c, l in
         (("#7A5195", "Coding exons, full-length model"), ("#C2539A", "Coding exons, near-identical partial models"), ("#8C8C8C", "Other Rh-family models"))]
    h.append(s.Rectangle((0, 0), 1, 1, facecolor="white", edgecolor=s.INK2, lw=0.5, hatch="//////", label="Assembly gap"))
    fig.legend(handles=h, ncol=4, loc="lower left", bbox_to_anchor=(16 / 180, 4 / H), borderaxespad=0, borderpad=0, handlelength=1, handleheight=0.9,
               columnspacing=1.2)
    s.save(fig, OUT, "Supplementary_Rh_genes")
