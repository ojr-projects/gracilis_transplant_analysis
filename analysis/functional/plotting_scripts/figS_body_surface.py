"""Supplementary: hand-picked genes related to exchange across the body surface, and their whole families."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from panels import *

SHOWN = [("AgraG013891", "Rh channel"), ("AgraG006364", "Aquaporin"), ("AgraG008889", "Aquaporin"),
         ("AgraG012329", "Na$^+$/K$^+$ pump"), ("AgraG021196", "P4HA2-like"), ("AgraG005375", "Metallothionein"),
         ("AgraG019712", "Ferritin"), ("AgraG028475", "Globin"), ("AgraG020954", "Globin"), ("AgraG028213", "Globin"),
         ("AgraG026289", "Zinc importer"), ("AgraG001960", "Zinc importer")]
ROWS = ["Rh family", "Aquaporins", "Na⁺/K⁺ pump, α", "Collagen prolyl hydroxylases", "Metallothionein-like",
        "Ferritins", "Globins", "Zinc importers (ZIP)"]
H = 189

if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, H * s.MM))
    v = raw("shown_genes_by_library.tsv", index_col="id")
    f = raw("body_surface_families.tsv", index_col="gene")
    assert set(f.index[f.shown_as.notna()]) == {g for g, _ in SHOWN}
    for i, (g, name) in enumerate(SHOWN):
        ax = s.axes_mm(fig, 16 + 28 * (i % 6), 13 + 43 * (i // 6), 21, 28)
        by_library(ax, v.loc[g], ms=3.6, names=False)
        title(ax, name, g)
        if i % 6 == 0:
            ax.set_ylabel("Normalised count", labelpad=2)
        if i == 0:
            s.panel_letter(ax, "a", dx_mm=-15, dy_mm=4.6)
        ax.annotate(f"{signed(f.lfc_DvD[g])}  (p {ptext(f.padj_DvD[g])})", (0, 0), xycoords="axes fraction",
                    xytext=(-1, -2.6 * 72 * s.MM), textcoords="offset points", fontsize=6, color=s.INK2, va="center")
    group_key(fig, 16, 92)
    ax = s.axes_mm(fig, 46, 107, 132, 66)
    for i, fam in enumerate(ROWS):
        q = f[f.family == fam].sort_values("lfc_DvD")
        if i % 2 == 0:
            ax.axhspan(i - 0.5, i + 0.5, color="#F5F5F5", lw=0, zorder=0)
        n = q[q.shown_as.isna()]
        jit = np.resize([-0.2, 0, 0.2], len(n))
        sig = n.significant.to_numpy()
        ax.plot(n.lfc_DvD[~sig], (i + jit)[~sig], "o", ms=2.6, mew=0.6, mec="#8C8C8C", mfc="white", zorder=2)
        ax.plot(n.lfc_DvD[sig], (i + jit)[sig], "o", ms=2.6, mew=0.6, mec="#8C8C8C", mfc="#8C8C8C", zorder=2)
        m = q[q.shown_as.notna()]
        ys = i + (np.linspace(-0.27, 0.27, len(m)) if len(m) > 1 else np.zeros(1))
        for y, r in zip(ys, m.itertuples()):
            c = s.POS if r.lfc_DvD > 0 else s.NEG
            e = 1.96 * r.se_DvD
            ax.plot([r.lfc_DvD - e, r.lfc_DvD + e], [y, y], color=c, lw=1.1, zorder=3, solid_capstyle="butt")
            ax.plot(r.lfc_DvD, y, "o", ms=4, mew=0, color=c, zorder=4)
    n = f.groupby("family").significant.agg(["size", "sum"]).reindex(ROWS)
    ax.set_yticks(range(len(ROWS)), [f"{r.replace('⁺', '$^+$')}\n{n['sum'][r]} of {n['size'][r]} significant" for r in ROWS], linespacing=1.2)
    ax.axvline(0, color=s.INK2, lw=0.6, zorder=1)
    lim = 5
    assert (f.lfc_DvD.abs() + np.where(f.shown_as.notna(), 1.96 * f.se_DvD, 0)).max() < lim
    ax.set(ylim=(len(ROWS) - 0.5, -0.5), xlim=(-lim, lim), xticks=range(-4, 5, 2))
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", color=s.GRID, lw=0.5)
    ax.set_xlabel("Destination: log$_2$ Furnas / Macela soil")
    s.panel_note(ax, "Every tested gene of each family")
    s.panel_letter(ax, "b", dx_mm=-45)
    dot = dict(marker="o", ls="")
    fig.legend(handles=[s.Line2D([], [], color=s.POS, ms=4, mew=0, label="Shown in a, higher", **dot),
                        s.Line2D([], [], color=s.NEG, ms=4, mew=0, label="Shown in a, lower", **dot),
                        s.Line2D([], [], mec="#8C8C8C", mfc="#8C8C8C", ms=2.6, label="Other, adj. p < 0.05", **dot),
                        s.Line2D([], [], mec="#8C8C8C", mfc="white", mew=0.6, ms=2.6, label="Other, not significant", **dot)],
               ncol=4, loc="lower left", bbox_to_anchor=(46 / 180, 2 / H), borderaxespad=0, borderpad=0,
               handletextpad=0.1, columnspacing=1.2)
    s.save(fig, OUT, "Supplementary_body_surface_genes")
