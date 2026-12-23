"""Figure 4: the chaperone-led response to Furnas soil in worms of either origin."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from panels import *

SHORT = {"Hsc70-4": "HSC70", "dnj-20": "DNAJB11", "dnaJ": "DNAJ", "hsp-25": "HSP20"}
FALLBACK = {"HSP90": "HSP90", "Small HSPs": "HSP20"}
SIX = [("AgraG018919", "HSC70"), ("AgraG018933", "HSP90"), ("AgraG021196", "P4HA2-like"),
       ("AgraG013891", "Rh channel"), ("AgraG012575", "ISYNA1"), ("AgraG023131", "C-type lectin")]
COLUMNS = [("DvD", "Destination", "V→V, M→V\nover\nV→M, M→M"), ("MVvMM", "Arriving", "M→V\nover\nM→M"),
           ("VMvVV", "Leaving", "V→M\nover\nV→V"), ("OvO", "Origin", "V→V, V→M\nover\nM→V, M→M"),
           ("SvC", "Moving", "V→M, M→V\nover\nV→V, M→M")]
TESTS = ("pass_camera", "pass_gsea", "pass_ora", "pass_estimated_cor")
H = 206


def two_transplants(ax):
    t = raw("two_transplants.tsv.gz", index_col="gene")
    lim = 3.8
    x, y = t.shrunk_macela_origin, t.shrunk_furnas_origin      # shrunken: noisy genes collapse to the centre
    assert max(x.abs().max(), y.abs().max()) < lim
    b, up, ch = t.sig_both, x > 0, t.family.notna()
    one = (t.sig_furnas_origin ^ t.sig_macela_origin)
    ax.axhline(0, color=s.RULE, lw=0.6, zorder=0)
    ax.axvline(0, color=s.RULE, lw=0.6, zorder=0)
    ax.plot([-lim, lim], [-lim, lim], color=s.INK2, lw=0.6, ls=(0, (4, 3)), zorder=0.5)
    ax.scatter(x[~b & ~one], y[~b & ~one], s=1.2, color="#E2E2E2", lw=0, rasterized=True, zorder=1)
    ax.scatter(x[one], y[one], s=2.2, color="#ABABAB", lw=0, rasterized=True, zorder=2)
    for m, c in ((b & up, s.POS), (b & ~up, s.NEG)):
        ax.scatter(x[m], y[m], s=6, color=c, lw=0, zorder=3)
    k = b & ch
    ax.scatter(x[k], y[k], s=15, facecolor="none", edgecolor=s.INK, lw=0.7, zorder=4)
    ax.set(xlim=(-lim, lim), ylim=(-lim, lim), xticks=[-3, -2, -1, 0, 1, 2, 3], yticks=[-3, -2, -1, 0, 1, 2, 3])
    ax.set_xlabel("Macela-origin worms: shrunken log$_2$ Furnas / Macela soil\n(M→V over M→M)")
    ax.set_ylabel("Furnas-origin worms: shrunken log$_2$ Furnas / Macela soil\n(V→V over V→M; sign of V→M over V→V reversed)", labelpad=1)
    n_up, n_down = int((b & up).sum()), int((b & ~up).sum())
    ax.text(-3.62, 3.62, f"{n_up} genes higher in\nFurnas soil, both origins", color=s.POS, fontsize=7, va="top")
    ax.text(3.62, -3.62, f"{n_down} genes lower in\nFurnas soil, both origins", color="#8A6512", fontsize=7, va="bottom", ha="right")
    for yy, kw, lab in ((2.45, dict(mfc="none", mec=s.INK, mew=0.7, ms=3.9), f"chaperone genes ({int(k.sum())})"),
                        (2.0, dict(color="#ABABAB", ms=2.6, mew=0), f"significant in one\ntransplant only ({int(one.sum()):,})"),
                        (1.42, dict(color="#D0D0D0", ms=2.6, mew=0), "significant in neither")):
        ax.plot(-3.45, yy, "o", **kw)
        ax.text(-3.2, yy, lab, fontsize=6.6, va="center", color=s.INK2, linespacing=1.1)
    ax.text(-3.62, -0.3, "0 genes", fontsize=6.6, color=s.INK2, va="center")
    ax.text(3.62, 0.3, "0 genes", fontsize=6.6, color=s.INK2, va="center", ha="right")
    s.panel_note(ax, f"All {int(b.sum())} genes significant in both follow the soil")
    assert t[b].same_direction.all()


def support(ax):
    t = raw("set_support.tsv").set_index(["set", "contrast"])
    sets = list(dict.fromkeys(t.index.get_level_values(0)))
    size = 0.115
    for i, name in enumerate(sets):
        if i % 2 == 0:
            ax.axhspan(i - 0.5, i + 0.5, color="#F5F5F5", lw=0, zorder=0)
        for j, (c, _, _) in enumerate(COLUMNS):
            r = t.loc[(name, c)]
            col = s.POS if r.direction == "up" else s.NEG
            dark = s.POS if r.direction == "up" else "#8A6512"
            n = r.significant_genes
            ax.text(j - 0.17, i, f"{n}", ha="right", va="center", fontsize=6.6, color=dark if n else NS)
            if n:
                ax.plot(j - 0.11, i, marker="^" if r.direction == "up" else "v", ms=2.6, mew=0, color=dark)
            for q, k in enumerate(TESTS):
                ax.add_patch(s.Rectangle((j + 0.0 + q * size, i - 0.17), size * 0.8, 0.34, lw=0.45,
                                         facecolor=col if r[k] else "white", edgecolor=col if r[k] else NS))
    n = t.xs("DvD", level=1).reindex(sets).set_size
    ax.set(xlim=(-0.5, len(COLUMNS) - 0.5), ylim=(len(sets) - 0.5, -0.5), xticks=[])
    ax.set_yticks(range(len(sets)), [f"{a} ({int(n[a])})" for a in sets])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for j, (_, a, b) in enumerate(COLUMNS):
        ax.annotate(a, (j, -0.5), xytext=(0, 23.5), textcoords="offset points", ha="center", va="bottom", fontsize=7)
        ax.annotate(b, (j, -0.5), xytext=(0, 1.5), textcoords="offset points", ha="center", va="bottom", fontsize=5.4,
                    color=s.INK2, linespacing=1.05)


def support_key(ax):
    """Reading key: number with arrow, then the four squares in order."""
    ax.set(xlim=(0, 100), ylim=(0, 13))
    ax.axis("off")
    ax.text(0, 11.2, "Reading a cell:", fontsize=6.6, va="center")
    ax.text(17.8, 11.2, "8", fontsize=6.6, color=s.POS, va="center", ha="right")
    ax.plot(19.1, 11.2, "^", ms=2.6, mew=0, color=s.POS)
    ax.text(21, 11.2, "genes significant in the set's direction (up teal, down ochre)", fontsize=6.6, va="center")
    for q, lab in enumerate(("CAMERA\n(primary)", "GSEA", "Over-\nrepresentation", "CAMERA, est.\ncorrelation")):
        x = (17, 38, 53, 77)[q]
        for k in range(4):
            ax.add_patch(s.Rectangle((x + 1.35 * k, 4.3), 1.08, 2.2, lw=0.45, facecolor=s.INK2 if k == q else "white",
                                     edgecolor=s.INK2 if k == q else NS))
        ax.text(x + 6.2, 5.4, lab, fontsize=6.3, va="center", linespacing=1.05)
    ax.text(0, 5.4, "Filled:\nadj. p < 0.05", fontsize=6.6, va="center", linespacing=1.05)


def chaperones(ax):
    t = raw("chaperones_destination.tsv")
    n = raw("chaperone_family_counts.tsv").set_index("family")
    x, ticks, labels = 0, [], []
    for f in n.index:
        q = t[(t.family == f) & t.significant]
        x0 = x
        for r in q.itertuples():
            c = s.POS if r.lfc_DvD > 0 else s.NEG
            ax.plot([x, x], [r.ci_low, r.ci_high], color=c, lw=1.1, solid_capstyle="butt", zorder=2)
            ax.plot(x, r.lfc_DvD, "o", ms=3.4, mew=0, color=c, zorder=3)
            name = SHORT.get(r.name, r.name) if isinstance(r.name, str) else FALLBACK[f]
            ticks.append(x)
            labels.append(f"{name.upper()}  {r.gene[-6:]}")
            x += 1
        ax.text((x0 + x - 1) / 2, 8.75, f, ha="center", va="bottom", fontsize=7)
        ax.text((x0 + x - 1) / 2, 8.65, f"{n.significant[f]} of {n.tested[f]}", ha="center", va="top", fontsize=6.3, color=s.INK2)
        ax.plot([x0 - 0.35, x - 0.65], [7.75, 7.75], color=s.RULE, lw=0.8)
        x += 1.1
    ax.axhline(0, color=s.INK2, lw=0.6, zorder=1)
    assert t[t.significant].ci_low.min() > -1.5 and t[t.significant].ci_high.max() < 7.7
    ax.set(xlim=(-0.8, x - 1.3), ylim=(-1.5, 9.4), yticks=[0, 2, 4, 6])
    ax.set_xticks(ticks, labels, rotation=90, fontsize=5.9)
    ax.tick_params(axis="x", length=0, pad=1)
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_bounds(-1.5, 7)
    ax.set_yticks([0, 2, 4, 6])
    ax.grid(axis="y", color=s.GRID, lw=0.5)
    ax.set_ylabel("Destination: log$_2$\nFurnas / Macela soil")


if __name__ == "__main__":
    fig = s.plt.figure(figsize=(s.FULL, H * s.MM))
    a = s.axes_mm(fig, 16, 8, 60, 60)
    two_transplants(a)
    s.panel_letter(a, "a", dx_mm=-15)
    b = s.axes_mm(fig, 117, 17, 62, 45)
    support(b)
    b.annotate("b", (0, 1), xycoords="axes fraction", xytext=(-35 * 72 * s.MM, 11.2 * 72 * s.MM), textcoords="offset points",
               fontsize=9, fontweight="bold", va="center")
    support_key(s.axes_mm(fig, 82, 65, 97, 12))
    c = s.axes_mm(fig, 16, 90, 162, 42)
    chaperones(c)
    s.panel_letter(c, "c", dx_mm=-15, dy_mm=4)
    c.annotate("Chaperone genes significant for Destination (under each family: significant of tested)", (0, 1), xycoords="axes fraction",
               xytext=(0, 4 * 72 * s.MM), textcoords="offset points", fontsize=7.5, va="center")
    v = raw("shown_genes_by_library.tsv", index_col="id")
    for i, (g, name) in enumerate(SIX):
        ax = s.axes_mm(fig, 16 + 28 * i, 163, 21, 30)
        by_library(ax, v.loc[g], ms=3.6, names=False)
        title(ax, name, g)
        ax.set_xticks(range(4), [ARROW[k] for k in ORDER], rotation=90)
        if i == 0:
            ax.set_ylabel("Normalised count", labelpad=2)
            s.panel_letter(ax, "d", dx_mm=-15, dy_mm=4.6)
    group_key(fig, 16, 201.5)
    s.save(fig, OUT, "Figure_4")
