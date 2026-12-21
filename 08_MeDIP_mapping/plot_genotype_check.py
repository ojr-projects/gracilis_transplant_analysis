#!/usr/bin/env python3
"""Plot the MeDIP label check: how well each RNA-seq library explains each MeDIP library's reads.

Reads results/genotype_check.tsv (written by genotype_check.py) and draws one column per MeDIP IP
library with one dot per RNA-seq library (12 per column). y = log-likelihood per MeDIP read under
that RNA library's allele frequencies (higher = closer match). The closest few dots are labelled.
Plotting only: no result table is changed.

  python3 plot_genotype_check.py --table results/genotype_check.tsv \
      --sheet ../00_setup/sample_sheet.tsv --out results/genotype_check_library_match
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

# Same group colours as the stage-09 figures (Okabe-Ito); marker shape repeats the group so
# identity never rests on colour alone.
GROUP_COLOUR = {"VV": "#E69F00", "VM": "#D55E00", "MV": "#CC79A7", "MM": "#0072B2"}
GROUP_MARKER = {"VV": "o", "VM": "s", "MV": "^", "MM": "D"}
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def swarm_offsets(y, radius, step):
    """Beeswarm x offsets: place points in y order, each at the smallest |x| that clears the rest."""
    placed, xs = [], {}
    for i in sorted(range(len(y)), key=lambda k: y[k]):
        cands = [0.0]
        for k in range(1, 40):
            cands += [k * step, -k * step]
        for x in cands:
            if all((x - px) ** 2 + ((y[i] - py) / radius) ** 2 * step ** 2 >= step ** 2
                   for px, py in placed):
                break
        placed.append((x, y[i]))
        xs[i] = x
    return [xs[i] for i in range(len(y))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--out", required=True, help="output prefix (.png and .pdf are written)")
    ap.add_argument("--stratum", default="all")
    ap.add_argument("--label-top", type=int, default=3)
    a = ap.parse_args()

    sheet = pd.read_csv(a.sheet, sep="\t", dtype=str).set_index("library")
    t = pd.read_csv(a.table, sep="\t")
    t = t[(t.stratum == a.stratum) & (t.query_type == "MeDIP") & (t.target_type == "library")]
    queries = [q for q in sheet.index[(sheet.assay == "MeDIP") & (sheet.group != "Input")]
               if q in set(t["query"])]
    if not queries:
        raise SystemExit("no MeDIP IP libraries found in the table")

    fig, axes = plt.subplots(1, len(queries), figsize=(2.9 * len(queries), 5.6), sharey=True)
    yall = t[t["query"].isin(queries)].loglik_per_read
    span = yall.max() - yall.min()
    for ax, q in zip(axes, queries):
        d = t[t["query"] == q].sort_values("loglik_per_read", ascending=False).reset_index(drop=True)
        y = d.loglik_per_read.tolist()
        x = swarm_offsets(y, radius=span * 0.034, step=0.12)
        for xi, yi, lib in zip(x, y, d.target):
            g = sheet.loc[lib, "group"]
            ax.scatter(xi, yi, s=60, marker=GROUP_MARKER[g], color=GROUP_COLOUR[g],
                       edgecolor="white", linewidth=1.2, zorder=3)
        top = d.iloc[:a.label_top]
        ly_prev = None
        for k, r in top.iterrows():
            stem = sheet.loc[r.target, "original_file_stem"]
            g = sheet.loc[r.target, "group"]
            ly = r.loglik_per_read
            if ly_prev is not None and ly_prev - ly < span * 0.035:   # keep labels apart
                ly = ly_prev - span * 0.035
            ly_prev = ly
            ax.annotate(f"{g} {stem}", (x[k], r.loglik_per_read), xytext=(0.36, ly),
                        textcoords="data", fontsize=9, color=INK, va="center",
                        fontweight="bold" if k == 0 else "normal",
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6, shrinkA=0, shrinkB=5))
        gap = d.loglik_per_read[0] - d.loglik_per_read[1]
        qg, qs = sheet.loc[q, "group"], sheet.loc[q, "original_file_stem"]
        ax.set_title(f"MeDIP {qg} ({qs})", fontsize=11, color=INK, pad=22)
        ax.text(0.5, 1.02, f"best ahead of next by {gap:.3f}", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=8.5, color=INK2)
        ax.set_xlim(-0.6, 0.95)
        ax.set_xticks([])
        ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
        ax.set_axisbelow(True)
        for s in ("top", "right", "bottom"):
            ax.spines[s].set_visible(False)
        ax.spines["left"].set_color(GRID)
        ax.tick_params(axis="y", colors=INK2, length=0, labelsize=9)
    axes[0].set_ylabel("log-likelihood per MeDIP read\n(higher = closer match)", fontsize=10, color=INK)
    handles = [plt.Line2D([], [], marker=GROUP_MARKER[g], color="none", markerfacecolor=GROUP_COLOUR[g],
                          markeredgecolor="white", markersize=9, label=f"RNA-seq {g}")
               for g in GROUP_COLOUR]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=9.5,
               labelcolor=INK, bbox_to_anchor=(0.5, 0.0))
    n_sites = int(t[t["query"].isin(queries)].n_sites.max())
    fig.suptitle("Each MeDIP library matches one RNA-seq library: the one with the same file stem",
                 fontsize=13, color=INK, x=0.02, ha="left", y=0.985)
    fig.text(0.02, 0.935, "One dot per RNA-seq library (12 per column). MeDIP reads at exonic SNPs "
             f"scored against each RNA library's allele frequencies; up to {n_sites:,} sites with reads "
             f"per library (stratum '{a.stratum}'). MeDIP column titles use the NCBI labels.",
             fontsize=8.5, color=INK2, ha="left", va="top", wrap=True)
    fig.subplots_adjust(left=0.085, right=0.99, top=0.78, bottom=0.10, wspace=0.08)
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=200, facecolor="white")
    print(f"wrote {a.out}.png and .pdf")


if __name__ == "__main__":
    main()
