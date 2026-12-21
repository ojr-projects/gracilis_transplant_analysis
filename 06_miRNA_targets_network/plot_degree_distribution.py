#!/usr/bin/env python3
"""Distribution of edges per miRNA (8mer target genes = miRNA degree in the primary network)
against the composition-matched seed null.

Real: one count per miRNA (real_targets_8mer of null_shuffled_seed_counts.tsv). Null: every
control seed of a miRNA (targets_8mer of null_shuffled_seed_controls.tsv.gz) weighted by
1 / (that miRNA's number of controls), so each miRNA contributes total weight 1 whatever its
number of controls and the null histogram is the expected number of miRNAs per bin; it sums to
the number of miRNAs with controls, directly comparable to the real bars. Bins are log-spaced
(--per-decade bins per decade, [lo, hi)), because degrees span about two decades and are
right-skewed. Medians: real = median of real degrees; null = weighted median of control degrees.
Groups: all miRNAs, mature arms (= the working network) and star arms, from mirna_classes.tsv.

The table is standard library; --out <prefix> writes <prefix>.tsv and draws <prefix>.{png,pdf} with matplotlib: one panel
per group sharing the x axis, real counts as bars, null expectation as a step line, log y.
"""
import argparse
import csv
import gzip
import math
import os
from collections import defaultdict

GROUPS = ("all", "mature", "star")
GROUP_LABEL = {"all": "all miRNAs", "mature": "mature arms (working network)", "star": "star arms"}
COLS = ["group", "bin_lo", "bin_hi", "real_mirnas", "null_expected_mirnas", "n_mirnas", "n_mirnas_with_controls",
        "real_median", "null_median"]


def _tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def log_bins(lo, hi, per_decade):
    """Edges 10**(k/per_decade) covering [lo, hi]; the last edge is > hi."""
    a = math.floor(math.log10(lo) * per_decade)
    b = math.floor(math.log10(hi) * per_decade) + 1
    return [10 ** (k / per_decade) for k in range(a, b + 1)]


def _bin(x, edges):
    for i in range(len(edges) - 1):
        if edges[i] <= x < edges[i + 1]:
            return i
    raise ValueError(f"{x} outside bins")


def weighted_median(pairs):
    """pairs: (value, weight). Smallest value at which the cumulative weight reaches half."""
    pairs = sorted(pairs)
    tot = sum(w for _, w in pairs)
    acc = 0.0
    for v, w in pairs:
        acc += w
        if acc >= tot / 2 - 1e-9:
            return v
    return None


def _median(xs):
    xs = sorted(xs)
    n = len(xs)
    if not n:
        return None
    return xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2


def degree_table(counts, controls, classes, per_decade=10):
    """counts: per-miRNA null rows ('ALL' ignored); controls: long control rows; classes:
    mirna_classes.tsv rows. Returns (edges, rows of COLS, weights) where weights maps
    group -> list of (control degree, weight)."""
    real = {r["mirna"]: int(r["real_targets_8mer"]) for r in counts if r["mirna"] != "ALL"}
    arm = {r["mirna"]: r["arm_type"] for r in classes}
    if set(real) != set(arm):
        raise SystemExit("class table and null table cover different miRNAs")
    ctl = defaultdict(list)
    for r in controls:
        ctl[r["mirna"]].append(int(r["targets_8mer"]))
    extra = set(ctl) - set(real)
    if extra:
        raise SystemExit(f"controls for unknown miRNAs: {sorted(extra)[:3]}")
    allv = list(real.values()) + [t for v in ctl.values() for t in v]
    edges = log_bins(max(1, min(allv)), max(allv), per_decade)
    rows, weights = [], {}
    for g in GROUPS:
        mem = [m for m in real if g == "all" or arm[m] == g]
        withc = [m for m in mem if ctl.get(m)]
        rc = [0] * (len(edges) - 1)
        nc = [0.0] * (len(edges) - 1)
        for m in mem:
            rc[_bin(real[m], edges)] += 1
        w = [(t, 1 / len(ctl[m])) for m in withc for t in ctl[m]]
        for t, x in w:
            nc[_bin(t, edges)] += x
        weights[g] = w
        rmed, nmed = _median([real[m] for m in mem]), weighted_median(w)
        for i in range(len(edges) - 1):
            rows.append([g, round(edges[i], 2), round(edges[i + 1], 2), rc[i], round(nc[i], 4), len(mem), len(withc),
                         rmed, nmed])
    return edges, rows, weights


def plot(edges, rows, prefix):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    INK, INK2, GRID, NULL = "#191919", "#666666", "#e6e6e6", "#333333"
    COLOUR = {"all": "#8c8c8c", "mature": "#0072B2", "star": "#E69F00"}
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    fig, axes = plt.subplots(len(GROUPS), 1, figsize=(6.4, 7.2), sharex=True, sharey=True,
                             gridspec_kw={"hspace": 0.32})
    floor = 0.3
    for ax, g in zip(axes, GROUPS):
        gr = [r for r in rows if r[0] == g]
        lo = [edges[i] for i in range(len(gr))]
        wd = [edges[i + 1] - edges[i] for i in range(len(gr))]
        rc = [r[3] for r in gr]
        nc = [r[4] for r in gr]
        ax.bar(lo, rc, width=wd, align="edge", color=COLOUR[g], alpha=0.75, lw=0.4, edgecolor="white", zorder=2,
               label="real (bars)")
        ax.stairs([max(v, floor / 10) for v in nc], edges, color=NULL, lw=1.3, zorder=3,
                  label="composition-matched null (expected)")
        rmed, nmed = gr[0][7], gr[0][8]
        ax.axvline(rmed, ymax=0.8, color=COLOUR[g] if g != "all" else "#555555", lw=1, zorder=4)
        ax.axvline(nmed, ymax=0.8, color=NULL, lw=1, ls="--", zorder=4)
        tr = ax.get_xaxis_transform()
        left, right = (nmed, rmed) if nmed <= rmed else (rmed, nmed)
        ax.text(left / 1.04, 0.86, f"null median {nmed:,.0f}" if left == nmed else f"median {rmed:,.0f}",
                ha="right", va="center", fontsize=7.5, color=INK2, transform=tr)
        ax.text(right * 1.04, 0.86, f"median {rmed:,.0f}" if right == rmed else f"null median {nmed:,.0f}",
                ha="left", va="center", fontsize=7.5, color=COLOUR[g] if g != "all" else INK, transform=tr)
        ax.set_title(f"{GROUP_LABEL[g]}  (n = {gr[0][5]})", loc="left", fontsize=8.5, color=INK, pad=3)
        ax.set_yscale("log")
        ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_ylabel("miRNAs")
    ymax = max(max(r[3], r[4]) for r in rows) * 8
    axes[0].set_ylim(floor, ymax)
    axes[0].set_xscale("log")
    axes[0].set_xlim(edges[0], edges[-1])
    axes[-1].set_xlabel("8mer target genes per miRNA (edges in the primary network, log scale)", color=INK)
    from matplotlib.ticker import FuncFormatter
    axes[-1].xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    axes[0].yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axes[0].legend(loc="lower right", frameon=False, fontsize=7.5, labelcolor=INK, bbox_to_anchor=(1.0, 0.98),
                   ncol=2, handlelength=1.6)
    fig.savefig(prefix + ".png", dpi=200, bbox_inches="tight")
    fig.savefig(prefix + ".pdf", bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True, help="null_shuffled_seed_counts.tsv")
    ap.add_argument("--controls", required=True, help="null_shuffled_seed_controls.tsv.gz")
    ap.add_argument("--classes", required=True, help="mirna_classes.tsv")
    ap.add_argument("--per-decade", type=int, default=10, help="log bins per decade")
    ap.add_argument("--out", required=True, help="output prefix: <prefix>.tsv, and .png/.pdf unless --no-plot")
    ap.add_argument("--no-plot", action="store_true", help="table only (no matplotlib needed)")
    a = ap.parse_args(argv)
    edges, rows, _ = degree_table(_tsv(a.counts), _tsv(a.controls), _tsv(a.classes), a.per_decade)
    with open(a.out + ".tsv.tmp", "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    os.replace(a.out + ".tsv.tmp", a.out + ".tsv")
    if not a.no_plot:
        plot(edges, rows, a.out)


if __name__ == "__main__":
    main()
