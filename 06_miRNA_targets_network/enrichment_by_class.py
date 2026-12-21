#!/usr/bin/env python3
"""Real/null excess of 8mer targets by miRNA class (arm x conservation x expression).

For each class: real = summed 8mer target counts (= primary-network edges) of its miRNAs;
null network k = summed 8mer target counts of control k of each of its miRNAs (a miRNA with
n < N controls takes control ((k-1) mod n)+1, as in null_shuffled_seeds.py). The pooled ratio
is real / mean_k(null_k); the interval is the 2.5-97.5 % range of real / null_k over the N
null networks (null sampling only; it does not include miRNA-to-miRNA variation). miRNAs with
no control are left out of the ratio on both sides but counted in edges and edge share. Also
per class: miRNAs, edges and share of primary-network edges, and the share of miRNAs whose
own 8mer target count beats their controls at p < 0.05 (p_targets_8mer).

The table is standard library; --plot (matplotlib) draws results/network_enrichment_by_class
.{png,pdf}: one row per class, left panel real/null ratio with interval and a line at 1,
right panel share of primary-network edges.
"""
import argparse
import csv
import gzip
import os
import statistics
from collections import defaultdict

ARMS = ("mature", "star")
CONS = ("conserved", "novel")
EXPR = ("expressed", "low")
COLS = ["group", "class", "arm_type", "conservation", "expression", "n_mirnas", "n_mirnas_with_controls",
        "edges", "edge_share", "null_edges_mean", "null_edges_sd", "ratio", "ratio_lo95", "ratio_hi95",
        "n_p05", "share_p05", "null_method", "min_cpm", "class_cpm"]


def _tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _pct(xs, q):
    xs = sorted(xs)
    if not xs:
        return None
    i = q * (len(xs) - 1)
    lo = int(i)
    hi = min(lo + 1, len(xs) - 1)
    return xs[lo] + (xs[hi] - xs[lo]) * (i - lo)


def class_table(counts, controls, classes, n_networks, min_cpm, class_cpm=None):
    """counts: per-miRNA null rows (dicts, 'ALL' ignored); controls: long control rows;
    classes: mirna_classes.py rows. Returns rows of COLS."""
    if class_cpm is None:
        class_cpm = min_cpm
    per = {r["mirna"]: r for r in counts if r["mirna"] != "ALL"}
    cls = {r["mirna"]: r for r in classes}
    if set(per) != set(cls):
        raise SystemExit("class table and null table cover different miRNAs")
    ctl = defaultdict(list)
    for r in controls:
        ctl[r["mirna"]].append((int(r["control"]), int(r["targets_8mer"])))
    ctl = {m: [t for _, t in sorted(v)] for m, v in ctl.items()}
    methods = {r.get("null_method", "NA") for r in per.values()}
    method = methods.pop() if len(methods) == 1 else "mixed"
    total_edges = sum(int(r["real_targets_8mer"]) for r in per.values())

    def row(group, name, arm, cons, expr, members):
        real_all = sum(int(per[m]["real_targets_8mer"]) for m in members)
        withc = [m for m in members if ctl.get(m)]
        real = sum(int(per[m]["real_targets_8mer"]) for m in withc)
        null_k = [sum(ctl[m][k % len(ctl[m])] for m in withc) for k in range(n_networks)] if withc else []
        mean = statistics.mean(null_k) if null_k else 0
        rk = [real / x for x in null_k if x > 0]
        p05 = sum(1 for m in members if per[m].get("p_targets_8mer", "NA") not in ("NA", "") and
                  float(per[m]["p_targets_8mer"]) < 0.05)
        rnd = lambda x, k=4: "NA" if x is None else round(x, k)  # noqa: E731
        return [group, name, arm, cons, expr, len(members), len(withc), real_all,
                rnd(real_all / total_edges if total_edges else None), rnd(mean, 2),
                rnd(statistics.stdev(null_k) if len(null_k) > 1 else None, 2),
                rnd(real / mean if mean else None), rnd(_pct(rk, 0.025)), rnd(_pct(rk, 0.975)),
                p05, rnd(p05 / len(members) if members else None), method, min_cpm, class_cpm]

    def lab_e(e):
        return f"CPM ≥ {class_cpm:g}" if e == "expressed" else f"CPM < {class_cpm:g}"

    out = []
    for arm in ARMS:
        for e in EXPR:
            for c in CONS:
                mem = [m for m, r in cls.items() if r["arm_type"] == arm and r["conservation"] == c and
                       (r["expressed"] == "1") == (e == "expressed")]
                out.append(row("class", f"{arm}, {c}, {lab_e(e)}", arm, c, e, mem))
    work = [m for m, r in cls.items() if r["working"] == "1"]
    rest = [m for m, r in cls.items() if r["working"] != "1"]
    # the working set is mature arms with mean CPM >= min_cpm (min_cpm 0 = all mature arms)
    if min_cpm > 0:
        out.append(row("aggregate", f"working: mature, CPM ≥ {min_cpm:g}", "mature", "all", "expressed", work))
        out.append(row("aggregate", f"rest: star arms or CPM < {min_cpm:g}", "all", "all", "all", rest))
    else:
        out.append(row("aggregate", "working: all mature arms", "mature", "all", "all", work))
        out.append(row("aggregate", "rest: star arms", "star", "all", "all", rest))
    out.append(row("aggregate", "all miRNAs", "all", "all", "all", list(cls)))
    return out


def plot(rows, prefix):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
    ARM_COLOUR = {"mature": "#0072B2", "star": "#E69F00", "all": "#444444"}
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    classes = [r for r in rows if r[0] == "class"]
    aggs = [r for r in rows if r[0] == "aggregate"]
    ordered = classes + [None] + aggs
    y = {}
    pos = 0.0
    for r in ordered:
        if r is None:
            pos += 0.6
            continue
        y[id(r)] = pos
        pos += 1
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(8.6, 4.6), sharey=True,
                                 gridspec_kw={"width_ratios": [2.1, 1], "wspace": 0.06})
    for r in classes + aggs:
        yy = y[id(r)]
        col = ARM_COLOUR[r[2]]
        if r[11] != "NA":
            ax.plot([r[12], r[13]], [yy, yy], color=col, lw=1.6, solid_capstyle="butt", zorder=2)
            ax.scatter([r[11]], [yy], s=30, color=col, edgecolor="white", linewidth=0.8, zorder=3,
                       marker="o" if r[0] == "class" else "D")
        if r[1] == "all miRNAs":  # 100 % by definition: no bar
            continue
        bx.barh(yy, 100 * r[8], height=0.62, color=col, alpha=0.85 if r[0] == "class" else 0.6, lw=0)
        bx.text(100 * r[8] + 1.2, yy, f"{100 * r[8]:.0f}%", va="center", fontsize=8, color=INK2)
    ax.axvline(1, color=INK2, lw=0.8, ls="--", zorder=1)
    labels = [f"{r[1]}  (n={r[5]})" for r in classes + aggs]
    ax.set_yticks([y[id(r)] for r in classes + aggs])
    ax.set_yticklabels(labels, color=INK)
    ax.invert_yaxis()
    vals = [v for r in classes + aggs for v in (r[12], r[13]) if v != "NA"]
    lo, hi = min(vals + [1.0]), max(vals + [1.0])
    pad = 0.08 * (hi - lo)
    ax.set_xlim(lo - pad, hi + pad)
    ax.set_xlabel("8mer targets: real / composition-matched null\n(dot: pooled ratio; line: 95% range over null networks)",
                  color=INK)
    bx.set_xlabel("share of primary-network edges (%)", color=INK)
    bx.set_xlim(0, max(100 * r[8] for r in classes + aggs if r[1] != "all miRNAs") * 1.25)
    for a in (ax, bx):
        a.grid(axis="x", color=GRID, lw=0.6, zorder=0)
        a.set_axisbelow(True)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
        a.tick_params(axis="y", length=0)
    bx.spines["left"].set_visible(False)
    ax.text(1, -0.95, "no excess", ha="center", va="bottom", fontsize=8, color=INK2)
    ax.legend(handles=[plt.Line2D([], [], color=ARM_COLOUR[k], marker="o", lw=1.6, label=k)
                       for k in ("mature", "star")] +
              [plt.Line2D([], [], color=ARM_COLOUR["all"], marker="D", lw=1.6, label="aggregate")],
              loc="lower right", frameon=False, fontsize=8, labelcolor=INK)
    fig.savefig(prefix + ".png", dpi=200, bbox_inches="tight")
    fig.savefig(prefix + ".pdf", bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True, help="null_shuffled_seed_counts.tsv")
    ap.add_argument("--controls", required=True, help="null_shuffled_seed_controls.tsv.gz")
    ap.add_argument("--classes", required=True, help="mirna_classes.tsv")
    ap.add_argument("--n", type=int, default=100, help="null networks (= NULL_N)")
    ap.add_argument("--min-cpm", type=float, default=0.0, help="working-set threshold, for labels; as mirna_classes.py")
    ap.add_argument("--class-cpm", type=float, default=10.0, help="expression split, for labels; as mirna_classes.py")
    ap.add_argument("--out", required=True)
    ap.add_argument("--plot", help="output prefix for .png and .pdf (needs matplotlib)")
    a = ap.parse_args(argv)
    rows = class_table(_tsv(a.counts), _tsv(a.controls), _tsv(a.classes), a.n, a.min_cpm, a.class_cpm)
    with open(a.out + ".tmp", "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    os.replace(a.out + ".tmp", a.out)
    if a.plot:
        plot(rows, a.plot)


if __name__ == "__main__":
    main()
