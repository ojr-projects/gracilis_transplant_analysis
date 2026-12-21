#!/usr/bin/env python3
"""Compare two miRDeep2 result.csv files (split vs unsplit run) by precursor locus.

Provisional ids are numbered by a genome-wide excision counter, so they differ between runs;
candidates are matched on (scaffold, strand) with precursor-coordinate overlap
(reciprocal overlap >= --min-overlap, best overlap wins, one-to-one).
Reports, for all candidates and for score >= each --cutoffs value: counts in each run,
matched, only-in-A, only-in-B, Jaccard; for matched pairs: score Pearson/Spearman, mean
|delta score|, identical mature sequence fraction. Writes a per-candidate TSV if --out-tsv.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curate import parse_result_csv  # noqa: E402


def load(path):
    cands, _, _ = parse_result_csv(path)
    return [c for c in cands if c["chrom"] != "NA"]


def match(A, B, min_ov):
    idx = {}
    for j, b in enumerate(B):
        idx.setdefault((b["chrom"], b["strand"]), []).append(j)
    pairs = []
    for i, a in enumerate(A):
        for j in idx.get((a["chrom"], a["strand"]), []):
            b = B[j]
            ov = min(a["pend"], b["pend"]) - max(a["pstart"], b["pstart"]) + 1
            if ov <= 0:
                continue
            r = min(ov / (a["pend"] - a["pstart"] + 1), ov / (b["pend"] - b["pstart"] + 1))
            if r >= min_ov:
                pairs.append((r, i, j))
    pairs.sort(key=lambda t: -t[0])
    ua, ub, m = set(), set(), {}
    for r, i, j in pairs:
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            m[i] = j
    return m


def pearson(x, y):
    n = len(x)
    if n < 2:
        return float("nan")
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sx = sum((a - mx) ** 2 for a in x) ** 0.5
    sy = sum((b - my) ** 2 for b in y) ** 0.5
    return sxy / (sx * sy) if sx and sy else float("nan")


def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--a", required=True, help="result.csv A (e.g. split)")
    ap.add_argument("--b", required=True, help="result.csv B (e.g. unsplit reference)")
    ap.add_argument("--min-overlap", type=float, default=0.5)
    ap.add_argument("--cutoffs", type=float, nargs="*", default=[0, 1, 4, 10])
    ap.add_argument("--out-tsv")
    a = ap.parse_args(argv)
    A, B = load(a.a), load(a.b)
    m = match(A, B, a.min_overlap)
    print("subset\tn_A\tn_B\tmatched\tonly_A\tonly_B\tjaccard\tpearson_score\tspearman_score"
          "\tmean_abs_dscore\tsame_mature_frac")
    for cut in [None] + list(a.cutoffs):
        ina = {i for i, c in enumerate(A) if cut is None or c["score"] >= cut}
        inb = {j for j, c in enumerate(B) if cut is None or c["score"] >= cut}
        # a pair counts as matched in the subset if either member passes (avoid threshold-edge loss)
        mp = [(i, j) for i, j in m.items() if i in ina or j in inb]
        both = [(i, j) for i, j in m.items() if i in ina and j in inb]
        oa = len(ina - {i for i, _ in mp})
        ob = len(inb - {j for _, j in mp})
        union = len(both) + (len(ina) - len(both)) + (len(inb) - len(both))
        x = [A[i]["score"] for i, _ in mp]
        y = [B[j]["score"] for _, j in mp]
        mad = sum(abs(p - q) for p, q in zip(x, y)) / len(x) if x else float("nan")
        same = sum(A[i]["mature"] == B[j]["mature"] for i, j in mp) / len(mp) if mp else float("nan")
        label = "all" if cut is None else f"score>={cut:g}"
        print(f"{label}\t{len(ina)}\t{len(inb)}\t{len(both)}\t{oa}\t{ob}\t"
              f"{(len(both) / union if union else float('nan')):.3f}\t{pearson(x, y):.3f}\t"
              f"{pearson(ranks(x), ranks(y)) if len(x) > 1 else float('nan'):.3f}\t{mad:.3f}\t{same:.3f}")
    if a.out_tsv:
        inv = {j: i for i, j in m.items()}
        with open(a.out_tsv, "w") as fh:
            fh.write("id_A\tid_B\tsection_A\tsection_B\tcoord_A\tcoord_B\tscore_A\tscore_B\tmature_A\tmature_B\n")
            for i, c in enumerate(A):
                j = m.get(i)
                d = B[j] if j is not None else None
                fh.write("\t".join(str(v) for v in (
                    c["id"], d["id"] if d else "-", c["section"], d["section"] if d else "-", c["coord"],
                    d["coord"] if d else "-", c["score"], d["score"] if d else "-", c["mature"],
                    d["mature"] if d else "-")) + "\n")
            for j, d in enumerate(B):
                if j not in inv:
                    fh.write("\t".join(str(v) for v in (
                        "-", d["id"], "-", d["section"], "-", d["coord"], "-", d["score"], "-", d["mature"])) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
