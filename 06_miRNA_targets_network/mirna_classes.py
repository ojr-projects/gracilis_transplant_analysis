#!/usr/bin/env python3
"""Arm, conservation and expression class of every curated miRNA; the working-network set.

  arm_type     'mature' or 'star', from 05_miRNA_prediction/results/mirna_info.tsv
  conservation 'conserved' if mirna_info.family_source is not NA (a seed-identical reference
               family was found), else 'novel'
  mean_cpm     mean over the libraries of counts per million, each library scaled by its total
               assigned miRNA reads (column sum of 07_miRNA_counts/results/mirna_counts.tsv)
  expressed    1 if mean_cpm >= --class-cpm (10): only the expression split of the class table
               and figure (enrichment_by_class.py)
  working      1 if arm_type == mature and mean_cpm >= --min-cpm: the working network. --min-cpm
               is 0 by default (all mature arms, decided 2026-12-21: against the composition-
               matched null the target excess follows the arm, not expression)

Fails (exit 1, clear message) unless the counts table and the info table each cover exactly
the miRNAs of mirnas.fa: a stale stage 07 (or 05) must never silently define the subset.
Standard library only.
"""
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import seedlib  # noqa: E402

COLS = ["mirna", "arm_type", "conservation", "family", "mean_cpm", "expressed", "working"]


def _same_ids(name, ids, want):
    if len(ids) != len(set(ids)):
        raise SystemExit(f"[classes] {name}: duplicate miRNA ids")
    if set(ids) != want:
        miss, extra = sorted(want - set(ids)), sorted(set(ids) - want)
        raise SystemExit(f"[classes] {name} does not cover exactly the miRNAs of mirnas.fa: "
                         f"{len(miss)} missing (e.g. {miss[:3]}), {len(extra)} extra (e.g. {extra[:3]}). "
                         f"Re-run the stage that made it on the current miRNA set.")


def mean_cpm(counts_path):
    """mirna -> mean CPM over libraries (library total = column sum of assigned miRNA reads)."""
    with open(counts_path) as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        rows = [r for r in rd if r]
    if len(header) < 2 or not rows:
        raise SystemExit(f"[classes] {counts_path}: no libraries or no rows")
    vals = [[float(x) for x in r[1:]] for r in rows]
    nlib = len(header) - 1
    if any(len(v) != nlib for v in vals):
        raise SystemExit(f"[classes] {counts_path}: ragged rows")
    tot = [sum(v[j] for v in vals) for j in range(nlib)]
    if any(t <= 0 for t in tot):
        raise SystemExit(f"[classes] {counts_path}: a library has no assigned reads")
    ids = [r[0] for r in rows]
    return ids, {m: sum(v[j] / tot[j] * 1e6 for j in range(nlib)) / nlib for m, v in zip(ids, vals)}


def classify(mirnas_fa, info_path, counts_path, min_cpm, class_cpm=None):
    """min_cpm: working-set threshold; class_cpm: expression split (default: min_cpm)."""
    if class_cpm is None:
        class_cpm = min_cpm
    want = {m for m, _ in seedlib.load_mirnas(mirnas_fa)}
    with open(info_path) as fh:
        info = list(csv.DictReader(fh, delimiter="\t"))
    _same_ids(info_path, [r["id"] for r in info], want)
    ids, cpm = mean_cpm(counts_path)
    _same_ids(counts_path, ids, want)
    out = []
    for r in sorted(info, key=lambda r: r["id"]):
        arm = r["arm_type"]
        if arm not in ("mature", "star"):
            raise SystemExit(f"[classes] {r['id']}: unexpected arm_type {arm!r}")
        cons = "novel" if r["family_source"] in ("NA", "") else "conserved"
        c = cpm[r["id"]]
        e = int(c >= class_cpm)
        out.append([r["id"], arm, cons, r["family"], round(c, 4), e, int(c >= min_cpm and arm == "mature")])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mirnas", required=True)
    ap.add_argument("--info", required=True, help="05_miRNA_prediction/results/mirna_info.tsv")
    ap.add_argument("--counts", required=True, help="07_miRNA_counts/results/mirna_counts.tsv")
    ap.add_argument("--min-cpm", type=float, default=0.0, help="working set: mature arms with mean CPM >= this")
    ap.add_argument("--class-cpm", type=float, default=10.0, help="expression split of the class table/figure")
    ap.add_argument("--out", required=True, help="per-miRNA class table")
    ap.add_argument("--out-ids", required=True, help="working-network miRNA ids, one per line")
    a = ap.parse_args(argv)
    for p in (a.mirnas, a.info, a.counts):
        if not os.path.isfile(p) or os.path.getsize(p) == 0:
            raise SystemExit(f"[classes] missing input {p}")
    rows = classify(a.mirnas, a.info, a.counts, a.min_cpm, a.class_cpm)
    with open(a.out + ".tmp", "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    os.replace(a.out + ".tmp", a.out)
    with open(a.out_ids + ".tmp", "w") as fh:
        fh.write("".join(r[0] + "\n" for r in rows if r[6]))
    os.replace(a.out_ids + ".tmp", a.out_ids)
    print(f"[classes] {len(rows)} miRNAs; mean CPM >= {a.class_cpm:g}: {sum(r[5] for r in rows)}; "
          f"working (mature, mean CPM >= {a.min_cpm:g}): {sum(r[6] for r in rows)}", file=sys.stderr)


if __name__ == "__main__":
    main()
