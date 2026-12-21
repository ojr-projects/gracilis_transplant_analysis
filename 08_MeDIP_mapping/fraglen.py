#!/usr/bin/env python3
"""Fragment length of a single-end library by strand cross-correlation.

Usage: fraglen.py BAM [MAX_SHIFT]   -> prints one TSV line (no header):
  library  fraglen  phantom  cc_frag  cc_phantom  cc_min  nsc  rsc  reads  flag

For every shift d, counts pairs (plus-strand 5' end at x, minus-strand 5' end at x + d)
on the same scaffold: up to normalisation this is the cross-correlation of the two
strand 5'-end tracks (sparse, so only read pairs are visited). Fragment length =
argmax over d >= MIN_FRAG of the 11-bp smoothed curve, reported as d + 1. The phantom
peak (at the read length) gives NSC/RSC. Duplicates, secondary and unmapped reads skipped.
flag = "weak" if RSC < 0.8 or the peak is on the search boundary; callers then fall back.
Env CC_CURVE=<path> also writes the curve.
"""
import os
import sys

import numpy as np
import pysam

MIN_FRAG = int(os.environ.get("MIN_FRAG", "80"))


def pair_hist(p, m, max_shift):
    h = np.zeros(max_shift + 1, dtype=np.int64)
    if len(p) == 0 or len(m) == 0:
        return h
    j = np.searchsorted(m, p, side="left")
    active = np.arange(len(p))
    k = 0
    while active.size and k < 5000:
        idx = j[active] + k
        ok = idx < len(m)
        active, idx = active[ok], idx[ok]
        d = m[idx] - p[active]
        ok = d <= max_shift
        active, d = active[ok], d[ok]
        if d.size:
            h += np.bincount(d, minlength=max_shift + 1)[: max_shift + 1]
        k += 1
    return h


def main():
    bam = sys.argv[1]
    max_shift = int(sys.argv[2]) if len(sys.argv) > 2 else 600
    lib = os.path.basename(bam).rsplit(".bam", 1)[0]
    plus, minus, lens = {}, {}, []
    with pysam.AlignmentFile(bam) as f:
        G = float(sum(f.lengths))
        for r in f.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            if len(lens) < 10000:
                lens.append(r.query_length)
            if r.is_reverse:
                minus.setdefault(r.reference_name, []).append(r.reference_end - 1)
            else:
                plus.setdefault(r.reference_name, []).append(r.reference_start)
    h = np.zeros(max_shift + 1)
    for c in plus:
        if c in minus:
            h += pair_hist(np.sort(np.asarray(plus[c])), np.sort(np.asarray(minus[c])), max_shift)
    npl = sum(map(len, plus.values()))
    nmi = sum(map(len, minus.values()))
    mp, mm = npl / G, nmi / G
    cc = (h / G - mp * mm) / np.sqrt(mp * (1 - mp) * mm * (1 - mm))
    s = np.convolve(cc, np.ones(11) / 11, mode="same")
    rl = int(np.median(lens)) if lens else 49
    ph_lo, ph_hi = max(rl - 10, 0), min(rl + 10, max_shift)
    phantom = ph_lo + int(np.argmax(s[ph_lo:ph_hi + 1]))
    lo = max(MIN_FRAG, ph_hi + 1)
    d = lo + int(np.argmax(s[lo:max_shift - 5]))
    cmin = float(np.min(s[lo:max_shift - 5]))
    nsc = s[d] / cmin if cmin > 0 else float("nan")
    rsc = (s[d] - cmin) / (s[phantom] - cmin) if s[phantom] > cmin else float("nan")
    flag = "ok" if (rsc >= 0.8 and lo + 2 < d < max_shift - 10) else "weak"
    print(f"{lib}\t{d + 1}\t{phantom + 1}\t{s[d]:.6g}\t{s[phantom]:.6g}\t{cmin:.6g}\t"
          f"{nsc:.4f}\t{rsc:.4f}\t{npl + nmi}\t{flag}")
    out = os.environ.get("CC_CURVE")
    if out:
        np.savetxt(out, np.column_stack([np.arange(max_shift + 1) + 1, cc, s]),
                   fmt=["%d", "%.6g", "%.6g"], delimiter="\t",
                   header="fraglen\tcc\tcc_smooth11", comments="")


if __name__ == "__main__":
    main()
