#!/usr/bin/env python3
"""Fragment length of a single-end library by strand cross-correlation.

Usage: fraglen.py BAM [MAX_SHIFT]   -> prints one TSV line (no header):
  library  fraglen  phantom  cc_frag  cc_phantom  cc_min  nsc  rsc  reads  flag  peak_z  prom_z

Reads used: mapped, primary, not duplicate-marked, MAPQ >= MIN_MAPQ (default 10; applied
here too, so the script is safe on BAMs that were not pre-filtered).

For every shift d = 0..MAX_SHIFT (default 1500, as phantompeakqualtools), counts pairs
(plus-strand 5' end at x, minus-strand 5' end at x + d) on the same scaffold: up to
normalisation this is the cross-correlation of the two binary strand 5'-end tracks (sparse,
so only read pairs are visited; exact, every pair within MAX_SHIFT is counted). The binary
track assumption holds after duplicate marking (<= 1 read per strand per 5' position); with
duplicates the numerator counts every pair and the scale is only approximate. The curve is
smoothed with an 11-bp running mean.

  phantom  = argmax of the smoothed curve within read length +- 10 bp (reported as d + 1)
  fraglen  = argmax over d in [max(MIN_FRAG, phantom window + 1), SEARCH_MAX] (default
             80..600 bp; reported as d + 1)
  cc_min   = background: minimum of the smoothed curve over the far range
             [BG_FROM, MAX_SHIFT - 5] (default 1000..1495 bp). MeDIP enrichment is broad
             (hundreds of bp to kb), so a minimum taken within ~600 bp is still inside the
             enrichment and biases NSC/RSC low; phantompeakqualtools likewise takes the
             minimum over shifts out to 1500 bp.
  NSC = cc_frag / cc_min (inf if cc_min <= 0 < cc_frag);  RSC = (cc_frag - cc_min) / (cc_phantom - cc_min)   (both reported)

flag "ok" (estimate usable) when ALL of:
  1. the peak is a clear local maximum: not within 10 bp of either end of the search window
     (a curve that just decays away from the phantom peak puts its argmax on the lower edge);
  2. prominence (topographic: peak minus the higher of the lowest points of the curve on its
     left and on its right within the search window) >= MIN_PROM (default 0.10) of the peak
     height above background AND >= MIN_PROM_Z (default 8) noise SDs (prom_z; noise as in 4),
     so a noise wiggle on a flat plateau (broad enrichment, no fragment-scale structure)
     does not count as a peak: the maximum of pure noise over a 500-bp window of the
     11-bp-smoothed curve is ~3-5 SDs above its minimum;
  3. NSC >= MIN_NSC (default 1.02): the peak stands above the far background at all;
  4. peak_z >= MIN_Z (default 5): peak height above the mean of the far-range curve, in
     units of the curve's noise there (SD of the far-range smoothed curve around a straight
     line fit). Needed because the correlation is centred: with little residual far-range
     correlation cc_min is ~0 or negative and NSC is unstable/inf, and pure noise (uniform
     reads) can otherwise give an interior "peak".
RSC is NOT a gate. The usual RSC >= 0.8 rule is calibrated on sharp transcription-factor
ChIP; for broad MeDIP enrichment the read-length (phantom) peak often dominates even when a
real fragment peak is present. Otherwise flag "weak" and callers fall back (run.sh: 200 bp).
Env CC_CURVE=<path> writes the full curve (fraglen, cc, cc_smooth11) so a human can look.
Exit 1 with a message if either strand has no usable reads.
"""
import os
import sys

import numpy as np
import pysam

MIN_FRAG = int(os.environ.get("MIN_FRAG", "80"))
SEARCH_MAX = int(os.environ.get("SEARCH_MAX", "600"))
BG_FROM = int(os.environ.get("BG_FROM", "1000"))
MIN_NSC = float(os.environ.get("MIN_NSC", "1.02"))
MIN_PROM = float(os.environ.get("MIN_PROM", "0.10"))
MIN_MAPQ = int(os.environ.get("MIN_MAPQ", "10"))
MIN_Z = float(os.environ.get("MIN_Z", "5"))
MIN_PROM_Z = float(os.environ.get("MIN_PROM_Z", "8"))


def pair_hist(p, m, max_shift):
    """h[d] = #{(i, j): m[j] - p[i] == d}, 0 <= d <= max_shift; p and m sorted."""
    h = np.zeros(max_shift + 1, dtype=np.int64)
    if len(p) == 0 or len(m) == 0:
        return h
    j = np.searchsorted(m, p, side="left")
    active = np.arange(len(p))
    k = 0
    while active.size:   # k-th minus read at or after each plus read; stops once all exceed max_shift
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


def estimate(h, G, npl, nmi, rl, max_shift):
    mp, mm = npl / G, nmi / G
    cc = (h / G - mp * mm) / np.sqrt(mp * (1 - mp) * mm * (1 - mm))
    s = np.convolve(cc, np.ones(11) / 11, mode="same")
    ph_lo, ph_hi = max(rl - 10, 0), min(rl + 10, max_shift)
    phantom = ph_lo + int(np.argmax(s[ph_lo:ph_hi + 1]))
    lo = max(MIN_FRAG, ph_hi + 1)
    hi = min(SEARCH_MAX, max_shift - 5)
    d = lo + int(np.argmax(s[lo:hi]))
    bg_lo = min(BG_FROM, max_shift - 6)
    cmin = float(np.min(s[bg_lo:max_shift - 5]))
    # background at or below zero (no residual correlation far out) with a positive peak:
    # NSC is unbounded (inf); NSC is undefined (nan, never "ok") if the peak is not positive
    nsc = s[d] / cmin if cmin > 0 else (float("inf") if s[d] > 0 else float("nan"))
    rsc = (s[d] - cmin) / (s[phantom] - cmin) if s[phantom] > cmin else float("nan")
    interior = lo + 10 <= d <= hi - 10
    height = s[d] - cmin
    prom_abs = s[d] - max(float(np.min(s[lo:d + 1])), float(np.min(s[d:hi])))
    prom = prom_abs / height if height > 0 else 0.0
    bg = s[bg_lo:max_shift - 5]
    x = np.arange(bg.size)
    noise = float(np.std(bg - np.polyval(np.polyfit(x, bg, 1), x)))
    z = (s[d] - float(bg.mean())) / noise if noise > 0 else float("inf")
    prom_z = prom_abs / noise if noise > 0 else float("inf")
    ok = (interior and prom >= MIN_PROM and prom_z >= MIN_PROM_Z
          and nsc >= MIN_NSC and z >= MIN_Z)   # nan compares False
    return cc, s, d, phantom, cmin, nsc, rsc, z, prom_z, ("ok" if ok else "weak")


def main():
    bam = sys.argv[1]
    max_shift = int(sys.argv[2]) if len(sys.argv) > 2 else 1500
    if max_shift < SEARCH_MAX + 20:
        sys.exit(f"fraglen.py: MAX_SHIFT {max_shift} must exceed SEARCH_MAX {SEARCH_MAX} + 20")
    lib = os.path.basename(bam).rsplit(".bam", 1)[0]
    plus, minus, lens = {}, {}, []
    with pysam.AlignmentFile(bam) as f:
        G = float(sum(f.lengths))
        for r in f.fetch(until_eof=True):
            if (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate
                    or r.mapping_quality < MIN_MAPQ):
                continue
            if len(lens) < 10000:
                lens.append(r.query_length)
            if r.is_reverse:
                minus.setdefault(r.reference_name, []).append(r.reference_end - 1)
            else:
                plus.setdefault(r.reference_name, []).append(r.reference_start)
    npl = sum(map(len, plus.values()))
    nmi = sum(map(len, minus.values()))
    if npl == 0 or nmi == 0:
        sys.exit(f"fraglen.py: {bam}: no usable reads on the {'plus' if npl == 0 else 'minus'} strand "
                 f"(plus {npl}, minus {nmi}; MAPQ >= {MIN_MAPQ}, non-duplicate, primary)")
    h = np.zeros(max_shift + 1)
    for c in plus:
        if c in minus:
            h += pair_hist(np.sort(np.asarray(plus[c])), np.sort(np.asarray(minus[c])), max_shift)
    rl = int(np.median(lens))
    cc, s, d, phantom, cmin, nsc, rsc, z, prom_z, flag = estimate(h, G, npl, nmi, rl, max_shift)
    print(f"{lib}\t{d + 1}\t{phantom + 1}\t{s[d]:.6g}\t{s[phantom]:.6g}\t{cmin:.6g}\t"
          f"{nsc:.4f}\t{rsc:.4f}\t{npl + nmi}\t{flag}\t{z:.2f}\t{prom_z:.2f}")
    out = os.environ.get("CC_CURVE")
    if out:
        np.savetxt(out, np.column_stack([np.arange(max_shift + 1) + 1, cc, s]),
                   fmt=["%d", "%.6g", "%.6g"], delimiter="\t",
                   header="fraglen\tcc\tcc_smooth11", comments="")


if __name__ == "__main__":
    main()
