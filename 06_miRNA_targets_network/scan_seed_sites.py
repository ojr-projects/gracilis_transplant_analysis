#!/usr/bin/env python3
"""Exact scan for canonical miRNA seed sites (8mer, 7mer-m8, 7mer-A1; optional 6mer).

Targets are sense-strand sequences (3'UTR, and optionally 5'UTR / CDS). Only the given
strand is scanned. Site logic is in seedlib.py.

All target sequences of a region are joined with single 'N' separators, so each distinct
seed is found with one C-level str.find pass over the whole region; 'N' can never match a
core, the m8 base or the A1 base, so no site spans two genes.

Output (TSV, gzip if name ends .gz), one row per site:
    mirna  gene_id  region  utr_pos  utr_end  site_type  utr3_source
utr_pos/utr_end are 1-based inclusive coordinates in the region sequence (for CDS / 5'UTR
rows the column name is kept for a single schema). utr3_source is taken from the
'utr3_source=' header attribute (NA if absent).
"""
import argparse
import bisect
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import seedlib  # noqa: E402

HEADER = ["mirna", "gene_id", "region", "utr_pos", "utr_end", "site_type", "utr3_source"]


def build_concat(targets):
    """Join sequences with 'N'. Returns (S, starts) where starts[k] = offset of target k."""
    parts, starts, off = ["N"], [], 1
    for _, _, seq in targets:
        starts.append(off)
        parts.append(seq)
        parts.append("N")
        off += len(seq) + 1
    return "".join(parts), starts


def scan_region(mirnas, targets, region, include_6mer=False):
    """Yield site rows (list) for all miRNAs over one region's targets."""
    S, starts = build_concat(targets)
    by_key = {}
    for mid, mseq in mirnas:
        by_key.setdefault(seedlib.site_keys(mseq), []).append(mid)
    for (core, m8), mids in by_key.items():
        for s, e, t in seedlib.scan(S, core, m8, include_6mer):
            k = bisect.bisect_right(starts, s) - 1
            gene, src, _ = targets[k]
            pos = s - starts[k] + 1
            end = e - starts[k]
            for mid in mids:
                yield [mid, gene, region, pos, end, t, src]


def write_rows(rows, path):
    op = gzip.open if path.endswith(".gz") else open
    n = 0
    with op(path + ".tmp", "wt") as fh:
        fh.write("\t".join(HEADER) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
            n += 1
    os.replace(path + ".tmp", path)
    return n


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mirnas", required=True, help="curated mature miRNAs FASTA (stage 05)")
    ap.add_argument("--utr3", required=True, help="3'UTR FASTA, sense strand")
    ap.add_argument("--out", required=True, help="3'UTR sites table (.tsv.gz)")
    ap.add_argument("--utr5", help="optional 5'UTR FASTA (sense)")
    ap.add_argument("--cds", help="optional CDS FASTA (sense)")
    ap.add_argument("--out-other", help="sites table for 5'UTR/CDS (required if --utr5/--cds)")
    ap.add_argument("--include-6mer", action="store_true", help="also record 6mer sites (never edges)")
    a = ap.parse_args(argv)

    mirnas = seedlib.load_mirnas(a.mirnas)
    utr3 = seedlib.load_targets(a.utr3)
    n = write_rows(scan_region(mirnas, utr3, "utr3", a.include_6mer), a.out)
    print(f"[scan] {len(mirnas)} miRNAs x {len(utr3)} 3'UTRs: {n} sites -> {a.out}", file=sys.stderr)

    other = [(r, p) for r, p in (("utr5", a.utr5), ("cds", a.cds)) if p]
    if other:
        if not a.out_other:
            ap.error("--out-other is required with --utr5/--cds")

        def gen():
            for region, path in other:
                yield from scan_region(mirnas, seedlib.load_targets(path), region, a.include_6mer)

        n = write_rows(gen(), a.out_other)
        print(f"[scan] other regions {[r for r, _ in other]}: {n} sites -> {a.out_other}", file=sys.stderr)


if __name__ == "__main__":
    main()
