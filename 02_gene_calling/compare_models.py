#!/usr/bin/env python3
"""Compare a new annotation with old gene models (e.g. the 2018 MAKER GTF).

Overlap = same scaffold, same strand, at least one exonic base shared. Prints a
two-column TSV (metric, value): old/new gene and transcript counts, fraction of old
mRNAs overlapping a new gene, fraction of new genes overlapping an old gene, and
how many old genes map 1:1, are merged (several old -> one new) or split
(one old -> several new). Old models whose scaffolds are absent are counted apart.
"""

import argparse
import bisect
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annotlib import merge_intervals, overlaps_any, read_gtf  # noqa: E402


def gene_models(txs):
    g = {}
    for t in txs.values():
        r = g.setdefault(t.gid, {"chrom": t.chrom, "strand": t.strand, "exons": []})
        r["exons"] += t.exons
    for r in g.values():
        r["exons"] = merge_intervals(r["exons"], adjacent=False)
        r["start"], r["end"] = r["exons"][0][0], r["exons"][-1][1]
    return g


class Index:
    def __init__(self, models):
        by = defaultdict(list)
        for k, r in models.items():
            by[(r["chrom"], r["strand"])].append((r["start"], r["end"], k))
        self.d = {}
        for key, lst in by.items():
            lst.sort()
            self.d[key] = ([x[0] for x in lst], lst, max(e - s for s, e, _ in lst))
        self.models = models

    def hits(self, chrom, strand, exons):
        key = (chrom, strand)
        if key not in self.d:
            return set()
        starts, lst, mx = self.d[key]
        lo, hi = exons[0][0], exons[-1][1]
        i = bisect.bisect_left(starts, lo - mx - 1)
        j = bisect.bisect_right(starts, hi)
        return {k for s, e, k in lst[i:j] if s <= hi and e >= lo and overlaps_any(self.models[k]["exons"], exons)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True, help="new genes.gtf")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    old_tx = {k: t for k, t in read_gtf(a.old).items() if t.strand in "+-"}
    new_tx = read_gtf(a.new)
    old_g, new_g = gene_models(old_tx), gene_models(new_tx)
    new_chroms = {r["chrom"] for r in new_g.values()}
    inew, iold = Index(new_g), Index(old_g)

    old_coding = [t for t in old_tx.values() if t.cds] or list(old_tx.values())
    tx_hit = sum(1 for t in old_coding if inew.hits(t.chrom, t.strand, t.exons))
    old2new = {k: inew.hits(r["chrom"], r["strand"], r["exons"]) for k, r in old_g.items()}
    new2old = {k: iold.hits(r["chrom"], r["strand"], r["exons"]) for k, r in new_g.items()}
    one2one = sum(1 for k, v in old2new.items() if len(v) == 1 and len(new2old[next(iter(v))]) == 1)
    split = sum(1 for v in old2new.values() if len(v) > 1)
    merged = sum(1 for v in new2old.values() if len(v) > 1)
    rows = [
        ("old_genes", len(old_g)),
        ("old_mrnas", len(old_coding)),
        ("old_genes_on_scaffolds_without_new_genes", sum(1 for r in old_g.values() if r["chrom"] not in new_chroms)),
        ("new_genes", len(new_g)),
        ("new_transcripts", len(new_tx)),
        ("frac_old_mrnas_overlapping_new_gene", round(tx_hit / max(1, len(old_coding)), 4)),
        ("frac_old_genes_overlapping_new_gene", round(sum(1 for v in old2new.values() if v) / max(1, len(old_g)), 4)),
        ("frac_new_genes_overlapping_old_gene", round(sum(1 for v in new2old.values() if v) / max(1, len(new_g)), 4)),
        ("old_genes_one_to_one", one2one),
        ("old_genes_split_into_several_new", split),
        ("new_genes_merging_several_old", merged),
    ]
    with open(a.out + ".tmp", "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in rows:
            fh.write("%s\t%s\n" % (k, v))
    os.replace(a.out + ".tmp", a.out)
    for k, v in rows:
        print("%s\t%s" % (k, v))


if __name__ == "__main__":
    main()
