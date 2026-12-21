#!/usr/bin/env python3
"""StringTie transcripts + TransDecoder ORFs (cDNA coordinates) -> genome GTF with genes.

TransDecoder ran on `gffread -w` sequences, which are the transcript sense for '+'
and '-' transcripts and the forward genomic strand for '.' (unstranded single-exon)
transcripts. An ORF on the cDNA minus strand is accepted only for '.' transcripts
(it fixes their strand); for spliced transcripts the splice-site strand wins and
such ORFs are discarded.

Genes: coding transcripts on the same scaffold and strand whose CDS overlap
exonically are one gene (single linkage). A noncoding transcript joins a gene when
its exons overlap the CDS of exactly one gene on a compatible strand; otherwise it
is dropped. Gene IDs here are temporary; finalize_annotation.py assigns stable IDs.
"""

import argparse
import bisect
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annotlib import (flip, log, merge_intervals, open_text, overlaps_any, parse_attrs,  # noqa: E402
                      read_gtf, tx_range_to_genome, write_tx_gtf)


def read_td_cds(path):
    """{transcript: (start, end, strand, orf_type)} keeping the longest CDS per transcript."""
    best = {}
    types = {}
    with open_text(path) as fh:
        lines = fh.readlines()
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        if f[2] == "mRNA":
            a = parse_attrs(f[8])
            name = a.get("Name", "")
            for tok in ("complete", "5prime_partial", "3prime_partial", "internal"):
                if tok in name:
                    types[a.get("ID")] = tok
        if f[2] != "CDS":
            continue
        s, e = int(f[3]), int(f[4])
        parent = parse_attrs(f[8]).get("Parent", "")
        cur = best.get(f[0])
        if cur is None or e - s > cur[1] - cur[0]:
            best[f[0]] = (s, e, f[6], parent)
    return {k: (s, e, st, types.get(p, "unknown")) for k, (s, e, st, p) in best.items()}


class UF:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stringtie", required=True)
    ap.add_argument("--td-gff3", required=True, help="<tx.fa>.transdecoder.gff3")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    stx = read_gtf(a.stringtie)
    orfs = read_td_cds(a.td_gff3)
    st = defaultdict(int)
    coding = []
    for tid, (s, e, ostrand, otype) in orfs.items():
        t = stx.get(tid)
        if t is None:
            st["orf_unknown_transcript"] += 1
            continue
        orient = "-" if t.strand == "-" else "+"
        if ostrand == "-":
            if t.strand in ("+", "-") and len(t.exons) > 1:
                st["orf_antisense_to_splicing_dropped"] += 1
                continue
            gstrand = flip(orient)
        else:
            gstrand = orient
        # cDNA coordinates are in the orientation gffread wrote (orient)
        t.cds = tx_range_to_genome(t.exons, orient, s - 1, e)
        t.strand = gstrand
        t.attrs = {"orf_type": otype, "stringtie_id": tid}
        coding.append(t)
        st["orf_" + otype] += 1

    # cluster coding transcripts into genes
    uf = UF()
    by = defaultdict(list)
    for t in coding:
        by[(t.chrom, t.strand)].append(t)
        uf.find(t.tid)
    for lst in by.values():
        lst.sort(key=lambda t: t.cds[0][0])
        active = []
        for t in lst:
            active = [u for u in active if u.cds[-1][1] >= t.cds[0][0]]
            for u in active:
                if overlaps_any(u.cds, t.cds):
                    uf.union(u.tid, t.tid)
            active.append(t)
    gene_of = {}
    for t in coding:
        gene_of[t.tid] = "PG_" + uf.find(t.tid)
        t.gid = gene_of[t.tid]

    # noncoding transcripts: attach to exactly one gene by CDS overlap
    cds_by_chrom = defaultdict(list)
    for t in coding:
        cds_by_chrom[t.chrom].append(t)
    for lst in cds_by_chrom.values():
        lst.sort(key=lambda t: t.cds[0][0])
    starts = {c: [t.cds[0][0] for t in lst] for c, lst in cds_by_chrom.items()}
    maxspan = {c: max(t.cds[-1][1] - t.cds[0][0] + 1 for t in lst) for c, lst in cds_by_chrom.items()}
    noncoding = []
    for t in stx.values():
        if t.cds:
            continue
        if t.chrom not in starts:
            continue
        i = bisect.bisect_left(starts[t.chrom], t.start - maxspan[t.chrom])
        j = bisect.bisect_right(starts[t.chrom], t.end)
        hit = set()
        for u in cds_by_chrom[t.chrom][i:j]:
            if t.strand in (u.strand, ".") and overlaps_any(u.cds, t.exons):
                hit.add(u.gid)
        if len(hit) == 1:
            g = hit.pop()
            strand = next(u.strand for u in cds_by_chrom[t.chrom][i:j] if u.gid == g)
            t.gid, t.strand = g, strand
            t.attrs = {"stringtie_id": t.tid}
            noncoding.append(t)
            st["noncoding_isoform"] += 1
        elif hit:
            st["noncoding_multi_gene_dropped"] += 1

    with open(a.out + ".tmp", "w") as fh:
        for t in sorted(coding + noncoding, key=lambda t: (t.chrom, t.start, t.tid)):
            write_tx_gtf(fh, t, source="TransDecoder")
    os.replace(a.out + ".tmp", a.out)
    st["genes"] = len(set(gene_of.values()))
    st["coding_transcripts"] = len(coding)
    log("transdecoder_to_gtf: " + ", ".join("%s=%d" % kv for kv in sorted(st.items())))


if __name__ == "__main__":
    main()
