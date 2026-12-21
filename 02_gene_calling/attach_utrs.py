#!/usr/bin/env python3
"""Attach StringTie-evidence UTRs and isoforms to BRAKER3 CDS models.

Inputs: braker.gtf (CDS models, no UTRs) and the merged StringTie GTF (exons only,
strand from XS for spliced transcripts, '.' for unstranded single-exon ones).
Output: a GTF (exon + CDS, CDS includes the stop codon) for finalize_annotation.py.

Rules
- Strand always comes from the CDS. A StringTie transcript S is strand-compatible
  with a gene if S.strand is the gene strand or '.'.
- UTR donor for a BRAKER transcript T: a compatible S whose exons contain T's CDS
  chain exactly (CDS in consecutive exons, identical internal splice sites, first
  and last CDS piece inside the exon). For single-CDS-exon T the donor must also not
  overlap any other gene's CDS exonically, and all such donors must belong to one
  StringTie locus (unambiguous); otherwise T gets no UTR.
- Run-on guard: the donor's exons are clipped at the first base, walking outward
  from T's gene's CDS (3' and 5' side), that lies in ANY other gene's CDS (either
  strand), whether that base falls in a donor exon or intron. This includes a neighbour whose CDS already overlaps the gene's CDS end
  (then that side gets no UTR). Only CDS bases are obstacles, not gene spans: a gene
  nested in a host intron extends its UTRs up to the host's CDS exons, and a host
  is never clipped by a gene inside its own CDS span. Each UTR is then capped at --max-utr3 / --max-utr5 exonic bp from the
  CDS (attribute utr3_capped / utr5_capped = 1). Among several donors, those that
  overlap no other gene's CDS are preferred, then the longest transcript after
  clipping (ties: transcript id).
- Isoforms: every other compatible S whose exons overlap the CDS of exactly this one
  gene becomes an extra transcript: coding with a BRAKER CDS that fits it
  (cds_source=braker_fit); else coding with a CDS projected from a BRAKER start and
  stop codon if both lie in S's exons, the spliced length is a multiple of 3 and
  (with --genome) there is no internal stop and, if the BRAKER CDS starts with ATG,
  the projected CDS does too (cds_source=projected); else, if S is spliced, a
  noncoding isoform (transcript_biotype=noncoding_isoform). Single-exon StringTie
  fragments that hold no complete CDS are not kept as noncoding isoforms (they would
  mask introns in elements.saf and extend gene spans). Identical structures are dropped.
- 3'UTR inference for genes with no evidence is done by finalize_annotation.py, which
  knows the final gene set.
"""

import argparse
import bisect
import os
import sys
from collections import OrderedDict, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annotlib import (STOPS, Genome, ObstacleIndex, Tx, cds_fits, clip_intervals, log,  # noqa: E402
                      merge_intervals, read_gtf, total_len, translate, write_tx_gtf)

BIG = 1 << 62


class CdsIndex:
    """Which genes have CDS segments overlapping a set of exons."""

    def __init__(self, genes):
        by = defaultdict(list)
        for g in genes.values():
            for s, e in g["cds_union"]:
                by[g["chrom"]].append((s, e, g["gid"]))
        self.idx = {}
        for c, lst in by.items():
            lst.sort()
            self.idx[c] = ([x[0] for x in lst], lst, max(e - s + 1 for s, e, _ in lst))

    def genes_hit(self, chrom, exons):
        if chrom not in self.idx:
            return set()
        starts, lst, maxlen = self.idx[chrom]
        hit = set()
        for qs, qe in exons:
            i = bisect.bisect_left(starts, qs - maxlen)
            j = bisect.bisect_right(starts, qe)
            for s, e, gid in lst[i:j]:
                if s <= qe and e >= qs:
                    hit.add(gid)
        return hit


def cap_side(exons, boundary, direction, maxlen):
    """Cap exonic length beyond `boundary` (direction +1: > boundary, -1: < boundary)."""
    if direction > 0:
        pieces = clip_intervals(exons, boundary + 1, BIG)
    else:
        pieces = list(reversed(clip_intervals(exons, -BIG, boundary - 1)))
    acc = 0
    for s, e in pieces:
        L = e - s + 1
        if acc + L > maxlen:
            rem = maxlen - acc
            if direction > 0:
                return clip_intervals(exons, -BIG, s + rem - 1), True
            return clip_intervals(exons, e - rem + 1, BIG), True
        acc += L
    return list(exons), False


def extend(exons, cds, strand, lo, hi, max5, max3):
    ex = clip_intervals(exons, lo, hi)
    cs, ce = cds[0][0], cds[-1][1]
    if strand == "+":
        ex, c3 = cap_side(ex, ce, +1, max3)
        ex, c5 = cap_side(ex, cs, -1, max5)
    else:
        ex, c3 = cap_side(ex, cs, -1, max3)
        ex, c5 = cap_side(ex, ce, +1, max5)
    return ex, c5, c3


def project_cds(s_exons, t, genome):
    """CDS on s_exons between T's start and stop codon, or None.

    A 5'-partial parent CDS (GTF phase 1 or 2) is never projected: its first base is not a codon
    start, so the frame on another exon chain cannot be checked from offset 0."""
    if t.phase5:
        return None
    lo, hi = t.cds[0][0], t.cds[-1][1]
    if not any(a <= lo <= b for a, b in s_exons) or not any(a <= hi <= b for a, b in s_exons):
        return None
    cds = clip_intervals(s_exons, lo, hi)
    if total_len(cds) % 3:
        return None
    if genome is None:
        return None
    seq = genome.spliced(t.chrom, cds, t.strand)
    prot = translate(seq)
    if seq[-3:] not in STOPS or "*" in prot[:-1]:
        return None
    # an intact start codon is required whenever the parent BRAKER CDS has one
    if genome.spliced(t.chrom, t.cds, t.strand)[:3] == "ATG" and seq[:3] != "ATG":
        return None
    return cds


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--braker", required=True, help="braker.gtf")
    ap.add_argument("--stringtie", required=True, help="merged StringTie GTF")
    ap.add_argument("--genome", help="genome FASTA; enables projected-CDS isoforms")
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", help="TSV of counts")
    ap.add_argument("--max-utr3", type=int, default=5000)
    ap.add_argument("--max-utr5", type=int, default=5000)
    a = ap.parse_args(argv)

    genome = Genome(a.genome) if a.genome else None
    btx = read_gtf(a.braker)
    stx = read_gtf(a.stringtie)
    log("BRAKER transcripts: %d; StringTie transcripts: %d" % (len(btx), len(stx)))
    st = defaultdict(int)

    genes = OrderedDict()
    for t in btx.values():
        if not t.cds or t.strand not in ("+", "-"):
            st["braker_tx_without_cds_or_strand"] += 1
            continue
        g = genes.setdefault(t.gid, {"gid": t.gid, "chrom": t.chrom, "strand": t.strand, "txs": []})
        if g["chrom"] != t.chrom or g["strand"] != t.strand:
            st["braker_tx_inconsistent_gene_dropped"] += 1
            continue
        g["txs"].append(t)
    for g in genes.values():
        g["cds_union"] = merge_intervals([iv for t in g["txs"] for iv in t.cds], adjacent=False)
        g["cs"], g["ce"] = g["cds_union"][0][0], g["cds_union"][-1][1]
    cidx = CdsIndex(genes)
    obst = ObstacleIndex((g["chrom"], s, e, g["gid"]) for g in genes.values() for s, e in g["cds_union"])
    for g in genes.values():
        p = obst.last_hit_before(g["chrom"], g["cs"], exclude=g["gid"])
        n = obst.first_hit_after(g["chrom"], g["ce"], exclude=g["gid"])
        g["lo"] = (p + 1) if p is not None else 1
        g["hi"] = (n - 1) if n is not None else BIG
        g["donors"] = []

    # StringTie transcripts -> genes whose CDS they overlap exonically
    for s in stx.values():
        hits = cidx.genes_hit(s.chrom, s.exons)
        if not hits:
            st["stringtie_tx_no_cds_overlap"] += 1
            continue
        if len(hits) > 1:
            st["stringtie_tx_multi_gene"] += 1
        for gid in hits:
            g = genes[gid]
            if s.strand in (g["strand"], "."):
                g["donors"].append((s, len(hits) == 1))

    out = open(a.out + ".tmp", "w")
    for g in genes.values():
        strand = g["strand"]
        used = set()
        seen = set()
        out_txs = []
        for t in sorted(g["txs"], key=lambda x: x.tid):
            single = len(t.cds) == 1
            fits = [(s, alone) for s, alone in g["donors"] if cds_fits(s.exons, t.cds)]
            if single:
                fits = [(s, alone) for s, alone in fits if alone]
                if len({s.gid for s, _ in fits}) > 1:
                    st["single_exon_ambiguous"] += 1
                    used.update(s.tid for s, _ in fits)  # not re-used as isoforms either
                    fits = []
            best = None
            for s, alone in fits:
                ex, c5, c3 = extend(s.exons, t.cds, strand, g["lo"], g["hi"], a.max_utr5, a.max_utr3)
                key = (not alone, -total_len(ex), s.tid)
                if best is None or key < best[0]:
                    best = (key, s, ex, c5, c3)
            nt = Tx(t.tid, g["gid"], t.chrom, strand, t.exons, t.cds,
                    {"isoform_source": "braker", "cds_source": "braker"}, t.phase5)
            if best:
                _, s, ex, c5, c3 = best
                used.add(s.tid)
                nt.exons = ex
                nt.attrs.update({"utr_donor": s.tid, "utr5_capped": int(c5), "utr3_capped": int(c3)})
                st["braker_tx_with_donor"] += 1
                st["utr3_capped"] += c3
                st["utr5_capped"] += c5
            else:
                st["braker_tx_without_donor"] += 1
            nt.attrs["has_utr5"] = int(bool(nt.utr5()))
            nt.attrs["has_utr3"] = int(bool(nt.utr3()))
            sig = (tuple(nt.exons), tuple(nt.cds))
            if sig in seen:
                continue
            seen.add(sig)
            out_txs.append(nt)

        k = 0
        for s, alone in sorted(g["donors"], key=lambda x: x[0].tid):
            if not alone or s.tid in used:
                continue
            fit = [t for t in g["txs"] if cds_fits(s.exons, t.cds)]
            if fit:
                t = max(fit, key=lambda x: (x.cds_len(), x.tid))
                cds, src, ph = t.cds, "braker_fit", t.phase5   # same CDS, so same 5' phase
            else:
                cds, src, ph = None, None, 0
                for t in sorted(g["txs"], key=lambda x: (-x.cds_len(), x.tid)):
                    cds = project_cds(s.exons, t, genome)
                    if cds:
                        src = "projected"
                        break
            if cds:
                ex, c5, c3 = extend(s.exons, cds, strand, g["lo"], g["hi"], a.max_utr5, a.max_utr3)
                attrs = {"isoform_source": "stringtie", "cds_source": src, "utr_donor": s.tid,
                         "utr5_capped": int(c5), "utr3_capped": int(c3)}
            else:
                if len(s.exons) < 2:
                    st["isoform_noncoding_single_exon_dropped"] += 1
                    continue
                ex = clip_intervals(s.exons, g["lo"], g["hi"])
                cds = []
                src = "noncoding"
                attrs = {"isoform_source": "stringtie", "transcript_biotype": "noncoding_isoform",
                         "utr_donor": s.tid}
            if not ex:
                continue
            sig = (tuple(ex), tuple(cds))
            if sig in seen:
                st["isoform_duplicate_dropped"] += 1
                continue
            seen.add(sig)
            k += 1
            out_txs.append(Tx("%s.st%d" % (g["gid"], k), g["gid"], g["chrom"], strand, ex, cds, attrs,
                              ph if src == "braker_fit" else 0))
            st["isoform_" + src] += 1
        for t in out_txs:
            write_tx_gtf(out, t, source="attach_utrs")
        st["genes"] += 1
        st["transcripts_out"] += len(out_txs)
    out.close()
    os.replace(a.out + ".tmp", a.out)
    log("attach_utrs: " + ", ".join("%s=%d" % kv for kv in sorted(st.items())))
    if a.stats:
        with open(a.stats + ".tmp", "w") as fh:
            fh.write("metric\tvalue\n")
            for kv in sorted(st.items()):
                fh.write("%s\t%d\n" % kv)
        os.replace(a.stats + ".tmp", a.stats)


if __name__ == "__main__":
    main()
