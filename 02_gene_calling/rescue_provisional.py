#!/usr/bin/env python3
"""Rescue provisional genes that the BRAKER3-based models miss, and check ID stability.

Two subcommands, both run by finalize_braker.sh (RESCUE=1, the default):

  select  final_models.gtf (BRAKER3 + StringTie UTRs, from attach_utrs.py) + the provisional
          annotation's genes.gtf (StringTie + TransDecoder, AgraP ids) -> one GTF holding every
          BRAKER-based transcript unchanged, followed by the transcripts of the rescued
          provisional genes, tagged `id_block "2"` so that finalize_annotation.py numbers them
          after all BRAKER-based genes (no existing AgraG id moves).
  verify  the BRAKER-only annotation directory (final_braker_only) against the rescued one
          (final): dies unless every BRAKER-based gene keeps its id with byte-identical
          genes.gtf lines (gene, transcripts, exons, CDS, codons, UTRs), tx2gene rows,
          protein and CDS sequence, and the rescued genes take exactly the next ids. Writes
          results/rescued_genes.tsv (new AgraG id -> provisional AgraP id).

Rescue rule for a provisional gene P (spans and exons over all transcripts of a gene):
  (a) P's gene span overlaps no BRAKER-based gene span on the same strand, and
  (b) no exon of P overlaps an exon of a BRAKER-based gene on the opposite strand (the
      RNA-seq is unstranded, so such reads would be ambiguous for the existing gene).
A provisional gene with unknown strand ('.') is tested against both strands for (a) and (b)
(finalize_annotation.py gives every provisional gene its CDS strand, so none are expected).
Rescued genes keep all their provisional transcripts (coding and noncoding) with their
evidence UTRs; the CDS strand and the CDS (with its stop codon) are taken as they are.
"""

import argparse
import bisect
import os
import sys
from collections import OrderedDict, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annotlib import log, merge_intervals, read_gtf, write_tx_gtf  # noqa: E402

DROP_ATTRS = ("representative", "transcript_biotype", "orig_transcript_id", "id_block")


class SpanIndex:
    """Intervals per (chrom, strand); any_overlap(chrom, strand, s, e)."""

    def __init__(self, items):
        by = defaultdict(list)
        for c, strand, s, e in items:
            by[(c, strand)].append((s, e))
        self.idx = {}
        for k, lst in by.items():
            lst.sort()
            self.idx[k] = ([x[0] for x in lst], lst, max(e - s + 1 for s, e in lst))

    def any_overlap(self, chrom, strand, s, e):
        if (chrom, strand) not in self.idx:
            return False
        starts, lst, maxlen = self.idx[(chrom, strand)]
        i = bisect.bisect_left(starts, s - maxlen)
        j = bisect.bisect_right(starts, e)
        return any(a <= e and b >= s for a, b in lst[i:j])


def genes_of(txs):
    """{gene_id: dict(chrom, strand, start, end, exons, txs)} in input order."""
    g = OrderedDict()
    for t in txs.values():
        d = g.setdefault(t.gid, {"chrom": t.chrom, "strands": set(), "txs": []})
        d["txs"].append(t)
        d["strands"].add(t.strand)
    for d in g.values():
        st = d["strands"] - {"."}
        d["strand"] = st.pop() if len(st) == 1 else "."
        d["start"] = min(t.start for t in d["txs"])
        d["end"] = max(t.end for t in d["txs"])
        d["exons"] = merge_intervals([iv for t in d["txs"] for iv in t.exons], adjacent=False)
    return g


def select(final_txs, prov_txs):
    """Return (rescued provisional gene ids in input order, stats dict)."""
    fg = genes_of(final_txs)
    pg = genes_of(prov_txs)
    spans = SpanIndex((d["chrom"], d["strand"], d["start"], d["end"]) for d in fg.values())
    exons = SpanIndex((d["chrom"], d["strand"], s, e) for d in fg.values() for s, e in d["exons"])
    st = OrderedDict([("provisional_genes", len(pg)), ("provisional_genes_strand_unknown", 0),
                      ("excluded_a_same_strand_span_overlap", 0), ("pass_a", 0),
                      ("excluded_b_opposite_strand_exon_overlap", 0), ("rescued_genes", 0),
                      ("rescued_transcripts", 0), ("rescued_transcripts_noncoding", 0),
                      ("braker_based_genes", len(fg))])
    keep = []
    for gid, d in pg.items():
        if d["strand"] == ".":
            st["provisional_genes_strand_unknown"] += 1
            same, opp = ("+", "-"), ("+", "-")
        else:
            same, opp = (d["strand"],), ("-" if d["strand"] == "+" else "+",)
        if any(spans.any_overlap(d["chrom"], s, d["start"], d["end"]) for s in same):
            st["excluded_a_same_strand_span_overlap"] += 1
            continue
        st["pass_a"] += 1
        if any(exons.any_overlap(d["chrom"], s, a, b) for s in opp for a, b in d["exons"]):
            st["excluded_b_opposite_strand_exon_overlap"] += 1
            continue
        st["rescued_genes"] += 1
        st["rescued_transcripts"] += len(d["txs"])
        st["rescued_transcripts_noncoding"] += sum(1 for t in d["txs"] if not t.cds)
        keep.append(gid)
    return keep, pg, st


def cmd_select(a):
    ftx = read_gtf(a.final_models)
    ptx = read_gtf(a.provisional)
    clash = set(ftx) & set(ptx)
    if clash:
        sys.exit("ERROR: %d transcript ids occur in both inputs, e.g. %s" % (len(clash), sorted(clash)[0]))
    keep, pg, st = select(ftx, ptx)
    if set(keep) & {t.gid for t in ftx.values()}:
        sys.exit("ERROR: a rescued gene id is also a BRAKER-based gene id")
    tmp = a.out + ".tmp"
    with open(tmp, "w") as out, open(a.final_models) as fin:
        for line in fin:          # BRAKER-based models byte for byte
            out.write(line)
        for gid in keep:
            for t in pg[gid]["txs"]:
                t.attrs = {k: v for k, v in t.attrs.items() if k not in DROP_ATTRS}
                t.attrs["id_block"] = "2"
                t.attrs["rescued_from"] = gid
                write_tx_gtf(out, t, source="rescue_provisional")
    os.replace(tmp, a.out)
    with open(a.stats + ".tmp", "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in st.items():
            fh.write("%s\t%d\n" % (k, v))
    os.replace(a.stats + ".tmp", a.stats)
    log("rescue select: " + ", ".join("%s=%d" % kv for kv in st.items()))


# --------------------------------------------------------------------------- verify

def gtf_by_gene(path):
    d = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            i = line.find('gene_id "')
            if i < 0:
                continue
            gid = line[i + 9:line.index('"', i + 9)]
            d[gid].append(line)
    return d


def fasta(path):
    d = OrderedDict()
    name = None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                d[name] = [line]
            else:
                d[name].append(line)
    return {k: "".join(v) for k, v in d.items()}


def tsv_rows(path, key=0):
    with open(path) as fh:
        head = fh.readline()
        return head, OrderedDict((l.split("\t")[key], l) for l in fh)


def gene_numbers(ids, prefix):
    return [int(g[len(prefix):]) for g in ids]


def cmd_verify(a):
    errs = []
    B, F = a.before, a.after
    bg, fg = gtf_by_gene(os.path.join(B, "genes.gtf")), gtf_by_gene(os.path.join(F, "genes.gtf"))
    _, binfo = tsv_rows(os.path.join(B, "gene_info.tsv"))
    _, finfo = tsv_rows(os.path.join(F, "gene_info.tsv"))
    _, bt2g = tsv_rows(os.path.join(B, "tx2gene.tsv"))
    _, ft2g = tsv_rows(os.path.join(F, "tx2gene.tsv"))
    n_lines = n_cols = 0
    for gid in binfo:
        if bg.get(gid) != fg.get(gid):
            errs.append("genes.gtf lines differ for %s" % gid)
        n_lines += len(bg.get(gid, []))
        # gene_info: all columns except utr3_source (an inferred window may be clipped by a
        # rescued neighbour's exon; reported below, not an id/model change)
        b, f = binfo[gid].rstrip("\n").split("\t"), finfo.get(gid, "").rstrip("\n").split("\t")
        if b[:9] != f[:9]:
            errs.append("gene_info differs for %s" % gid)
        n_cols += 1
    for tid, row in bt2g.items():
        if ft2g.get(tid) != row:
            errs.append("tx2gene differs for %s" % tid)
    for fa in ("proteins.faa", "cds.fa"):
        b, f = fasta(os.path.join(B, fa)), fasta(os.path.join(F, fa))
        for gid, rec in b.items():
            if f.get(gid) != rec:
                errs.append("%s record differs for %s" % (fa, gid))
    bt = fasta(os.path.join(B, "transcripts.fa"))
    ft = fasta(os.path.join(F, "transcripts.fa"))
    for tid, rec in bt.items():
        if ft.get(tid) != rec:
            errs.append("transcripts.fa record differs for %s" % tid)
    new = [g for g in finfo if g not in binfo]
    nb = gene_numbers(binfo, a.prefix)
    nn = gene_numbers(new, a.prefix)
    if nb != list(range(1, len(nb) + 1)):
        errs.append("BRAKER-only ids are not 1..%d" % len(nb))
    if nn != list(range(len(nb) + 1, len(nb) + len(nn) + 1)):
        errs.append("rescued ids are not %d..%d in file order" % (len(nb) + 1, len(nb) + len(nn)))
    # rescued genes: provisional id from the gene line, source column
    rows = []
    for gid in new:
        gl = [l for l in fg[gid] if l.split("\t")[2] == "gene"][0].split("\t")
        attrs = gl[8]
        i = attrs.find('orig_gene_id "')
        old = attrs[i + 14:attrs.index('"', i + 14)]
        if gl[1] != a.rescue_source:
            errs.append("%s has source %s, expected %s" % (gid, gl[1], a.rescue_source))
        info = finfo[gid].rstrip("\n").split("\t")
        rows.append([gid, old] + info[1:8])
    if len(rows) != a.expect_rescued:
        errs.append("%d rescued genes in the annotation, rescue select reported %d" % (len(rows), a.expect_rescued))
    if len({r[1] for r in rows}) != len(rows):
        errs.append("a provisional gene was rescued twice")
    utr3_changed = sum(1 for g in binfo if binfo[g].split("\t")[9] != finfo[g].split("\t")[9])
    b3 = os.path.join(B, "features", "utr3.bed")
    f3 = os.path.join(F, "features", "utr3.bed")
    def bed_by_gene(p):
        d = defaultdict(list)
        for l in open(p):
            d[l.split("\t")[3]].append(l)
        return d
    bb, fb = bed_by_gene(b3), bed_by_gene(f3)
    utr3_win_changed = sum(1 for g in binfo if bb.get(g) != fb.get(g))
    if errs:
        for e in errs[:20]:
            log("VERIFY FAIL: " + e)
        sys.exit("ERROR: id-stability check failed (%d problems)" % len(errs))
    with open(a.table + ".tmp", "w") as fh:
        fh.write("gene_id\tprovisional_gene_id\tchrom\tstart\tend\tstrand\trep_transcript\t"
                 "n_transcripts\tcds_len\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    os.replace(a.table + ".tmp", a.table)
    res = OrderedDict([("check_braker_genes_compared", len(binfo)),
                       ("check_braker_transcripts_compared", len(bt2g)),
                       ("check_braker_gtf_lines_identical", n_lines),
                       ("check_braker_proteins_identical", len(fasta(os.path.join(B, "proteins.faa")))),
                       ("check_rescued_ids_first", nn[0] if nn else 0),
                       ("check_rescued_ids_last", nn[-1] if nn else 0),
                       ("braker_genes_utr3_source_changed", utr3_changed),
                       ("braker_genes_utr3_window_changed", utr3_win_changed),
                       ("final_genes", len(finfo)), ("final_transcripts", len(ft2g))])
    if a.stats:
        with open(a.stats, "a") as fh:
            for k, v in res.items():
                fh.write("%s\t%d\n" % (k, v))
    log("rescue verify PASSED: " + ", ".join("%s=%d" % kv for kv in res.items()))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("select")
    s.add_argument("--final-models", required=True, help="attach_utrs.py output (final_models.gtf)")
    s.add_argument("--provisional", required=True, help="provisional annotation genes.gtf (AgraP)")
    s.add_argument("--out", required=True)
    s.add_argument("--stats", required=True)
    v = sub.add_parser("verify")
    v.add_argument("--before", required=True, help="BRAKER-only annotation directory")
    v.add_argument("--after", required=True, help="annotation directory with the rescued genes")
    v.add_argument("--prefix", default="AgraG")
    v.add_argument("--rescue-source", default="StringTie_TransDecoder_rescue")
    v.add_argument("--expect-rescued", type=int, required=True)
    v.add_argument("--table", required=True, help="results/rescued_genes.tsv")
    v.add_argument("--stats", help="append the check counts to this TSV")
    a = ap.parse_args(argv)
    cmd_select(a) if a.cmd == "select" else cmd_verify(a)


if __name__ == "__main__":
    main()
