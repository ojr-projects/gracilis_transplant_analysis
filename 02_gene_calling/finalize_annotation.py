#!/usr/bin/env python3
"""Build the stage-02 annotation directory (docs/INTERFACES.md, 'Annotation directory layout').

Input: a GTF with exon + CDS features per transcript (CDS may include or exclude the
stop codon; stop_codon features are merged in). Every gene needs at least one coding
transcript; genes without one are dropped. Transcripts without CDS are kept as
noncoding isoforms of their gene.

Rules (all on the representative transcript unless stated):
- A coding transcript whose 5'-most CDS feature has GTF phase 1 or 2 (5'-partial)
  has that many bases trimmed from its CDS start so the CDS is in frame.
- Genes are ordered by scaffold (genome order), start, end, strand and numbered
  <prefix>000001...; genes whose transcripts carry the attribute id_block "2" (provisional
  genes rescued by rescue_provisional.py) are numbered in a second block after all others,
  so adding them never renumbers the first block, and get GTF/GFF3 source --source2; the representative transcript (longest CDS, then longest
  transcript) is <gene>.t1, the others .t2... by position.
- Exonic UTR in the input is 'evidence'. A gene whose representative has no exonic
  3'UTR gets an inferred window of --utr3-window bp downstream of the CDS end,
  clipped at the scaffold end and before the first base downstream that lies in an
  exon of ANY other gene (either strand; exons of all its transcripts). A neighbour
  whose exon already overlaps the base after the TES leaves nothing; a gene nested in
  a host intron is clipped at the host's next exon, not at the host's span start/end
  (exons, not spans, are the obstacle). utr3_source=inferred (or 'none' if nothing
  is left). The inferred window is
  NOT added to the transcript models (genes.gtf exons stay evidence-only); it appears
  in utr3.fa, features/utr3.bed and gene_info.tsv.
- promoter1k / promoter34: N bp immediately upstream of the TSS (strand-aware).
- cds1..cds3, intron1..intron2: 1st..3rd CDS piece and 1st..2nd intron (all introns
  of the representative transcript) counted in transcription order.
- flank3: --flank3 bp immediately downstream of the 3' end of the utr3 feature
  (evidence or inferred), or of the TES when there is no utr3.
- BED is 0-based half-open; GTF/GFF3/SAF 1-based inclusive. All clipped to scaffold.
- elements.saf (gene level): promoter = 1 kb upstream of the representative TSS;
  exon = union of all transcripts' exons; intron = gene span minus exon union;
  genebody = gene span.
"""

import argparse
import os
import shutil
import sys
from collections import OrderedDict, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from annotlib import (STOPS, Genome, ObstacleIndex, Tx, clip_intervals, fmt_attrs,  # noqa: E402
                      genome_to_tx_range, in_tx_order, introns_of, log, merge_intervals,
                      read_gtf, subtract_intervals, total_len, translate, tx_range_to_genome)

FEATURES = ["promoter1k", "promoter34", "utr5", "cds1", "cds2", "cds3",
            "intron1", "intron2", "utr3", "flank3"]


# --------------------------------------------------------------------------- CDS hygiene

def ensure_stop(tx, genome):
    """Make the CDS include its stop codon when the next codon is a stop.

    Extends into the transcript's exons; if the CDS ends at the transcript's 3' end,
    extends exon and CDS together (BRAKER/AUGUSTUS models whose exons stop at the
    CDS end). Returns 'had', 'added' or 'absent'.
    """
    seq = genome.spliced(tx.chrom, tx.cds, tx.strand)
    if len(seq) >= 3 and len(seq) % 3 == 0 and seq[-3:] in STOPS:
        return "had"
    a, b = tx.cds_tx_range()
    if (b - a) % 3:
        return "absent"
    txlen = tx.tx_len()
    if b + 3 <= txlen:
        new = tx_range_to_genome(tx.exons, tx.strand, a, b + 3)
        nseq = genome.spliced(tx.chrom, new, tx.strand)
        if nseq[-3:] in STOPS:
            tx.cds = merge_intervals(new)
            return "added"
        return "absent"
    if b == txlen:
        L = genome.length(tx.chrom)
        if tx.strand != "-":
            s, e = tx.cds[-1][1] + 1, tx.cds[-1][1] + 3
            if e <= L and genome.fetch(tx.chrom, s, e) in STOPS:
                tx.cds = merge_intervals(tx.cds + [(s, e)])
                tx.exons = merge_intervals(tx.exons + [(s, e)])
                return "added"
        else:
            s, e = tx.cds[0][0] - 3, tx.cds[0][0] - 1
            if s >= 1 and genome.spliced(tx.chrom, [(s, e)], "-") in STOPS:
                tx.cds = merge_intervals(tx.cds + [(s, e)])
                tx.exons = merge_intervals(tx.exons + [(s, e)])
                return "added"
    return "absent"


def cds_without_stop(tx, genome):
    """(segments of CDS minus stop codon, stop codon segments) in genomic order."""
    seq = genome.spliced(tx.chrom, tx.cds, tx.strand)
    if len(seq) < 6 or len(seq) % 3 or seq[-3:] not in STOPS:
        return list(tx.cds), []
    a, b = tx.cds_tx_range()
    return (tx_range_to_genome(tx.exons, tx.strand, a, b - 3),
            tx_range_to_genome(tx.exons, tx.strand, b - 3, b))


def start_codon(tx, genome):
    seq = genome.spliced(tx.chrom, tx.cds, tx.strand)
    if seq[:3] != "ATG":
        return []
    a, b = tx.cds_tx_range()
    return tx_range_to_genome(tx.exons, tx.strand, a, a + 3)


def phases(segs, strand):
    """GTF frame for each segment (genomic order), CDS assumed to start in frame."""
    ph = {}
    cum = 0
    for seg in in_tx_order(segs, strand):
        ph[seg] = (3 - cum % 3) % 3
        cum += seg[1] - seg[0] + 1
    return [ph[s] for s in segs]


# --------------------------------------------------------------------------- genes

class Gene:
    __slots__ = ("gid", "old", "chrom", "strand", "txs", "rep", "utr3_win", "utr3_source",
                 "utr5_source", "block")

    def __init__(self, old, txs):
        self.old = old
        self.txs = txs
        self.chrom = txs[0].chrom
        self.gid = None
        self.rep = None
        self.utr3_win = []
        self.utr3_source = "none"
        self.utr5_source = "none"
        self.strand = None
        self.block = max(int(t.attrs.get("id_block", 1)) for t in txs)

    @property
    def start(self):
        return min(t.start for t in self.txs)

    @property
    def end(self):
        return max(t.end for t in self.txs)


def build_genes(txs, genome):
    by_gene = OrderedDict()
    for t in txs.values():
        by_gene.setdefault(t.gid, []).append(t)
    genes = []
    n = defaultdict(int)
    for old, lst in by_gene.items():
        chroms = {t.chrom for t in lst}
        if len(chroms) > 1:
            n["dropped_multi_scaffold_gene"] += 1
            continue
        if lst[0].chrom not in genome.index:
            n["dropped_unknown_scaffold"] += 1
            continue
        coding = []
        for t in lst:
            if t.cds and not all(any(a <= s and e <= b for a, b in t.exons) for s, e in t.cds):
                n["cds_outside_exons_made_noncoding"] += 1
                t.cds = []
            if t.cds:
                if t.strand not in "+-" or t.strand == "":
                    n["coding_tx_without_strand_dropped"] += 1
                    t.cds = []
                    continue
                if t.phase5 in (1, 2):
                    a, b = t.cds_tx_range()
                    t.cds = tx_range_to_genome(t.exons, t.strand, a + t.phase5, b)
                    t.phase5 = 0
                    n["cds_5prime_phase_trimmed"] += 1
                    if not t.cds:
                        continue
                coding.append(t)
        if not coding:
            n["dropped_gene_no_cds"] += 1
            continue
        strands = {t.strand for t in coding}
        if len(strands) > 1:
            # keep the strand of the longest CDS; drop coding transcripts on the other
            best = max(coding, key=lambda t: t.cds_len())
            lst = [t for t in lst if not (t.cds and t.strand != best.strand)]
            n["coding_tx_dropped_strand_conflict"] += sum(1 for t in coding if t.strand != best.strand)
            strands = {best.strand}
        strand = strands.pop()
        for t in lst:
            if not t.cds:
                t.strand = strand
            else:
                n["stop_" + ensure_stop(t, genome)] += 1
        g = Gene(old, lst)
        g.strand = strand
        genes.append(g)
    return genes, n


def rep_key(t):
    return (-t.cds_len(), -t.tx_len(), t.tid)


def assign_ids(genes, genome, prefix):
    key = lambda g: (g.block, genome.order.get(g.chrom, 1 << 30), g.chrom, g.start, g.end, g.strand, g.old)
    genes.sort(key=key)
    width = max(6, len(str(len(genes))))
    for i, g in enumerate(genes, 1):
        g.gid = "%s%0*d" % (prefix, width, i)
        coding = [t for t in g.txs if t.cds]
        g.rep = min(coding, key=rep_key)
        others = sorted((t for t in g.txs if t is not g.rep), key=lambda t: (t.start, t.end, t.tid))
        g.txs = [g.rep] + others
        for j, t in enumerate(g.txs, 1):
            t.attrs["orig_transcript_id"] = t.tid
            t.tid = "%s.t%d" % (g.gid, j)
            t.gid = g.gid


def infer_utr3(genes, genome, window):
    idx = ObstacleIndex((g.chrom, s, e, g.gid) for g in genes
                        for s, e in merge_intervals([iv for t in g.txs for iv in t.exons], adjacent=False))
    for g in genes:
        r = g.rep
        g.utr5_source = "evidence" if r.utr5() else "none"
        if r.utr3():
            g.utr3_source = "evidence"
            g.utr3_win = r.utr3()
            continue
        L = genome.length(g.chrom)
        tes = r.tes()
        if window <= 0:
            continue
        if g.strand == "+":
            lo, hi = tes + 1, min(tes + window, L)
            nxt = idx.first_hit_after(g.chrom, tes, exclude=g.gid)
            if nxt is not None:
                hi = min(hi, nxt - 1)
        else:
            lo, hi = max(tes - window, 1), tes - 1
            prv = idx.last_hit_before(g.chrom, tes, exclude=g.gid)
            if prv is not None:
                lo = max(lo, prv + 1)
        if lo <= hi:
            g.utr3_win = [(lo, hi)]
            g.utr3_source = "inferred"


# --------------------------------------------------------------------------- features

def bed_line(chrom, s1, e1, name, strand):
    """1-based inclusive -> BED6 (0-based half-open)."""
    return "%s\t%d\t%d\t%s\t0\t%s\n" % (chrom, s1 - 1, e1, name, strand)


def upstream(tss, strand, n, L):
    if strand == "+":
        return clip_intervals([(tss - n, tss - 1)], 1, L)
    return clip_intervals([(tss + 1, tss + n)], 1, L)


def downstream(p, strand, n, L):
    if strand == "+":
        return clip_intervals([(p + 1, p + n)], 1, L)
    return clip_intervals([(p - n, p - 1)], 1, L)


def gene_features(g, genome, promoter, promoter_short, flank3):
    r = g.rep
    L = genome.length(g.chrom)
    s = g.strand
    f = OrderedDict((k, []) for k in FEATURES)
    f["promoter1k"] = upstream(r.tss(), s, promoter, L)
    f["promoter34"] = upstream(r.tss(), s, promoter_short, L)
    f["utr5"] = r.utr5()
    cds_tx = in_tx_order(r.cds, s)
    for i in range(3):
        if i < len(cds_tx):
            f["cds%d" % (i + 1)] = [cds_tx[i]]
    intr_tx = in_tx_order(introns_of(r.exons), s)
    for i in range(2):
        if i < len(intr_tx):
            f["intron%d" % (i + 1)] = [intr_tx[i]]
    f["utr3"] = list(g.utr3_win)
    if g.utr3_win:
        end3 = g.utr3_win[-1][1] if s == "+" else g.utr3_win[0][0]
    else:
        end3 = r.tes()
    f["flank3"] = downstream(end3, s, flank3, L)
    return f


# --------------------------------------------------------------------------- writers

def write_gtf_gene(fh, g, genome, txs, source):
    fh.write("\t".join([g.chrom, source, "gene", str(g.start), str(g.end), ".", g.strand, ".",
                        fmt_attrs([("gene_id", g.gid), ("orig_gene_id", g.old)])]) + "\n")
    for t in txs:
        base = [("gene_id", g.gid), ("transcript_id", t.tid)]
        biotype = "protein_coding" if t.cds else "noncoding_isoform"
        tattrs = base + [("transcript_biotype", biotype),
                         ("representative", "true" if t is g.rep else "false")]
        tattrs += sorted((k, v) for k, v in t.attrs.items() if k not in ("transcript_biotype",))
        rows = [("transcript", t.start, t.end, ".", tattrs)]
        for i, (s, e) in enumerate(t.exons, 1):
            rows.append(("exon", s, e, ".", base))
        if t.cds:
            cds_ns, stop = cds_without_stop(t, genome)
            for (s, e), ph in zip(cds_ns, phases(cds_ns, t.strand)):
                rows.append(("CDS", s, e, str(ph), base))
            for s, e in start_codon(t, genome):
                rows.append(("start_codon", s, e, ".", base))
            for s, e in stop:
                rows.append(("stop_codon", s, e, ".", base))
            for s, e in t.utr5():
                rows.append(("five_prime_utr", s, e, ".", base))
            for s, e in t.utr3():
                rows.append(("three_prime_utr", s, e, ".", base))
        head, body = rows[0], sorted(rows[1:], key=lambda r: (r[1], r[2], r[0]))
        for ft, s, e, ph, at in [head] + body:
            fh.write("\t".join([g.chrom, source, ft, str(s), str(e), ".", g.strand, ph,
                                fmt_attrs(at)]) + "\n")


def write_gff3_gene(fh, g, source):
    fh.write("\t".join([g.chrom, source, "gene", str(g.start), str(g.end), ".", g.strand, ".",
                        "ID=%s;orig_gene_id=%s" % (g.gid, g.old)]) + "\n")
    for t in g.txs:
        ttype = "mRNA" if t.cds else "transcript"
        extra = ";transcript_biotype=%s" % ("protein_coding" if t.cds else "noncoding_isoform")
        fh.write("\t".join([g.chrom, source, ttype, str(t.start), str(t.end), ".", g.strand, ".",
                            "ID=%s;Parent=%s%s" % (t.tid, g.gid, extra)]) + "\n")
        rows = []
        for i, (s, e) in enumerate(in_tx_order(t.exons, g.strand), 1):
            rows.append(("exon", s, e, ".", "ID=%s.exon%d;Parent=%s" % (t.tid, i, t.tid)))
        if t.cds:
            for (s, e), ph in zip(t.cds, phases(t.cds, g.strand)):
                rows.append(("CDS", s, e, str(ph), "ID=%s.cds;Parent=%s" % (t.tid, t.tid)))
            for s, e in t.utr5():
                rows.append(("five_prime_UTR", s, e, ".", "Parent=%s" % t.tid))
            for s, e in t.utr3():
                rows.append(("three_prime_UTR", s, e, ".", "Parent=%s" % t.tid))
        for ft, s, e, ph, at in sorted(rows, key=lambda r: (r[1], r[2], r[0])):
            fh.write("\t".join([g.chrom, source, ft, str(s), str(e), ".", g.strand, ph, at]) + "\n")


def wrap(seq, n=60):
    return "\n".join(seq[i:i + n] for i in range(0, len(seq), n)) + "\n"


def write_all(genes, genome, out, source, promoter, promoter_short, flank3, source2=None):
    os.makedirs(os.path.join(out, "features"), exist_ok=True)
    fgtf = open(os.path.join(out, "genes.gtf"), "w")
    frep = open(os.path.join(out, "rep_transcripts.gtf"), "w")
    fgff = open(os.path.join(out, "genes.gff3"), "w")
    fgff.write("##gff-version 3\n")
    ft2g = open(os.path.join(out, "tx2gene.tsv"), "w")
    ft2g.write("transcript_id\tgene_id\n")
    finfo = open(os.path.join(out, "gene_info.tsv"), "w")
    finfo.write("gene_id\tchrom\tstart\tend\tstrand\trep_transcript\tn_transcripts\tcds_len\t"
                "utr5_source\tutr3_source\n")
    fprot = open(os.path.join(out, "proteins.faa"), "w")
    ftx = open(os.path.join(out, "transcripts.fa"), "w")
    fcds = open(os.path.join(out, "cds.fa"), "w")
    futr = open(os.path.join(out, "utr3.fa"), "w")
    fbed = {k: open(os.path.join(out, "features", k + ".bed"), "w") for k in FEATURES}
    fsaf = open(os.path.join(out, "features", "elements.saf"), "w")
    fsaf.write("GeneID\tChr\tStart\tEnd\tStrand\n")

    st = defaultdict(int)
    for g in genes:
        r = g.rep
        src = source2 if (g.block > 1 and source2) else source
        write_gtf_gene(fgtf, g, genome, g.txs, src)
        write_gtf_gene(frep, g, genome, [r], src)
        write_gff3_gene(fgff, g, src)
        for t in g.txs:
            ft2g.write("%s\t%s\n" % (t.tid, g.gid))
            ftx.write(">%s gene=%s\n" % (t.tid, g.gid))
            ftx.write(wrap(genome.spliced(g.chrom, t.exons, g.strand)))
            st["transcripts"] += 1
            st["transcripts_coding" if t.cds else "transcripts_noncoding"] += 1
        finfo.write("\t".join(map(str, [g.gid, g.chrom, g.start, g.end, g.strand, r.tid,
                                        len(g.txs), r.cds_len(), g.utr5_source,
                                        g.utr3_source])) + "\n")
        cds_seq = genome.spliced(g.chrom, r.cds, g.strand)
        prot = translate(cds_seq)
        if prot.endswith("*"):
            prot = prot[:-1]
        else:
            st["rep_cds_no_stop"] += 1
        if not cds_seq.startswith("ATG"):
            st["rep_cds_no_atg"] += 1
        if "*" in prot:
            st["rep_protein_internal_stop"] += 1
        if len(cds_seq) % 3:
            st["rep_cds_len_not_mult3"] += 1
        fprot.write(">%s rep=%s\n" % (g.gid, r.tid) + wrap(prot))
        fcds.write(">%s rep=%s\n" % (g.gid, r.tid) + wrap(cds_seq))
        if g.utr3_win:
            useq = genome.spliced(g.chrom, g.utr3_win, g.strand)
            futr.write(">%s utr3_source=%s\n" % (g.gid, g.utr3_source) + wrap(useq))
        st["genes"] += 1
        if g.block > 1:
            st["genes_id_block%d" % g.block] += 1
        st["utr3_" + g.utr3_source] += 1
        st["utr5_" + g.utr5_source] += 1
        st["genes_multi_isoform"] += len(g.txs) > 1
        st["rep_cds_len_sum"] += r.cds_len()
        st["rep_utr3_len_sum_evidence"] += total_len(g.utr3_win) if g.utr3_source == "evidence" else 0

        feats = gene_features(g, genome, promoter, promoter_short, flank3)
        for k, segs in feats.items():
            for s, e in segs:
                fbed[k].write(bed_line(g.chrom, s, e, g.gid, g.strand))
        # SAF elements (gene level)
        exu = merge_intervals([iv for t in g.txs for iv in t.exons], adjacent=False)
        rows = [("promoter", s, e) for s, e in feats["promoter1k"]]
        rows += [("exon", s, e) for s, e in exu]
        rows += [("intron", s, e) for s, e in subtract_intervals([(g.start, g.end)], exu)]
        rows += [("genebody", g.start, g.end)]
        for el, s, e in rows:
            fsaf.write("%s|%s\t%s\t%d\t%d\t%s\n" % (g.gid, el, g.chrom, s, e, g.strand))

    for fh in [fgtf, frep, fgff, ft2g, finfo, fprot, ftx, fcds, futr, fsaf] + list(fbed.values()):
        fh.close()
    return st


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--genome", required=True, help="FASTA (indexed with .fai, or index is built)")
    ap.add_argument("--outdir", required=True, help="e.g. $GRAC_WORK/02/annotation/final")
    ap.add_argument("--prefix", required=True, help="AgraG (final) or AgraP (provisional)")
    ap.add_argument("--source", default="grac02", help="GTF column 2")
    ap.add_argument("--source2", help="GTF column 2 for genes in id block 2 (rescued genes)")
    ap.add_argument("--utr3-window", type=int, default=500)
    ap.add_argument("--promoter", type=int, default=1000)
    ap.add_argument("--promoter-short", type=int, default=34)
    ap.add_argument("--flank3", type=int, default=300)
    ap.add_argument("--link-current", action="store_true",
                    help="point <outdir>/../current at this directory")
    ap.add_argument("--force", action="store_true", help="overwrite an existing outdir")
    a = ap.parse_args(argv)

    out = os.path.abspath(a.outdir.rstrip("/"))
    if os.path.exists(out) and not a.force:
        log("%s exists; use --force to rebuild" % out)
    else:
        genome = Genome(a.genome)
        txs = read_gtf(a.gtf)
        log("read %d transcripts from %s" % (len(txs), a.gtf))
        genes, n = build_genes(txs, genome)
        assign_ids(genes, genome, a.prefix)
        infer_utr3(genes, genome, a.utr3_window)
        tmp = out + ".tmp"
        shutil.rmtree(tmp, ignore_errors=True)
        st = write_all(genes, genome, tmp, a.source, a.promoter, a.promoter_short, a.flank3, a.source2)
        st.update(n)
        with open(os.path.join(tmp, "stats.tsv"), "w") as fh:
            fh.write("metric\tvalue\n")
            for k in sorted(st):
                fh.write("%s\t%s\n" % (k, st[k]))
        if os.path.exists(out):
            shutil.rmtree(out)
        os.replace(tmp, out)
        log("wrote %s: %d genes, %d transcripts" % (out, st["genes"], st["transcripts"]))
    if a.link_current:
        parent = os.path.dirname(out)
        link = os.path.join(parent, "current")
        tmp_link = link + ".tmp"
        if os.path.lexists(tmp_link):
            os.remove(tmp_link)
        os.symlink(os.path.basename(out), tmp_link)
        os.replace(tmp_link, link)
        log("current -> %s" % os.path.basename(out))


if __name__ == "__main__":
    main()
