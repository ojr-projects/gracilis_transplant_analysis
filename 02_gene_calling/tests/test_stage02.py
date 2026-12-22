#!/usr/bin/env python3
"""Synthetic tests for stage 02 (plain python3, no third-party packages).

    python3 02_gene_calling/tests/test_stage02.py -v

A random genome gets ORFs planted at known coordinates on both strands; the tests
check exact coordinates of every annotation output, in particular the strand-aware
ones (promoter, flank3, CDS/intron numbering, stop codons, UTR clipping/capping).
"""

import os
import random
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import annotlib as al  # noqa: E402
import attach_utrs  # noqa: E402
import finalize_annotation as fa  # noqa: E402
import rescue_provisional as rp  # noqa: E402
import transdecoder_to_gtf as td  # noqa: E402

SENSE_CODONS = [c for c in al.CODON if al.CODON[c] != "*"]


class Synth:
    """Mutable random genome with planted CDSs."""

    def __init__(self, sizes, seed=1):
        self.rng = random.Random(seed)
        self.seq = {c: [self.rng.choice("ACGT") for _ in range(n)] for c, n in sizes.items()}
        self.order = list(sizes)
        self.prot = {}

    def plant(self, name, chrom, segs, strand):
        L = al.total_len(segs)
        assert L % 3 == 0, (name, L)
        nt = "ATG" + "".join(self.rng.choice(SENSE_CODONS) for _ in range(L // 3 - 2)) + "TAA"
        self.prot[name] = al.translate(nt)[:-1]
        g = nt if strand == "+" else al.revcomp(nt)
        i = 0
        for s, e in segs:
            for p in range(s, e + 1):
                self.seq[chrom][p - 1] = g[i]
                i += 1

    def write(self, path):
        with open(path, "w") as fh:
            for c in self.order:
                fh.write(">%s some description\n" % c)
                s = "".join(self.seq[c])
                for i in range(0, len(s), 70):
                    fh.write(s[i:i + 70] + "\n")

    def get(self, chrom, s, e):
        return "".join(self.seq[chrom][s - 1:e])


def gtf_line(chrom, ft, s, e, strand, gid, tid, extra=""):
    return '%s\ttest\t%s\t%d\t%d\t.\t%s\t.\tgene_id "%s"; transcript_id "%s";%s\n' % (
        chrom, ft, s, e, strand, gid, tid, extra)


def lines_of(path):
    with open(path) as fh:
        return fh.readlines()


def read_bed(path):
    out = []
    for line in lines_of(path):
        f = line.split("\t")
        out.append((f[0], int(f[1]), int(f[2]), f[3], f[5].strip()))
    return out


def read_fasta(path):
    d, name = {}, None
    for line in lines_of(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            d[name] = [line[1:], ""]
        else:
            d[name][1] += line
    return d


def read_tsv(path):
    lines = [l.rstrip("\n").split("\t") for l in lines_of(path)]
    h = lines[0]
    return [dict(zip(h, r)) for r in lines[1:]]


# ----------------------------------------------------------------------------- unit helpers

class TestHelpers(unittest.TestCase):
    def test_tx_range_mapping_minus(self):
        ex = [(10, 19), (30, 39)]
        # tx offsets on '-' run from 39 downwards
        self.assertEqual(al.tx_range_to_genome(ex, "-", 0, 5), [(35, 39)])
        self.assertEqual(al.tx_range_to_genome(ex, "-", 8, 13), [(17, 19), (30, 31)])
        self.assertEqual(al.genome_to_tx_range(ex, "-", [(17, 19), (30, 31)]), (8, 13))
        self.assertEqual(al.tx_range_to_genome(ex, "+", 8, 13), [(18, 19), (30, 32)])
        self.assertEqual(al.genome_to_tx_range(ex, "+", [(18, 19), (30, 32)]), (8, 13))

    def test_cds_fits(self):
        ex = [(1, 100), (201, 300), (401, 500)]
        self.assertTrue(al.cds_fits(ex, [(50, 100), (201, 300), (401, 450)]))
        self.assertTrue(al.cds_fits(ex, [(220, 280)]))
        self.assertFalse(al.cds_fits(ex, [(50, 100), (205, 300)]))  # different acceptor
        self.assertFalse(al.cds_fits(ex, [(50, 100), (401, 450)]))  # skips an exon
        self.assertFalse(al.cds_fits(ex, [(90, 120)]))

    def test_subtract_and_cap(self):
        self.assertEqual(al.subtract_intervals([(1, 100)], [(10, 20), (50, 60)]),
                         [(1, 9), (21, 49), (61, 100)])
        ex = [(1, 100), (201, 300)]
        self.assertEqual(attach_utrs.cap_side(ex, 50, +1, 80), ([(1, 100), (201, 230)], True))
        self.assertEqual(attach_utrs.cap_side(ex, 250, -1, 80), ([(70, 100), (201, 300)], True))
        self.assertEqual(attach_utrs.cap_side(ex, 250, -1, 500), (ex, False))


# ----------------------------------------------------------------------------- finalize

class TestFinalize(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="st02_fin_")
        g = cls.g = Synth({"chrA": 12000, "chrB": 1000})
        # G1 (+): 3 exons, UTRs both ends, CDS ends with stop at 1949-1951
        g.plant("G1", "chrA", [(1051, 1200), (1401, 1600), (1801, 1951)], "+")
        # G2 (-): 3 exons, CDS 3201..4199, stop codon at 3201-3203
        g.plant("G2", "chrA", [(3201, 3300), (3601, 3800), (4101, 4199)], "-")
        # G3 (+): single exon, no UTR, stop not in input; G4 (-) 200 bp downstream, convergent
        g.plant("G3", "chrA", [(5001, 5300)], "+")
        g.plant("G4", "chrA", [(5501, 5800)], "-")
        # G5 (-) near the end of a short scaffold: promoter clipped, flank3 clipped at 1
        g.plant("G5", "chrB", [(101, 349)], "-")
        cls.fa = os.path.join(cls.tmp, "genome.fa")
        g.write(cls.fa)
        gtf = os.path.join(cls.tmp, "in.gtf")
        with open(gtf, "w") as fh:
            # chrB first and odd ids: ordering must follow the genome, not the file
            fh.write(gtf_line("chrB", "exon", 51, 800, "-", "aaa", "aaa.1"))
            fh.write(gtf_line("chrB", "CDS", 104, 349, "-", "aaa", "aaa.1"))
            fh.write(gtf_line("chrB", "stop_codon", 101, 103, "-", "aaa", "aaa.1"))
            for s, e in [(1001, 1200), (1401, 1600), (1801, 2100)]:
                fh.write(gtf_line("chrA", "exon", s, e, "+", "zzz", "zzz.main"))
            for s, e in [(1051, 1200), (1401, 1600), (1801, 1951)]:  # CDS incl stop
                fh.write(gtf_line("chrA", "CDS", s, e, "+", "zzz", "zzz.main"))
            # shorter transcript with the same CDS: must not become representative
            for s, e in [(1041, 1200), (1401, 1600), (1801, 1990)]:
                fh.write(gtf_line("chrA", "exon", s, e, "+", "zzz", "zzz.alt"))
            for s, e in [(1051, 1200), (1401, 1600), (1801, 1948)]:  # CDS excl stop
                fh.write(gtf_line("chrA", "CDS", s, e, "+", "zzz", "zzz.alt"))
            # noncoding isoform, unstranded
            for s, e in [(1001, 1200), (1801, 2100)]:
                fh.write(gtf_line("chrA", "exon", s, e, ".", "zzz", "zzz.nc"))
            for s, e in [(3001, 3300), (3601, 3800), (4101, 4400)]:
                fh.write(gtf_line("chrA", "exon", s, e, "-", "mmm", "mmm.1"))
            for s, e in [(3201, 3300), (3601, 3800), (4101, 4199)]:
                fh.write(gtf_line("chrA", "CDS", s, e, "-", "mmm", "mmm.1"))
            fh.write(gtf_line("chrA", "CDS", 5001, 5297, "+", "g3", "g3.1"))  # no exon, no stop
            fh.write(gtf_line("chrA", "exon", 5501, 5800, "-", "g4", "g4.1"))
            fh.write(gtf_line("chrA", "CDS", 5501, 5800, "-", "g4", "g4.1"))
            # gene with no CDS -> dropped
            fh.write(gtf_line("chrA", "exon", 9001, 9500, "+", "nc", "nc.1"))
        cls.out = os.path.join(cls.tmp, "annotation", "final")
        fa.main(["--gtf", gtf, "--genome", cls.fa, "--outdir", cls.out, "--prefix", "AgraT",
                 "--link-current"])
        cls.info = {r["gene_id"]: r for r in read_tsv(os.path.join(cls.out, "gene_info.tsv"))}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def bed(self, name):
        return read_bed(os.path.join(self.out, "features", name + ".bed"))

    def feat(self, name, gid):
        return [(c, s, e, st) for c, s, e, n, st in self.bed(name) if n == gid]

    def test_ids_and_order(self):
        self.assertEqual(list(self.info), ["AgraT%06d" % i for i in range(1, 6)])
        i = self.info
        self.assertEqual((i["AgraT000001"]["chrom"], i["AgraT000001"]["start"], i["AgraT000001"]["strand"]),
                         ("chrA", "1001", "+"))
        self.assertEqual(i["AgraT000002"]["strand"], "-")
        self.assertEqual(i["AgraT000005"]["chrom"], "chrB")
        self.assertEqual(i["AgraT000001"]["n_transcripts"], "3")
        self.assertEqual(i["AgraT000001"]["rep_transcript"], "AgraT000001.t1")
        self.assertEqual(os.readlink(os.path.join(self.tmp, "annotation", "current")), "final")

    def test_representative_and_tx2gene(self):
        t2g = read_tsv(os.path.join(self.out, "tx2gene.tsv"))
        self.assertEqual(len(t2g), 7)
        rep = [l for l in lines_of(os.path.join(self.out, "rep_transcripts.gtf")) if "\ttranscript\t" in l]
        self.assertEqual(len(rep), 5)
        self.assertIn('orig_transcript_id "zzz.main"', [l for l in rep if "AgraT000001" in l][0])

    def test_sources(self):
        i = self.info
        self.assertEqual((i["AgraT000001"]["utr5_source"], i["AgraT000001"]["utr3_source"]), ("evidence", "evidence"))
        self.assertEqual((i["AgraT000003"]["utr5_source"], i["AgraT000003"]["utr3_source"]), ("none", "inferred"))
        self.assertEqual(i["AgraT000004"]["utr3_source"], "inferred")
        self.assertEqual(i["AgraT000003"]["cds_len"], "300")  # stop codon added

    def test_plus_gene_features(self):
        G = "AgraT000001"
        self.assertEqual(self.feat("promoter1k", G), [("chrA", 0, 1000, "+")])
        self.assertEqual(self.feat("promoter34", G), [("chrA", 966, 1000, "+")])
        self.assertEqual(self.feat("utr5", G), [("chrA", 1000, 1050, "+")])
        self.assertEqual(self.feat("cds1", G), [("chrA", 1050, 1200, "+")])
        self.assertEqual(self.feat("cds2", G), [("chrA", 1400, 1600, "+")])
        self.assertEqual(self.feat("cds3", G), [("chrA", 1800, 1951, "+")])
        self.assertEqual(self.feat("intron1", G), [("chrA", 1200, 1400, "+")])
        self.assertEqual(self.feat("intron2", G), [("chrA", 1600, 1800, "+")])
        self.assertEqual(self.feat("utr3", G), [("chrA", 1951, 2100, "+")])
        self.assertEqual(self.feat("flank3", G), [("chrA", 2100, 2400, "+")])

    def test_minus_gene_features(self):
        G = "AgraT000002"
        self.assertEqual(self.feat("promoter1k", G), [("chrA", 4400, 5400, "-")])
        self.assertEqual(self.feat("promoter34", G), [("chrA", 4400, 4434, "-")])
        self.assertEqual(self.feat("utr5", G), [("chrA", 4199, 4400, "-")])
        self.assertEqual(self.feat("cds1", G), [("chrA", 4100, 4199, "-")])  # 5'-most = highest
        self.assertEqual(self.feat("cds2", G), [("chrA", 3600, 3800, "-")])
        self.assertEqual(self.feat("cds3", G), [("chrA", 3200, 3300, "-")])
        self.assertEqual(self.feat("intron1", G), [("chrA", 3800, 4100, "-")])
        self.assertEqual(self.feat("intron2", G), [("chrA", 3300, 3600, "-")])
        self.assertEqual(self.feat("utr3", G), [("chrA", 3000, 3200, "-")])
        self.assertEqual(self.feat("flank3", G), [("chrA", 2700, 3000, "-")])

    def test_inferred_utr3_clipping(self):
        # + gene: window 5301..5800 clipped before G4 (starts 5501)
        self.assertEqual(self.feat("utr3", "AgraT000003"), [("chrA", 5300, 5500, "+")])
        self.assertEqual(self.feat("flank3", "AgraT000003"), [("chrA", 5500, 5800, "+")])
        self.assertEqual(self.feat("cds1", "AgraT000003"), [("chrA", 5000, 5300, "+")])
        self.assertEqual(self.feat("intron1", "AgraT000003"), [])
        # - gene: window 5001..5500 clipped after G3 (ends 5300)
        self.assertEqual(self.feat("utr3", "AgraT000004"), [("chrA", 5300, 5500, "-")])
        self.assertEqual(self.feat("flank3", "AgraT000004"), [("chrA", 5000, 5300, "-")])
        self.assertEqual(self.feat("promoter1k", "AgraT000004"), [("chrA", 5800, 6800, "-")])
        u = read_fasta(os.path.join(self.out, "utr3.fa"))
        self.assertEqual(u["AgraT000003"][0], "AgraT000003 utr3_source=inferred")
        self.assertEqual(u["AgraT000003"][1], self.g.get("chrA", 5301, 5500))
        self.assertEqual(u["AgraT000004"][1], al.revcomp(self.g.get("chrA", 5301, 5500)))
        self.assertEqual(u["AgraT000002"][1], al.revcomp(self.g.get("chrA", 3001, 3200)))

    def test_scaffold_clipping(self):
        G = "AgraT000005"
        self.assertEqual(self.feat("promoter1k", G), [("chrB", 800, 1000, "-")])
        self.assertEqual(self.feat("utr3", G), [("chrB", 50, 100, "-")])
        self.assertEqual(self.feat("flank3", G), [("chrB", 0, 50, "-")])

    def test_proteins_and_cds(self):
        p = read_fasta(os.path.join(self.out, "proteins.faa"))
        for gid, name in zip(["AgraT%06d" % i for i in range(1, 6)], ["G1", "G2", "G3", "G4", "G5"]):
            self.assertEqual(p[gid][1], self.g.prot[name], name)
        c = read_fasta(os.path.join(self.out, "cds.fa"))
        self.assertTrue(c["AgraT000002"][1].startswith("ATG") and c["AgraT000002"][1].endswith("TAA"))
        tx = read_fasta(os.path.join(self.out, "transcripts.fa"))
        exp = al.revcomp(self.g.get("chrA", 3001, 3300) + self.g.get("chrA", 3601, 3800)
                         + self.g.get("chrA", 4101, 4400))
        self.assertEqual(tx["AgraT000002.t1"][1], exp)

    def test_gtf_stop_codon_convention(self):
        rows = [l.split("\t") for l in lines_of(os.path.join(self.out, "genes.gtf"))]
        g2 = [(r[2], int(r[3]), int(r[4]), r[7]) for r in rows if 'transcript_id "AgraT000002.t1"' in r[8]]
        self.assertIn(("stop_codon", 3201, 3203, "."), g2)
        self.assertIn(("start_codon", 4197, 4199, "."), g2)
        cds = sorted(x for x in g2 if x[0] == "CDS")
        # minus: sense order 4101-4199 (99 bp) phase 0, 3601-3800 phase 0, then 299 bp done -> phase 1
        self.assertEqual(cds, [("CDS", 3204, 3300, "1"), ("CDS", 3601, 3800, "0"), ("CDS", 4101, 4199, "0")])
        g1 = [(r[2], int(r[3]), int(r[4]), r[7]) for r in rows if 'transcript_id "AgraT000001.t1"' in r[8]]
        self.assertEqual(sorted(x for x in g1 if x[0] == "CDS"),
                         [("CDS", 1051, 1200, "0"), ("CDS", 1401, 1600, "0"), ("CDS", 1801, 1948, "1")])
        self.assertIn(("three_prime_utr", 1952, 2100, "."), g1)
        self.assertIn(("five_prime_utr", 1001, 1050, "."), g1)
        nc = [r for r in rows if 'transcript_id "AgraT000001.t' in r[8] and r[2] == "transcript"
              and "noncoding_isoform" in r[8]]
        self.assertEqual(len(nc), 1)
        self.assertEqual(nc[0][6], "+")
        gff = [l.split("\t") for l in lines_of(os.path.join(self.out, "genes.gff3")) if not l.startswith("#")]
        g2c = sorted((int(r[3]), int(r[4])) for r in gff if r[2] == "CDS" and "AgraT000002.t1" in r[8])
        self.assertEqual(g2c[0], (3201, 3300))  # GFF3 CDS includes the stop codon

    def test_saf(self):
        rows = [l.rstrip("\n").split("\t") for l in lines_of(os.path.join(self.out, "features", "elements.saf"))][1:]
        g1 = [(r[0], int(r[2]), int(r[3]), r[4]) for r in rows if r[0].startswith("AgraT000001|")]
        self.assertEqual(g1, [("AgraT000001|promoter", 1, 1000, "+"),
                              ("AgraT000001|exon", 1001, 1200, "+"), ("AgraT000001|exon", 1401, 1600, "+"),
                              ("AgraT000001|exon", 1801, 2100, "+"),
                              ("AgraT000001|intron", 1201, 1400, "+"), ("AgraT000001|intron", 1601, 1800, "+"),
                              ("AgraT000001|genebody", 1001, 2100, "+")])
        g2 = [(r[0], int(r[2]), int(r[3])) for r in rows if r[0] == "AgraT000002|promoter"]
        self.assertEqual(g2, [("AgraT000002|promoter", 4401, 5400)])

    def test_bed_sanity(self):
        for f in fa.FEATURES:
            for c, s, e, n, st in self.bed(f):
                self.assertLess(s, e, f)
                self.assertGreaterEqual(s, 0)
                self.assertLessEqual(e, {"chrA": 12000, "chrB": 1000}[c])


# ----------------------------------------------------------------------------- attach_utrs

class TestAttach(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="st02_att_")
        g = cls.g = Synth({"chrA": 12000, "chrB": 1000}, seed=7)
        g.plant("B1", "chrA", [(1051, 1200), (1401, 1600), (1801, 1951)], "+")
        g.plant("B2", "chrA", [(3201, 3300), (3601, 3800), (4101, 4199)], "-")
        g.plant("B3", "chrA", [(5001, 5300)], "+")
        g.plant("B4", "chrA", [(5501, 5800)], "-")
        g.plant("B5", "chrB", [(101, 250), (401, 550)], "+")
        g.plant("B6", "chrB", [(801, 899)], "-")
        cls.fa = os.path.join(cls.tmp, "genome.fa")
        g.write(cls.fa)
        br = os.path.join(cls.tmp, "braker.gtf")

        def braker_tx(fh, chrom, gid, segs, strand, stop):
            fh.write("%s\tAUGUSTUS\tgene\t%d\t%d\t1\t%s\t.\t%s\n" % (chrom, segs[0][0], segs[-1][1], strand, gid))
            fh.write("%s\tAUGUSTUS\ttranscript\t%d\t%d\t1\t%s\t.\t%s.t1\n" % (chrom, segs[0][0], segs[-1][1], strand, gid))
            for s, e in segs:
                fh.write(gtf_line(chrom, "CDS", s, e, strand, gid, gid + ".t1"))
                fh.write(gtf_line(chrom, "exon", s, e, strand, gid, gid + ".t1"))
            if stop:
                fh.write(gtf_line(chrom, "stop_codon", stop[0], stop[1], strand, gid, gid + ".t1"))

        with open(br, "w") as fh:
            braker_tx(fh, "chrA", "g1", [(1051, 1200), (1401, 1600), (1801, 1948)], "+", (1949, 1951))
            braker_tx(fh, "chrA", "g2", [(3204, 3300), (3601, 3800), (4101, 4199)], "-", (3201, 3203))
            braker_tx(fh, "chrA", "g3", [(5001, 5300)], "+", None)
            braker_tx(fh, "chrA", "g4", [(5501, 5800)], "-", None)
            braker_tx(fh, "chrB", "g5", [(101, 250), (401, 550)], "+", None)
            braker_tx(fh, "chrB", "g6", [(801, 899)], "-", None)
        stg = os.path.join(cls.tmp, "stringtie.gtf")

        def st(fh, chrom, tid, segs, strand):
            gid = tid.rsplit(".", 1)[0]
            for s, e in segs:
                fh.write(gtf_line(chrom, "exon", s, e, strand, gid, tid))

        with open(stg, "w") as fh:
            st(fh, "chrA", "MSTRG.1.1", [(1001, 1200), (1401, 1600), (1801, 2100)], "+")   # donor g1
            st(fh, "chrA", "MSTRG.1.2", [(1001, 1200), (1801, 2100)], "+")                 # noncoding
            st(fh, "chrA", "MSTRG.1.3", [(1041, 1200), (1401, 1600), (1801, 9000)], "+")   # readthrough
            st(fh, "chrA", "MSTRG.1.4", [(1001, 1200), (1401, 1600), (1801, 2100)], "-")   # wrong strand
            st(fh, "chrA", "MSTRG.2.1", [(1990, 3300), (3601, 3800), (4101, 4400)], "-")   # long 3'UTR
            st(fh, "chrA", "MSTRG.2.2", [(3001, 3300), (3601, 3791), (4101, 4400)], "-")   # projected
            st(fh, "chrA", "MSTRG.3.1", [(4901, 5450)], ".")                               # single-exon donor
            st(fh, "chrA", "MSTRG.4.1", [(5451, 5850)], ".")                               # ambiguous
            st(fh, "chrA", "MSTRG.5.1", [(5480, 5900)], ".")
            st(fh, "chrB", "MSTRG.9.1", [(51, 250), (401, 1000)], "+")                     # runs into g6
        cls.out = os.path.join(cls.tmp, "attached.gtf")
        attach_utrs.main(["--braker", br, "--stringtie", stg, "--genome", cls.fa, "--out", cls.out,
                          "--max-utr3", "1000", "--stats", os.path.join(cls.tmp, "stats.tsv")])
        cls.tx = al.read_gtf(cls.out)
        cls.ann = os.path.join(cls.tmp, "annotation", "final")
        fa.main(["--gtf", cls.out, "--genome", cls.fa, "--outdir", cls.ann, "--prefix", "AgraG"])
        cls.info = {r["gene_id"]: r for r in read_tsv(os.path.join(cls.ann, "gene_info.tsv"))}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_plus_donor(self):
        t = self.tx["g1.t1"]
        self.assertEqual(t.exons, [(1001, 1200), (1401, 1600), (1801, 2100)])
        self.assertEqual(t.cds, [(1051, 1200), (1401, 1600), (1801, 1951)])
        self.assertEqual(t.attrs["utr_donor"], "MSTRG.1.1")
        self.assertEqual(t.strand, "+")

    def test_isoforms(self):
        g1 = {t.attrs.get("utr_donor"): t for t in self.tx.values() if t.gid == "g1"}
        self.assertEqual(set(g1), {"MSTRG.1.1", "MSTRG.1.2"})  # readthrough and wrong strand excluded
        self.assertEqual(g1["MSTRG.1.2"].attrs["transcript_biotype"], "noncoding_isoform")
        self.assertEqual(g1["MSTRG.1.2"].cds, [])
        g2 = {t.attrs.get("utr_donor"): t for t in self.tx.values() if t.gid == "g2"}
        p = g2["MSTRG.2.2"]
        self.assertEqual(p.attrs["cds_source"], "projected")
        self.assertEqual(p.cds, [(3201, 3300), (3601, 3791), (4101, 4199)])

    def test_minus_cap(self):
        t = self.tx["g2.t1"]
        # 3'UTR of the minus gene is below the CDS: 1990..3200 = 1211 bp, capped to 1000
        self.assertEqual(t.exons, [(2201, 3300), (3601, 3800), (4101, 4400)])
        self.assertEqual(t.attrs["utr3_capped"], "1")
        self.assertEqual(t.strand, "-")

    def test_single_exon(self):
        t = self.tx["g3.t1"]
        self.assertEqual(t.exons, [(4901, 5450)])
        self.assertEqual(t.strand, "+")
        t4 = self.tx["g4.t1"]
        self.assertEqual(t4.exons, [(5501, 5800)])  # ambiguous donors -> CDS only
        self.assertNotIn("utr_donor", t4.attrs)

    def test_runon_clipped(self):
        t = self.tx["g5.t1"]
        self.assertEqual(t.exons, [(51, 250), (401, 800)])  # clipped before g6 CDS (801)
        self.assertEqual(len([x for x in self.tx.values() if x.gid == "g6"]), 1)

    def test_finalized(self):
        i = self.info
        self.assertEqual(len(i), 6)
        self.assertEqual((i["AgraG000001"]["utr5_source"], i["AgraG000001"]["utr3_source"]), ("evidence", "evidence"))
        self.assertEqual(i["AgraG000001"]["n_transcripts"], "2")
        self.assertEqual(i["AgraG000002"]["n_transcripts"], "2")
        self.assertEqual(i["AgraG000004"]["utr3_source"], "inferred")
        self.assertEqual(i["AgraG000006"]["chrom"], "chrB")
        p = read_fasta(os.path.join(self.ann, "proteins.faa"))
        for k, name in enumerate(["B1", "B2", "B3", "B4", "B5", "B6"], 1):
            self.assertEqual(p["AgraG%06d" % k][1], self.g.prot[name], name)
        b = read_bed(os.path.join(self.ann, "features", "utr3.bed"))
        self.assertIn(("chrA", 2200, 3200, "AgraG000002", "-"), b)


# ----------------------------------------------------------------------------- neighbours (audit 1)

class TestObstacleIndex(unittest.TestCase):
    def test_queries(self):
        ix = al.ObstacleIndex([("c", 100, 200, "A"), ("c", 150, 400, "B"), ("c", 600, 700, "C")])
        # neighbour already overlapping the base after pos -> pos + 1
        self.assertEqual(ix.first_hit_after("c", 180, exclude="A"), 181)
        self.assertEqual(ix.first_hit_after("c", 400, exclude="A"), 600)
        self.assertEqual(ix.first_hit_after("c", 120, exclude="B"), 121)
        self.assertEqual(ix.first_hit_after("c", 700, exclude="A"), None)
        self.assertEqual(ix.last_hit_before("c", 600, exclude="C"), 400)
        self.assertEqual(ix.last_hit_before("c", 160, exclude="A"), 159)
        self.assertEqual(ix.last_hit_before("c", 100, exclude="B"), None)
        self.assertEqual(ix.first_hit_after("other", 1), None)


class TestNeighbourClipping(unittest.TestCase):
    """Inferred 3'UTRs clip at other genes' EXONS (either strand), not at spans."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="st02_nb_")
        g = cls.g = Synth({"chrC": 12000}, seed=11)
        g.plant("A1", "chrC", [(1001, 1300)], "+")       # overlapped at its TES by A2's exon
        g.plant("A2", "chrC", [(1501, 1800)], "-")       # exon 1201..1800 (3'UTR 1201..1500)
        g.plant("H", "chrC", [(3001, 3300), (5001, 5300)], "+")   # host, intron 3301..5000
        g.plant("N1", "chrC", [(3601, 3801)], "-")      # nested, minus: window 3101..3600
        g.plant("N2", "chrC", [(4401, 4700)], "+")      # nested, plus: window 4701..5200
        g.plant("C1", "chrC", [(7001, 7300)], "+")      # adjacent same-strand neighbour C2
        g.plant("C2", "chrC", [(7501, 7800)], "+")
        g.plant("D2", "chrC", [(8401, 8700)], "+")      # exon 8401..9050 overlaps D1's TES side
        g.plant("D1", "chrC", [(9001, 9300)], "-")
        cls.fa = os.path.join(cls.tmp, "genome.fa")
        g.write(cls.fa)
        gtf = os.path.join(cls.tmp, "in.gtf")
        rows = [("a1", [(1001, 1300)], [(1001, 1300)], "+"),
                ("a2", [(1201, 1800)], [(1501, 1800)], "-"),
                ("h", [(3001, 3300), (5001, 5300)], [(3001, 3300), (5001, 5300)], "+"),
                ("n1", [(3601, 3801)], [(3601, 3801)], "-"),
                ("n2", [(4401, 4700)], [(4401, 4700)], "+"),
                ("c1", [(7001, 7300)], [(7001, 7300)], "+"),
                ("c2", [(7501, 7800)], [(7501, 7800)], "+"),
                ("d2", [(8401, 9050)], [(8401, 8700)], "+"),
                ("d1", [(9001, 9300)], [(9001, 9300)], "-")]
        with open(gtf, "w") as fh:
            for gid, ex, cds, st in rows:
                for a, b in ex:
                    fh.write(gtf_line("chrC", "exon", a, b, st, gid, gid + ".1"))
                for a, b in cds:
                    fh.write(gtf_line("chrC", "CDS", a, b, st, gid, gid + ".1"))
        cls.out = os.path.join(cls.tmp, "ann")
        fa.main(["--gtf", gtf, "--genome", cls.fa, "--outdir", cls.out, "--prefix", "N"])
        info = read_tsv(os.path.join(cls.out, "gene_info.tsv"))
        cls.name = {}
        for r in info:
            cls.name[[x for x, gx, _, s in rows if gx[0][0] == int(r["start"])][0]] = r
        cls.utr3 = {}
        cls.flank3 = {}
        for c, s, e, n, st in read_bed(os.path.join(cls.out, "features", "utr3.bed")):
            cls.utr3.setdefault(n, []).append((s + 1, e))
        for c, s, e, n, st in read_bed(os.path.join(cls.out, "features", "flank3.bed")):
            cls.flank3.setdefault(n, []).append((s + 1, e))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def u(self, name):
        r = self.name[name]
        return r["utr3_source"], self.utr3.get(r["gene_id"], [])

    def test_overlapping_opposite_strand(self):
        # A2's exon covers 1301: A1 gets no inferred 3'UTR (old code: 1301..1800)
        self.assertEqual(self.u("a1"), ("none", []))
        self.assertEqual(self.flank3[self.name["a1"]["gene_id"]], [(1301, 1600)])
        # minus strand: D2's exon (to 9050) covers 9000 -> D1 gets none
        self.assertEqual(self.u("d1"), ("none", []))

    def test_nested_intronic(self):
        # clipped at the host's exons, not at the host's span (old: ran into host exons)
        self.assertEqual(self.u("n1"), ("inferred", [(3301, 3600)]))
        self.assertEqual(self.u("n2"), ("inferred", [(4701, 5000)]))

    def test_host_with_nested_gene(self):
        self.assertEqual(self.u("h"), ("inferred", [(5301, 5800)]))

    def test_adjacent_same_strand(self):
        self.assertEqual(self.u("c1"), ("inferred", [(7301, 7500)]))
        self.assertEqual(self.u("c2"), ("inferred", [(7801, 8300)]))


class TestAttachNeighbours(unittest.TestCase):
    """attach_utrs run-on guard: other genes' CDS bases, either strand, even if overlapping."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="st02_attnb_")
        br = os.path.join(cls.tmp, "braker.gtf")
        genes = [("g1", [(1001, 1100), (1201, 1300)], "+"),
                 ("g2", [(1281, 1580)], "-"),                     # CDS overlaps g1's CDS end
                 ("h", [(3001, 3100), (4901, 5000)], "+"),        # host
                 ("n", [(3901, 3950), (4001, 4100)], "-"),        # nested in h's intron
                 ("a1", [(7001, 7100), (7201, 7300)], "+"),
                 ("a2", [(7601, 7700), (7801, 7900)], "+")]
        with open(br, "w") as fh:
            for gid, cds, st in genes:
                for a, b in cds:
                    fh.write(gtf_line("chrA", "CDS", a, b, st, gid, gid + ".t1"))
        stg = os.path.join(cls.tmp, "st.gtf")
        sts = [("S.1.1", [(901, 1100), (1201, 2000)], "+"),
               ("S.2.1", [(2900, 3100), (4901, 5600)], "+"),
               ("S.3.1", [(3050, 3950), (4001, 4500)], "-"),
               ("S.4.1", [(6901, 7100), (7201, 7700)], "+"),
               ("S.5.1", [(7050, 7250)], ".")]                     # single-exon fragment
        with open(stg, "w") as fh:
            for tid, ex, st in sts:
                for a, b in ex:
                    fh.write(gtf_line("chrA", "exon", a, b, st, tid.rsplit(".", 1)[0], tid))
        cls.out = os.path.join(cls.tmp, "att.gtf")
        cls.stats = os.path.join(cls.tmp, "stats.tsv")
        attach_utrs.main(["--braker", br, "--stringtie", stg, "--out", cls.out, "--stats", cls.stats])
        cls.tx = al.read_gtf(cls.out)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_overlapping_opposite_strand(self):
        # g2's CDS covers 1301: no 3'UTR for g1 (old code: 3'UTR to 2000, through g2's CDS)
        self.assertEqual(self.tx["g1.t1"].exons, [(901, 1100), (1201, 1300)])

    def test_nested_intronic(self):
        # n's 3'UTR (minus: low side) stops at the host's CDS exon end 3100
        self.assertEqual(self.tx["n.t1"].exons, [(3101, 3950), (4001, 4500)])

    def test_host_not_clipped_by_nested(self):
        self.assertEqual(self.tx["h.t1"].exons, [(2900, 3100), (4901, 5600)])

    def test_adjacent_same_strand(self):
        self.assertEqual(self.tx["a1.t1"].exons, [(6901, 7100), (7201, 7600)])

    def test_single_exon_fragment_not_noncoding_isoform(self):
        self.assertEqual([t for t in self.tx.values() if t.gid == "a1"], [self.tx["a1.t1"]])
        st = dict(r.split("\t") for r in lines_of(self.stats)[1:])
        self.assertEqual(st["isoform_noncoding_single_exon_dropped"].strip(), "1")


# ----------------------------------------------------------------------------- start codon / phase (audit 2, 6)

class TestStartAndPhase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="st02_sp_")
        seq = ["C"] * 600
        seq[100:103] = list("ATG")      # 101..103
        seq[238:241] = list("TAA")      # 239..241
        seq[400:403] = list("TAA")      # 401..403 (stop of the phase-1 model below)
        cls.fa = os.path.join(cls.tmp, "g.fa")
        with open(cls.fa, "w") as fh:
            fh.write(">chrS\n" + "".join(seq) + "\n")
        cls.genome = al.Genome(cls.fa)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_projection_needs_start_codon(self):
        t = al.Tx("p.t1", "p", "chrS", "+", [(101, 241)], [(101, 241)])
        # splice right after base 2 of ATG: in frame, ends in a stop, no internal stop, but ATC start
        self.assertIsNone(attach_utrs.project_cds([(95, 102), (109, 300)], t, self.genome))
        self.assertEqual(attach_utrs.project_cds([(95, 103), (110, 300)], t, self.genome),
                         [(101, 103), (110, 241)])

    def test_phase1_partial_cds_trimmed(self):
        gtf = os.path.join(self.tmp, "ph.gtf")
        with open(gtf, "w") as fh:
            fh.write(gtf_line("chrS", "exon", 301, 403, "+", "q", "q.1"))
            fh.write('chrS\ttest\tCDS\t301\t403\t.\t+\t1\tgene_id "q"; transcript_id "q.1";\n')
        out = os.path.join(self.tmp, "ann")
        fa.main(["--gtf", gtf, "--genome", self.fa, "--outdir", out, "--prefix", "Q"])
        p = read_fasta(os.path.join(out, "proteins.faa"))
        self.assertEqual(p["Q000001"][1], "P" * 33)  # 302..400 in frame, stop 401..403
        st = {r["metric"]: r["value"] for r in read_tsv(os.path.join(out, "stats.tsv"))}
        self.assertEqual(st["cds_5prime_phase_trimmed"], "1")

    def test_phase_roundtrip(self):
        t = al.Tx("r.t1", "r", "chrS", "-", [(10, 20), (30, 40)], [(10, 20), (30, 40)], phase5=2)
        path = os.path.join(self.tmp, "rt.gtf")
        with open(path, "w") as fh:
            al.write_tx_gtf(fh, t)
        rows = [l.split("\t") for l in lines_of(path) if "\tCDS\t" in l]
        # minus: 5'-most piece is 30..40 (phase 2); 11 bp, (2 - 11) % 3 = 0 for 10..20
        self.assertEqual(sorted((int(r[3]), r[7]) for r in rows), [(10, "0"), (30, "2")])
        self.assertEqual(al.read_gtf(path)["r.t1"].phase5, 2)

    def test_phase_kept_through_attach_then_trimmed(self):
        """A 5'-partial phase-1 BRAKER CDS keeps its phase through attach_utrs (BRAKER transcript and
        braker_fit isoform) and is trimmed into frame by finalize_annotation."""
        br = os.path.join(self.tmp, "e2e_braker.gtf")
        stg = os.path.join(self.tmp, "e2e_stringtie.gtf")
        with open(br, "w") as fh:
            fh.write(gtf_line("chrS", "exon", 301, 403, "+", "q", "q.1"))
            fh.write('chrS\ttest\tCDS\t301\t403\t.\t+\t1\tgene_id "q"; transcript_id "q.1";\n')
        with open(stg, "w") as fh:
            for tid, ex in (("s.1", [(250, 270), (290, 450)]), ("s.2", [(200, 220), (295, 430)])):
                for a, b in ex:
                    fh.write(gtf_line("chrS", "exon", a, b, "+", "s", tid))
        mid = os.path.join(self.tmp, "e2e_models.gtf")
        attach_utrs.main(["--braker", br, "--stringtie", stg, "--genome", self.fa, "--out", mid,
                          "--stats", os.path.join(self.tmp, "e2e_stats.tsv")])
        txs = al.read_gtf(mid)
        coding = [t for t in txs.values() if t.cds]
        self.assertEqual(sorted(t.attrs.get("cds_source") for t in coding), ["braker", "braker_fit"])
        for t in coding:
            self.assertEqual(t.phase5, 1, t.tid)
            self.assertEqual(t.cds, [(301, 403)], t.tid)
        out = os.path.join(self.tmp, "e2e_ann")
        fa.main(["--gtf", mid, "--genome", self.fa, "--outdir", out, "--prefix", "Q"])
        prots = read_fasta(os.path.join(out, "proteins.faa"))
        self.assertEqual([v[1] for v in prots.values()], ["P" * 33])
        st = {r["metric"]: r["value"] for r in read_tsv(os.path.join(out, "stats.tsv"))}
        self.assertEqual(st["cds_5prime_phase_trimmed"], "2")

    def test_projection_refuses_partial_parent(self):
        t = al.Tx("q.1", "q", "chrS", "+", [(301, 403)], [(301, 403)], phase5=1)
        self.assertIsNone(attach_utrs.project_cds([(290, 450)], t, self.genome))


# ----------------------------------------------------------------------------- transdecoder

class TestRescue(unittest.TestCase):
    """rescue_provisional.py: the rescue rule, append numbering and the id-stability check."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="st02_resc_")
        g = Synth({"chrR": 6000}, seed=7)
        g.plant("B1", "chrR", [(101, 400), (601, 900)], "+")          # BRAKER gene, intron 401-600
        g.plant("B2", "chrR", [(3001, 3300)], "+")                    # BRAKER gene, 3'UTR exon to 3400
        g.plant("Pss", "chrR", [(411, 470)], "+")                      # same-strand, nested in B1 intron
        g.plant("Pna", "chrR", [(481, 588)], "-")                      # antisense, nested in B1 intron
        g.plant("Pso", "chrR", [(1001, 1201)], "+")                    # UTR exon overlaps B1's span
        g.plant("Pfree", "chrR", [(2001, 2300)], "+")                  # intergenic, before B2
        g.plant("Pax", "chrR", [(3501, 3701)], "-")                    # exon overlaps B2 UTR, antisense
        cls.fa = os.path.join(cls.tmp, "genome.fa")
        g.write(cls.fa)
        cls.models = os.path.join(cls.tmp, "final_models.gtf")
        with open(cls.models, "w") as fh:
            for s, e in [(101, 400), (601, 900)]:
                fh.write(gtf_line("chrR", "exon", s, e, "+", "g1", "g1.t1"))
                fh.write(gtf_line("chrR", "CDS", s, e, "+", "g1", "g1.t1"))
            fh.write(gtf_line("chrR", "exon", 3001, 3400, "+", "g2", "g2.t1"))
            fh.write(gtf_line("chrR", "CDS", 3001, 3300, "+", "g2", "g2.t1"))
        prov_in = os.path.join(cls.tmp, "prov_in.gtf")
        with open(prov_in, "w") as fh:
            for gid, s, e, cs, ce, strand in [("PG1", 411, 470, 411, 470, "+"),
                                              ("PG2", 481, 588, 481, 588, "-"),
                                              ("PG3", 891, 1201, 1001, 1201, "+"),
                                              ("PG4", 2001, 2300, 2001, 2300, "+"),
                                              ("PG5", 3381, 3701, 3501, 3701, "-")]:
                fh.write(gtf_line("chrR", "exon", s, e, strand, gid, gid + ".1"))
                fh.write(gtf_line("chrR", "CDS", cs, ce, strand, gid, gid + ".1"))
            for s, e in [(1951, 2050), (2151, 2350)]:   # noncoding isoform of PG4
                fh.write(gtf_line("chrR", "exon", s, e, "+", "PG4", "PG4.2"))
        cls.prov = os.path.join(cls.tmp, "annotation", "provisional")
        fa.main(["--gtf", prov_in, "--genome", cls.fa, "--outdir", cls.prov, "--prefix", "AgraP",
                 "--source", "StringTie_TransDecoder"])
        cls.bo = os.path.join(cls.tmp, "annotation", "final_braker_only")
        fa.main(["--gtf", cls.models, "--genome", cls.fa, "--outdir", cls.bo, "--prefix", "AgraG",
                 "--source", "BRAKER3_StringTie"])
        cls.rg = os.path.join(cls.tmp, "rescued.gtf")
        cls.stats = os.path.join(cls.tmp, "rescue_stats.tsv")
        rp.main(["select", "--final-models", cls.models, "--provisional",
                 os.path.join(cls.prov, "genes.gtf"), "--out", cls.rg, "--stats", cls.stats])
        cls.final = os.path.join(cls.tmp, "annotation", "final")
        fa.main(["--gtf", cls.rg, "--genome", cls.fa, "--outdir", cls.final, "--prefix", "AgraG",
                 "--source", "BRAKER3_StringTie", "--source2", "StringTie_TransDecoder_rescue"])
        cls.table = os.path.join(cls.tmp, "rescued_genes.tsv")
        rp.main(["verify", "--before", cls.bo, "--after", cls.final, "--expect-rescued", "2",
                 "--table", cls.table, "--stats", cls.stats])
        cls.st = {r["metric"]: int(r["value"]) for r in read_tsv(cls.stats)}
        cls.info = {r["gene_id"]: r for r in read_tsv(os.path.join(cls.final, "gene_info.tsv"))}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_counts(self):
        st = self.st
        self.assertEqual(st["provisional_genes"], 5)
        self.assertEqual(st["excluded_a_same_strand_span_overlap"], 2)   # nested same strand, span overlap
        self.assertEqual(st["pass_a"], 3)
        self.assertEqual(st["excluded_b_opposite_strand_exon_overlap"], 1)
        self.assertEqual(st["rescued_genes"], 2)
        self.assertEqual(st["rescued_transcripts"], 3)
        self.assertEqual(st["rescued_transcripts_noncoding"], 1)
        self.assertEqual(st["final_genes"], 4)

    def test_append_numbering(self):
        rows = read_tsv(self.table)
        # the antisense intron-nested gene lies before B2 but is numbered after it
        self.assertEqual([(r["gene_id"], r["provisional_gene_id"]) for r in rows],
                         [("AgraG000003", "AgraP000002"), ("AgraG000004", "AgraP000004")])
        self.assertEqual((self.info["AgraG000003"]["start"], self.info["AgraG000003"]["strand"]),
                         ("481", "-"))
        self.assertEqual(self.info["AgraG000004"]["n_transcripts"], "2")
        ids = [r["gene_id"] for r in read_tsv(os.path.join(self.bo, "gene_info.tsv"))]
        self.assertEqual(ids, ["AgraG000001", "AgraG000002"])
        self.assertEqual(self.info["AgraG000002"]["start"], "3001")

    def test_sources_and_isoforms(self):
        src = {}
        bio = {}
        for line in lines_of(os.path.join(self.final, "genes.gtf")):
            f = line.split("\t")
            a = al.parse_attrs(f[8])
            if f[2] == "gene":
                src[a["gene_id"]] = f[1]
            if f[2] == "transcript":
                bio[a["transcript_id"]] = a["transcript_biotype"]
                self.assertEqual(f[8].count("representative"), 1)
        self.assertEqual(src, {"AgraG000001": "BRAKER3_StringTie", "AgraG000002": "BRAKER3_StringTie",
                               "AgraG000003": "StringTie_TransDecoder_rescue",
                               "AgraG000004": "StringTie_TransDecoder_rescue"})
        self.assertEqual(bio["AgraG000004.t2"], "noncoding_isoform")
        prot = read_fasta(os.path.join(self.final, "proteins.faa"))
        self.assertEqual(prot["AgraG000003"][1], self.__class__.prot_of("Pna"))

    @classmethod
    def prot_of(cls, name):
        # proteins planted with a fresh Synth of the same seed are identical
        g = Synth({"chrR": 6000}, seed=7)
        for n, segs, s in [("B1", [(101, 400), (601, 900)], "+"), ("B2", [(3001, 3300)], "+"),
                           ("Pss", [(411, 470)], "+"), ("Pna", [(481, 588)], "-"),
                           ("Pso", [(1001, 1201)], "+"), ("Pfree", [(2001, 2300)], "+"),
                           ("Pax", [(3501, 3701)], "-")]:
            g.plant(n, "chrR", segs, s)
        return g.prot[name]

    def test_unknown_strand_tested_on_both(self):
        f = {"b.1": al.Tx("b.1", "b", "c", "+", [(100, 200)], [(100, 200)])}
        p = {"p.1": al.Tx("p.1", "p", "c", ".", [(150, 160)], []),
             "q.1": al.Tx("q.1", "q", "c", ".", [(500, 600)], [])}
        keep, _, st = rp.select(f, p)
        self.assertEqual(keep, ["q"])
        self.assertEqual(st["provisional_genes_strand_unknown"], 2)

    def test_opposite_strand_span_only_is_rescued(self):
        # antisense gene spanning a host intron but touching none of its exons
        f = {"b.1": al.Tx("b.1", "b", "c", "+", [(100, 200), (900, 1000)], [(100, 200), (900, 1000)])}
        p = {"p.1": al.Tx("p.1", "p", "c", "-", [(150, 150 + 0), (300, 400)], [(300, 400)]),
             "q.1": al.Tx("q.1", "q", "c", "-", [(300, 400), (500, 600)], [(300, 400)])}
        keep, _, st = rp.select(f, p)
        self.assertEqual(keep, ["q"])
        self.assertEqual(st["excluded_b_opposite_strand_exon_overlap"], 1)

    def test_verify_detects_change(self):
        bad = os.path.join(self.tmp, "bad")
        shutil.copytree(self.final, bad)
        p = os.path.join(bad, "genes.gtf")
        txt = open(p).read().replace("\t601\t900\t", "\t601\t903\t", 1)
        open(p, "w").write(txt)
        with self.assertRaises(SystemExit):
            rp.main(["verify", "--before", self.bo, "--after", bad, "--expect-rescued", "2",
                     "--table", os.path.join(self.tmp, "x.tsv")])
        shutil.rmtree(bad)


class TestTransDecoder(unittest.TestCase):
    def test_mapping(self):
        tmp = tempfile.mkdtemp(prefix="st02_td_")
        try:
            stg = os.path.join(tmp, "st.gtf")
            with open(stg, "w") as fh:
                for s, e in [(101, 200), (301, 400)]:
                    fh.write(gtf_line("c", "exon", s, e, "+", "M1", "M1.1"))
                for s, e in [(101, 200), (301, 420)]:
                    fh.write(gtf_line("c", "exon", s, e, "+", "M1", "M1.2"))
                for s, e in [(1001, 1100), (1201, 1300)]:
                    fh.write(gtf_line("c", "exon", s, e, "-", "M2", "M2.1"))
                fh.write(gtf_line("c", "exon", 2001, 2300, ".", "M3", "M3.1"))
                for s, e in [(3001, 3100), (3201, 3300)]:
                    fh.write(gtf_line("c", "exon", s, e, "-", "M4", "M4.1"))
                fh.write(gtf_line("c", "exon", 150, 330, ".", "M5", "M5.1"))  # noncoding, joins M1
            gff = os.path.join(tmp, "td.gff3")
            rows = [("M1.1", 21, 140, "+"), ("M1.2", 11, 140, "+"), ("M2.1", 51, 170, "+"),
                    ("M3.1", 31, 270, "-"), ("M4.1", 11, 100, "-")]
            with open(gff, "w") as fh:
                for tid, s, e, strand in rows:
                    fh.write("%s\ttransdecoder\tmRNA\t1\t300\t.\t%s\t.\tID=%s.p1;Parent=x;Name=\"ORF type:complete\"\n"
                             % (tid, strand, tid))
                    fh.write("%s\ttransdecoder\tCDS\t%d\t%d\t.\t%s\t0\tID=cds.%s.p1;Parent=%s.p1\n"
                             % (tid, s, e, strand, tid, tid))
            out = os.path.join(tmp, "out.gtf")
            td.main(["--stringtie", stg, "--td-gff3", gff, "--out", out])
            t = al.read_gtf(out)
            self.assertEqual(t["M1.1"].cds, [(121, 200), (301, 340)])
            self.assertEqual(t["M1.1"].gid, t["M1.2"].gid)
            self.assertEqual(t["M1.2"].cds, [(111, 200), (301, 340)])
            # '-' transcript: cDNA 51..170 counts from 1300 downwards
            self.assertEqual(t["M2.1"].cds, [(1031, 1100), (1201, 1250)])
            self.assertEqual(t["M2.1"].strand, "-")
            # '.' transcript with ORF on cDNA minus strand -> genomic minus, forward coordinates
            self.assertEqual(t["M3.1"].cds, [(2031, 2270)])
            self.assertEqual(t["M3.1"].strand, "-")
            self.assertNotIn("M4.1", t)  # antisense to its splicing
            self.assertEqual(t["M5.1"].gid, t["M1.1"].gid)
            self.assertEqual(t["M5.1"].strand, "+")
            self.assertEqual(t["M5.1"].cds, [])
        finally:
            shutil.rmtree(tmp)


if __name__ == "__main__":
    unittest.main()
