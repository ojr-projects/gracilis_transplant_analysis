"""Tests for the fixes made in response to the first code audit (2026-12-21): precursor flanks,
star arms over all loci, the explicit Rfam check, the probability column of split_merge.py,
--genome required, family-name normalisation. Run from the stage dir:
python3 -m unittest discover -s tests -v"""
import io
import os
import sys
import tempfile
import types
import unittest
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "07_miRNA_counts"))
import count_mirnas  # noqa: E402
import curate  # noqa: E402
import rfam_check  # noqa: E402
import split_merge  # noqa: E402
from test_curate import CAND_COLS, LET7, LOOP, SCORE_HEADER  # noqa: E402

STAR = curate.revcomp(LET7)[2:22]
CORE = "AAGC" + LET7 + LOOP + STAR + "GCTT"   # let-7 on the 5' arm, star 3'


def write_genome(path, chroms):
    with open(path, "w") as fh, open(path + ".fai", "w") as fai:
        off = 0
        for c, s in chroms.items():
            h = f">{c}\n"
            off += len(h)
            lines = [s[i:i + 60] for i in range(0, len(s), 60)]
            fh.write(h + "\n".join(lines) + "\n")
            fai.write(f"{c}\t{len(s)}\t{off}\t60\t61\n")
            off += len(s) + len(lines)
    return curate.Fasta(path)


def cand(chrom, start0, core, strand, cid="x"):
    """miRDeep2-style candidate (0-based start, 1-based end)."""
    return {"id": cid, "chrom": chrom, "pstart": start0, "pend": start0 + len(core), "strand": strand,
            "precursor": core}


class Flanks(unittest.TestCase):
    def test_both_strands_and_clipping(self):
        L5, R5 = "ACGTACGTACGTAC", "TTGACCATGGTACA"      # 14 nt each side
        with tempfile.TemporaryDirectory() as d:
            g = write_genome(f"{d}/g.fa", {
                "plus": L5 + CORE + R5,
                "minus": L5 + curate.revcomp(CORE) + R5,
                "edge": "GAT" + CORE + "CC",                 # only 3 nt 5', 2 nt 3'
                "edgem": "GAT" + curate.revcomp(CORE) + "CC"})
            seq, f5, f3, gs, ge = curate.flank_precursor(cand("plus", 14, CORE, "+"), g, 0, 10)
            self.assertEqual((f5, f3, gs, ge), (10, 10, 5, 14 + len(CORE) + 10))
            self.assertEqual(seq, L5[-10:] + CORE + R5[:10])
            seq, f5, f3, _, _ = curate.flank_precursor(cand("minus", 14, CORE, "-"), g, 0, 10)
            self.assertEqual((f5, f3), (10, 10))
            # transcript orientation: 5' flank is the reverse complement of the right-hand genome
            self.assertEqual(seq, curate.revcomp(R5[:10]) + CORE + curate.revcomp(L5[-10:]))
            seq, f5, f3, gs, ge = curate.flank_precursor(cand("edge", 3, CORE, "+"), g, 0, 10)
            self.assertEqual((f5, f3, gs, ge), (3, 2, 1, 3 + len(CORE) + 2))
            self.assertEqual(seq, "GAT" + CORE + "CC")
            seq, f5, f3, _, _ = curate.flank_precursor(cand("edgem", 3, CORE, "-"), g, 0, 10)
            self.assertEqual((f5, f3), (2, 3))                # clipped ends swap on the minus strand
            self.assertEqual(seq, "GG" + CORE + "ATC")
            # 1-based coordinates give the same answer
            c1 = dict(cand("plus", 15, CORE, "+"), pend=14 + len(CORE))
            seq1, *_ = curate.flank_precursor(c1, g, 1, 10)
            self.assertEqual(seq1, L5[-10:] + CORE + R5[:10])
            with self.assertRaises(ValueError):            # wrong coordinates: interior check fails
                curate.flank_precursor(cand("plus", 13, CORE, "+"), g, 0, 10)
            self.assertEqual(curate.flank_precursor(cand("plus", 14, CORE, "+"), None, 0, 10)[:3],
                             (CORE, 0, 0))

    def test_stage07_counts_3prime_extension_past_core(self):
        """The audit's critical finding: a 3p mature flush with the consensus precursor end loses
        its 3'-extended isomiRs in stage 07 unless the precursor carries genomic flank."""
        mat3 = STAR                                         # treat the 3' arm as the counted miRNA
        core = CORE[:CORE.index(STAR) + len(STAR)]          # consensus ends exactly at the arm end
        right = "AGTCCA" + "T" * 10
        with tempfile.TemporaryDirectory() as d:
            g = write_genome(f"{d}/g.fa", {"s": "C" * 12 + core + right})
            seq, f5, f3, _, _ = curate.flank_precursor(cand("s", 12, core, "+"), g, 0, 10)
            i = core.find(mat3)
            iso = mat3 + "AG"                                # +2 nt templated 3' extension
            old, _ = count_mirnas.build_keys({"p": core}, [("m", "p", i + 1, i + len(mat3))])
            new, _ = count_mirnas.build_keys({"p": seq}, [("m", "p", f5 + i + 1, f5 + i + len(mat3))])
            self.assertNotIn(iso, old)
            self.assertIn(iso, new)
            self.assertIn(mat3, new)


def args(**kw):
    a = dict(keep_rfam=False, require_randfold=True, min_score=4.0, rescue_min_score=1.0, min_identity=0.75,
             min_star_reads=5, min_star_len=18, flank=10, rfam_policy="drop")
    a.update(kw)
    return types.SimpleNamespace(**a)


def mk(cid, score, mature, star, star_reads, chrom="c", start0=0, total=1000):
    core = "AAGC" + mature + LOOP + star + "GCTT"
    return {"id": cid, "section": "novel", "score": score, "prob": "NA", "rfam": "-", "total": total,
            "mature_reads": total - star_reads, "loop_reads": 0, "star_reads": star_reads, "randfold": "yes",
            "mirdeep_ref": "-", "mirdeep_seed_example": "-", "mature": mature, "star": star, "precursor": core,
            "coord": "", "chrom": chrom, "pstart": start0, "pend": start0 + len(core), "strand": "+"}


NOV = "ACGTTGCAAGCTAGGCTTACGA"
S1 = "TCGTAAGCCTAGCTTGCAACGA"
S2 = "TCGTAAGCCTAGGTTGCAACGT"    # a different star on a paralogous locus


class StarArms(unittest.TestCase):
    def run_c(self, cands, **kw):
        recs, precs, pmap, summ, _ = curate.curate(cands, curate.RefIndex([]), args(**kw), base1=0)
        return {r["id"]: r for r in recs}, pmap, dict(summ)

    def test_identical_stars_summed_and_loci_exact(self):
        r, _, _ = self.run_c([mk("a", 9, NOV, S1, 4, start0=0), mk("b", 8, NOV, S1, 3, start0=500),
                              mk("c", 7, NOV, S2, 2, start0=900)])
        # 4 + 3 star reads pass 5 only when summed; S2 (2 reads) is not emitted
        self.assertEqual(r["Agra-miR-N1-3p"]["read_count"], 7)
        self.assertEqual(r["Agra-miR-N1-3p"]["n_loci"], 2)
        self.assertEqual(len(r["Agra-miR-N1-3p"]["loci"].split(";")), 2)
        self.assertEqual(r["Agra-miR-N1-5p"]["n_loci"], 3)
        self.assertEqual(len(r), 2)

    def test_distinct_star_on_other_locus(self):
        r, pmap, summ = self.run_c([mk("a", 9, NOV, S1, 2, start0=0), mk("b", 8, NOV, S2, 40, start0=500)])
        # representative's star has 2 reads (dropped); the other locus's star is emitted
        self.assertEqual(sorted(r), ["Agra-miR-N1-3p", "Agra-miR-N1-5p"])
        self.assertEqual(r["Agra-miR-N1-3p"]["sequence"], S2)
        self.assertEqual(r["Agra-miR-N1-3p"]["mirdeep2_ids"], "b")
        r, pmap, summ = self.run_c([mk("a", 9, NOV, S1, 20, start0=0), mk("b", 8, NOV, S2, 40, start0=500)])
        self.assertEqual(r["Agra-miR-N1-3p"]["sequence"], S1)          # representative's star keeps the name
        self.assertEqual(r["Agra-miR-N1-3p.2"]["sequence"], S2)
        self.assertEqual(r["Agra-miR-N1-3p.2"]["n_loci"], 1)
        self.assertEqual(summ["emitted_star_arms_additional_sequences"], 1)
        self.assertEqual(sorted((m, p) for m, p, *_ in pmap if m.endswith("3p.2")), [("Agra-miR-N1-3p.2", "Agra-miR-N1.L2")])

    def test_aliased_star_id_not_reused(self):
        """Confirmation round 1: a star merged into another miRNA as an alias keeps its id; the
        group's next distinct star takes .2 instead of the same id."""
        MB = "GGATCCTTAGACGATACGGATC"
        r, _, summ = self.run_c([mk("a", 9, NOV, S1, 20, start0=0),
                                 mk("b", 8, MB, NOV, 30, start0=500),     # star == group a's mature
                                 mk("c", 7, MB, S2, 40, start0=900)])     # a distinct star
        ids = set(r)
        aliases = {x for v in r.values() for x in v["aliases"]}
        self.assertFalse(ids & aliases, ids & aliases)
        self.assertIn("Agra-miR-N2-3p", aliases)
        self.assertEqual(r["Agra-miR-N2-3p.2"]["sequence"], S2)
        self.assertNotIn("Agra-miR-N2-3p", ids)

    def test_core_precursor_header_is_core_interval(self):
        L5, R5 = "ACGTACGTACGTAC", "TTGACCATGGTACA"
        with tempfile.TemporaryDirectory() as d:
            for strand, body in (("+", CORE), ("-", curate.revcomp(CORE))):
                g = write_genome(f"{d}/g{len(strand + body) % 7}{strand == '+'}.fa", {"c": L5 + body + R5})
                c = mk("a", 9, LET7, STAR, 20, start0=14)
                c.update(precursor=CORE, pend=14 + len(CORE), strand=strand)
                _, precs, _, _, _ = curate.curate([c], curate.RefIndex([]), args(), base1=0, genome=g)
                pid, desc, seq, core, core_desc = precs[0]
                self.assertTrue(desc.startswith(f"c:5-{14 + len(CORE) + 10}:{strand} "), desc)
                self.assertTrue(core_desc.startswith(f"c:15-{14 + len(CORE)}:{strand} "), core_desc)
                self.assertNotIn("flank5=", core_desc)
                self.assertEqual(len(core), 14 + len(CORE) - 15 + 1)


class Rfam(unittest.TestCase):
    def test_classes(self):
        c = rfam_check.rfam_class
        self.assertEqual(c("X07545.1/503-621_RF00001;5S_rRNA;"), "rRNA")
        self.assertEqual(c("M37162.1/1130-1060_RF00005;tRNA;"), "tRNA")
        self.assertEqual(c("AB1.1/1-80_RF00027;let-7;"), "miRNA")
        self.assertEqual(c("AB1.1/1-80_RF00103;mir-1;"), "miRNA")
        self.assertEqual(c("AB1.1/1-80_RF00004;U2;"), "snRNA")
        self.assertEqual(c("AB1.1/1-80_RF00012;U3;"), "snoRNA")
        self.assertEqual(c("AB1.1/1-80_RF00096;SNORD3;"), "snoRNA")

    def test_check_and_curate_policy(self):
        with tempfile.TemporaryDirectory() as d:
            cands = [mk("a", 9, NOV, S1, 20, start0=0), mk("b", 8, LET7, STAR, 20, start0=500),
                     mk("c", 7, "GGCATTCAGGATCCAATGCAAT", "ATTGCATTGGATCCTGAATGCC", 20, start0=900)]
            q = f"{d}/q.fa"
            rfam_check.write_query(cands, q)
            names = [n for n, _ in curate.read_fasta(q)]
            self.assertEqual(names[:4], ["P:a", "M:a", "S:a", "L:a"])  # loop (19 nt) > 15 included
            with open(f"{d}/x.bwt", "w") as fh:
                fh.write("S:a\t+\tM1.1/1-70_RF00005;tRNA;\t3\tACGT\tIIII\t0\t\n")
                fh.write("S:a\t+\tM2.1/1-70_RF00005;tRNA;\t9\tACGT\tIIII\t0\t\n")
                fh.write("L:b\t+\tX1.1/1-99_RF00177;SSU_rRNA_5;\t3\tACGT\tIIII\t0\t\n")
                fh.write("M:c\t+\tAB1.1/1-80_RF00027;let-7;\t3\tACGT\tIIII\t0\t\n")
            hits = rfam_check.parse_bwt(f"{d}/x.bwt")
            self.assertEqual(hits[("a", "star", "tRNA")][0], 2)
            # write via main (no bowtie: --bwt), then curate with the hits
            import csv as _csv
            res = f"{d}/r.csv"
            with open(res, "w") as fh:
                fh.write(SCORE_HEADER + "\n\nnovel miRNAs predicted by miRDeep2\n" + "\t".join(CAND_COLS) + "\n")
                for c in cands:
                    fh.write("\t".join([c["id"], str(c["score"]), "", "-", "1000", "980", "0", "20", "yes", "-", "-",
                                        "-", "-", c["mature"], c["star"], c["precursor"],
                                        f"c:{c['pstart']}..{c['pend']}:+"]) + "\n")
            rfam_check.main(["--result-csv", res, "--bwt", f"{d}/x.bwt", "--workdir", d, "--out", f"{d}/h.tsv"])
            rows = list(_csv.DictReader(open(f"{d}/h.tsv"), delimiter="\t"))
            self.assertEqual(len(rows), 3)
            rh = curate.read_rfam_hits(f"{d}/h.tsv")
            recs, _, _, summ, rrows = curate.curate([dict(c) for c in cands], curate.RefIndex([]), args(), 0,
                                                    None, rh)
            ids = {r["mirdeep2_ids"]: r for r in recs}
            self.assertNotIn("a", ids)                              # star hits tRNA -> dropped
            self.assertEqual(ids["b"]["rfam_check"], "loop:rRNA")   # loop-only -> flagged, kept
            self.assertIn("c", ids)                                 # miRNA family hit never drops
            self.assertEqual(dict(summ)["after_rfam_check"], 2)
            self.assertEqual(sorted(r[-1] for r in rrows), ["dropped", "flagged", "kept_mirna_family"])
            recs, *_ = curate.curate([dict(c) for c in cands], curate.RefIndex([]), args(rfam_policy="flag"), 0,
                                     None, rh)
            self.assertEqual(len({r["mirdeep2_ids"] for r in recs}), 3)


class ProbAndArgs(unittest.TestCase):
    def test_blank_probability_filled_and_clamped(self):
        from test_split import HDR, SH
        with tempfile.TemporaryDirectory() as d:
            a = f"{d}/a.csv"
            with open(a, "w") as fh:
                fh.write("\t".join(SH) + "\n\n\n\nnovel miRNAs predicted by miRDeep2\n" + "\t".join(HDR) + "\n")
                for cid, sc in (("s_1", "4.7"), ("s_2", "25000.5"), ("s_3", "-12.2"), ("s_4", "x")):
                    fh.write("\t".join([cid, sc, ""] + ["-"] * 14) + "\n")
            sv = f"{d}/survey.csv"
            with open(sv, "w") as fh:
                fh.write("\t".join(SH) + "\n")
                for s in range(10, -11, -1):
                    fh.write(f"{s}\t3\t1 +/- 0\t2 +/- 0 ({50 + s} +/- 1%)\t0\t0\t0 (0%)\t3\t3\n")
            out = f"{d}/m.csv"
            with redirect_stdout(io.StringIO()):
                split_merge.main(["--chunk-csv", a, "--survey", sv, "--out", out, "--stats", f"{d}/st.tsv"])
            rows = [l.split("\t") for l in open(out) if l.startswith("s_")]
            self.assertEqual({r[0]: r[2] for r in rows},
                             {"s_1": "54 +/- 1%", "s_2": "60 +/- 1%", "s_3": "40 +/- 1%", "s_4": "NA"})
            self.assertIn("probability_filled_rows\t3", open(f"{d}/st.tsv").read())

    def test_genome_required(self):
        with tempfile.TemporaryDirectory() as d, self.assertRaises(SystemExit):
            with redirect_stdout(io.StringIO()), open(os.devnull, "w") as dn:
                old, sys.stderr = sys.stderr, dn
                try:
                    curate.main(["--result-csv", f"{d}/none.csv", "--outdir", d])
                finally:
                    sys.stderr = old

    def test_family_names(self):
        f = curate.family_from_name
        self.assertEqual(f("Efe-Novel-1_5p", "mirgenedb"), "Efe-Novel-1")
        self.assertEqual(f("dme-miR-iab-4-5p", "mirbase"), "Mir-iab-4")


if __name__ == "__main__":
    unittest.main()
