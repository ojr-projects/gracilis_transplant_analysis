"""Unit tests for count_mirnas.py. Run from the stage dir: python3 -m unittest discover -s tests -v"""
import gzip
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import count_mirnas as cm  # noqa: E402

MAT = "TGAGGTAGTAGGTTGTATAGTT"      # 22 nt at precursor 11..32
STAR = "CTATACAACCTACTACCTCA"       # 20 nt at precursor 52..71
P1 = "AAAAGGGCCC" + MAT + "GTTTAAGCTTAAACTTGAC" + STAR + "CCCAAAATTT"
P2 = "CCCCTTTGGG" + MAT + "ATCGATCGATCGATCGATC" + "GGGGGGGGGGGGGGGGGGGG" + "TTTTTTTTTT"
P3 = "GGGGCCCCAA" + "TGGAATGTAAAGAAGTATGTAT" + "ACGT" * 10


def fq(seqs):
    return "".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(seqs))


class Keys(unittest.TestCase):
    def setUp(self):
        precs = {"a.L1": P1, "a.L2": P2, "b.L1": P3}
        arms = [("let-5p", "a.L1", 11, 32), ("let-3p", "a.L1", 52, 71), ("let-5p", "a.L2", 11, 32),
                ("mir1-5p", "b.L1", 11, 32)]
        self.assertEqual(P1[10:32], MAT)
        self.assertEqual(P1[51:71], STAR)
        cm.EXACT, cm.MM = cm.build_keys(precs, arms)

    def test_exact_and_isomirs(self):
        self.assertEqual(cm.assign(MAT), ("let-5p", "exact"))
        self.assertEqual(cm.assign(MAT[:-3]), ("let-5p", "exact"))          # 3' trimmed 3 nt
        self.assertEqual(cm.assign(MAT + "GTT"), ("let-5p", "exact"))       # 3' extended from P1
        self.assertEqual(cm.assign(MAT + "ATC"), ("let-5p", "exact"))       # 3' extended from P2 (other locus)
        self.assertEqual(cm.assign("CC" + MAT), ("let-5p", "exact"))        # 5' extended 2
        self.assertEqual(cm.assign(MAT[2:]), ("let-5p", "exact"))           # 5' trimmed 2
        self.assertEqual(cm.assign(MAT[3:]), (None, None))                  # 5' shift 3: out
        self.assertEqual(cm.assign("GCC" + MAT), (None, None))              # 5' extension 3: out
        self.assertEqual(cm.assign(MAT + "GTTTAA"), (None, None))           # 3' +6: out
        self.assertEqual(cm.assign(STAR), ("let-3p", "exact"))

    def test_mismatch(self):
        mm = MAT[:5] + ("A" if MAT[5] != "A" else "C") + MAT[6:]
        self.assertEqual(cm.assign(mm), ("let-5p", "1mm"))
        mm2 = mm[:10] + ("A" if mm[10] != "A" else "C") + mm[11:]
        self.assertEqual(cm.assign(mm2), (None, None))

    def test_no_mismatch_mode(self):
        cm.EXACT, cm.MM = cm.build_keys({"a.L1": P1}, [("let-5p", "a.L1", 11, 32)], mismatches=0)
        self.assertEqual(cm.MM, {})

    def test_ambiguous(self):
        # two miRNAs whose windows produce the same sequence
        cm.EXACT, cm.MM = cm.build_keys({"x": "GG" + MAT + "GG", "y": "TT" + MAT + "TT"},
                                        [("m1", "x", 3, 24), ("m2", "y", 3, 24)])
        self.assertEqual(cm.assign(MAT), (None, "ambiguous"))
        self.assertEqual(cm.assign("GG" + MAT), ("m1", "exact"))


class EndToEnd(unittest.TestCase):
    def test_cli(self):
        with tempfile.TemporaryDirectory() as d:
            with open(f"{d}/m.fa", "w") as fh:
                fh.write(f">let-5p\n{MAT}\n>let-3p\n{STAR}\n>mir1-5p\nTGGAATGTAAAGAAGTATGTAT\n")
            with open(f"{d}/p.fa", "w") as fh:
                fh.write(f">a.L1 chr1:1-80:+\n{P1}\n>a.L2 x\n{P2}\n>b.L1 y\n{P3}\n")
            with open(f"{d}/map.tsv", "w") as fh:
                fh.write("mirna\tprecursor_id\tstart\tend\nlet-5p\ta.L1\t11\t32\nlet-3p\ta.L1\t52\t71\n"
                         "let-5p\ta.L2\t11\t32\nmir1-5p\tb.L1\t11\t32\n")
            with open(f"{d}/sheet.tsv", "w") as fh:
                fh.write("library\tassay\nRNA_X\tRNA\nmiRNA_A\tmiRNA\nmiRNA_B\tmiRNA\n")
            os.makedirs(f"{d}/trim")
            with gzip.open(f"{d}/trim/miRNA_A_R1.fastq.gz", "wt") as fh:
                fh.write(fq([MAT] * 5 + [MAT + "ATC"] * 2 + [STAR] + ["ACGTACGTACGTACGTACGT"] * 3 + ["NNN" + MAT]))
            with gzip.open(f"{d}/trim/miRNA_B_R1.fastq.gz", "wt") as fh:
                fh.write(fq(["TGGAATGTAAAGAAGTATGTAT"] * 4))
            cm.main(["--mirnas", f"{d}/m.fa", "--precursors", f"{d}/p.fa", "--map", f"{d}/map.tsv",
                     "--sample-sheet", f"{d}/sheet.tsv", "--reads-dir", f"{d}/trim", "--threads", "2",
                     "--out-counts", f"{d}/c.tsv", "--out-summary", f"{d}/s.tsv", "--out-unassigned", f"{d}/u.tsv",
                     "--out-inputs", f"{d}/i.tsv"])
            inp = dict(l.rstrip("\n").split("\t") for l in open(f"{d}/i.tsv"))
            self.assertEqual(inp["mirnas_fa_md5"], cm.md5(f"{d}/m.fa"))
            self.assertEqual(inp["n_mirnas"], "3")
            rows = [l.rstrip("\n").split("\t") for l in open(f"{d}/c.tsv")]
            self.assertEqual(rows, [["mirna", "miRNA_A", "miRNA_B"], ["let-5p", "7", "0"], ["let-3p", "1", "0"],
                                    ["mir1-5p", "0", "4"]])
            s = [l.rstrip("\n").split("\t") for l in open(f"{d}/s.tsv")]
            self.assertEqual(s[1][:7], ["miRNA_A", "12", "11", "8", "8", "0", "0"])
            self.assertEqual(s[1][7], str(round(8 / 12, 4)))
            u = [l.rstrip("\n").split("\t") for l in open(f"{d}/u.tsv")]
            self.assertEqual(u[1], ["ACGTACGTACGTACGTACGT", "3"])



class Validation(unittest.TestCase):
    def test_map_must_match_mirnas(self):
        precs = {"a": P1}
        cm.check_arms(["x"], [("x", "a", 11, 32)], precs)  # ok
        for mirnas, arms in ((["x"], [("x", "a", 11, 32), ("extra", "a", 52, 71)]),   # extra id
                             (["x", "y"], [("x", "a", 11, 32)]),                      # unmapped curated
                             (["x"], [("x", "zz", 11, 32)]),                          # unknown precursor
                             (["x", "x"], [("x", "a", 11, 32)])):                     # duplicate id
            with self.assertRaises(SystemExit):
                cm.check_arms(mirnas, arms, precs)

    def test_bad_coordinates(self):
        for s1, e1 in ((0, 10), (20, 10), (70, 200)):
            with self.assertRaises(ValueError):
                cm.build_keys({"a": P1}, [("x", "a", s1, e1)])

    def test_worker_refuses_empty_keys(self):
        saved = cm.EXACT
        cm.EXACT = {}
        try:
            with self.assertRaises(RuntimeError):
                cm.count_library("/nonexistent.fastq.gz")
        finally:
            cm.EXACT = saved

if __name__ == "__main__":
    unittest.main()
