"""Unit tests for stage 06 (stdlib only). Run: python3 -m unittest discover -s tests -v"""
import gzip
import os
import random
import sys
import tempfile
import unittest
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import build_network  # noqa: E402
import null_shuffled_seeds as null  # noqa: E402
import parse_miranda  # noqa: E402
import scan_seed_sites  # noqa: E402
import seedlib  # noqa: E402

LET7A = "UGAGGUAGUAGGUUGUAUAGUU"
MIR1 = "UGGAAUGUAAAGAAGUAUGUAU"
MIR124 = "UAAGGCACGCGGUGAAUGCC"


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)


def read_tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(h, line.rstrip("\n").split("\t"))) for line in fh]


class SiteStrings(unittest.TestCase):
    """Hand-worked: let-7a nt2-8 = GAGGUAG -> site CUACCUC + A (TargetScan: CUACCUCA)."""

    def test_let7(self):
        s = seedlib.site_strings(LET7A)
        self.assertEqual(seedlib.seed(LET7A), "GAGGTAG")
        self.assertEqual(s["8mer"], "CTACCTCA")
        self.assertEqual(s["7mer-m8"], "CTACCTC")
        self.assertEqual(s["7mer-A1"], "TACCTCA")
        self.assertEqual(s["6mer"], "TACCTC")

    def test_mir1(self):  # nt2-8 GGAAUGU -> ACAUUCC + A
        self.assertEqual(seedlib.site_strings(MIR1)["8mer"], "ACATTCCA")

    def test_mir124(self):  # nt2-8 AAGGCAC -> GUGCCUU + A
        self.assertEqual(seedlib.site_strings(MIR124)["8mer"], "GTGCCTTA")
        self.assertEqual(seedlib.site_strings(MIR124)["7mer-A1"], "TGCCTTA")


class Scan(unittest.TestCase):
    def sites(self, utr, mir=LET7A, six=True):
        core, m8 = seedlib.site_keys(mir)
        return list(seedlib.scan(utr, core, m8, six))

    def test_each_type_once(self):
        # 1-based:      1234567890123456789012345678901234567890123456789012345
        utr = ("GG" + "CTACCTCA" + "GGG" + "CTACCTCG" + "GGG" + "GTACCTCA" + "GGG" + "GTACCTCG" + "GG")
        got = self.sites(utr)
        self.assertEqual(got, [(2, 10, "8mer"), (13, 20, "7mer-m8"), (25, 32, "7mer-A1"), (36, 42, "6mer")])
        self.assertEqual(utr[2:10], "CTACCTCA")
        self.assertEqual(utr[13:20], "CTACCTC")
        self.assertEqual(utr[25:32], "TACCTCA")

    def test_antisense_not_found(self):
        # the miRNA's own seed (= reverse complement of a site) must not be called
        utr = "GGG" + seedlib.revcomp("CTACCTCA") + "GGG" + seedlib.to_dna(LET7A) + "GG"
        self.assertEqual(self.sites(utr), [])

    def test_boundaries(self):
        self.assertEqual(self.sites("TACCTCAGG"), [(0, 7, "7mer-A1")])
        self.assertEqual(self.sites("GGCTACCTC"), [(2, 9, "7mer-m8")])
        self.assertEqual(self.sites("TACCTC"), [(0, 6, "6mer")])
        self.assertEqual(self.sites("TACCTC", six=False), [])

    def test_rna_input_and_lowercase(self):
        self.assertEqual(seedlib.site_keys("ugagguaguagguuguauaguu"), seedlib.site_keys(LET7A))

    def test_concat_no_cross_gene_sites(self):
        targets = [("g1", "evidence", "GGGCTACCTC"), ("g2", "inferred", "AGGG"),
                   ("g3", "NA", "CTACCTCAGG")]
        rows = list(scan_seed_sites.scan_region([("let-7", seedlib.to_dna(LET7A))], targets, "utr3"))
        # g1 ends with 7mer-m8 (the following A belongs to g2 and must not make it an 8mer)
        self.assertEqual(rows, [["let-7", "g1", "utr3", 4, 10, "7mer-m8", "evidence"],
                                ["let-7", "g3", "utr3", 1, 8, "8mer", "NA"]])

    def test_cli_and_shared_seed(self):
        with tempfile.TemporaryDirectory() as d:
            write(f"{d}/m.fa", f">a\n{LET7A}\n>b\nUGAGGUAGAAAAAAAAAAAAA\n>c\n{MIR1}\n")
            write(f"{d}/u.fa", ">AgraG000001 utr3_source=evidence\nAACTACCTCAAA\nACATTCCAT\n"
                               ">AgraG000002 utr3_source=inferred\nTTTT\n")
            write(f"{d}/cds.fa", ">AgraG000002.t1\nCTACCTCAGG\n")
            scan_seed_sites.main(["--mirnas", f"{d}/m.fa", "--utr3", f"{d}/u.fa", "--out", f"{d}/s.tsv.gz",
                                  "--cds", f"{d}/cds.fa", "--out-other", f"{d}/o.tsv.gz"])
            rows = read_tsv(f"{d}/s.tsv.gz")
            got = sorted((r["mirna"], r["gene_id"], r["utr_pos"], r["site_type"], r["utr3_source"]) for r in rows)
            self.assertEqual(got, [("a", "AgraG000001", "3", "8mer", "evidence"),
                                   ("b", "AgraG000001", "3", "8mer", "evidence"),
                                   ("c", "AgraG000001", "13", "8mer", "evidence")])
            other = read_tsv(f"{d}/o.tsv.gz")
            self.assertEqual({(r["mirna"], r["gene_id"], r["region"]) for r in other},
                             {("a", "AgraG000002", "cds"), ("b", "AgraG000002", "cds")})


class Shuffle(unittest.TestCase):
    def test_dinuc_preserved(self):
        rng = random.Random(1)
        for _ in range(300):
            s = "".join(rng.choice("ACGT") for _ in range(rng.randint(3, 25)))
            t = null.dinuc_shuffle(s, rng)
            self.assertEqual(Counter(zip(s, s[1:])), Counter(zip(t, t[1:])))
            self.assertEqual((s[0], s[-1]), (t[0], t[-1]))

    def test_dinuc_varies(self):
        rng = random.Random(2)
        s = seedlib.to_dna(LET7A)
        self.assertGreater(len({null.dinuc_shuffle(s, rng) for _ in range(200)}), 50)

    def test_controls_avoid_real_seeds_and_reproducible(self):
        s = seedlib.to_dna(LET7A)
        real = {seedlib.seed(s), seedlib.seed(seedlib.to_dna(MIR1))}
        a = null.make_controls("let-7", s, 50, real, 7)
        b = null.make_controls("let-7", s, 50, real, 7)
        self.assertEqual(a, b)
        self.assertEqual(len(a), 50)
        self.assertTrue(all(seedlib.seed(c) not in real for _, c in a))

    def test_mono_fallback(self):
        # AAAAAAAAT: every dinucleotide shuffle is identical -> must fall back or drop
        s = "AAAAAAAAAT"
        ctl = null.make_controls("x", s, 5, {seedlib.seed(s)}, 1, max_tries=10)
        self.assertTrue(all(m == "mono" for m, _ in ctl))
        self.assertTrue(all(seedlib.seed(c) != seedlib.seed(s) for _, c in ctl))


class NullIndexMatchesScanner(unittest.TestCase):
    def test_random(self):
        rng = random.Random(3)
        targets = [(f"g{i}", "evidence", "".join(rng.choice("ACGT") for _ in range(rng.randint(5, 400))))
                   for i in range(300)]
        mirnas = [(f"m{i}", "".join(rng.choice("ACGT") for _ in range(22))) for i in range(40)]
        # plant guaranteed sites incl. at sequence edges
        core, m8 = seedlib.site_keys(mirnas[0][1])
        targets.append(("edge1", "evidence", core + "A" + "CC"))
        targets.append(("edge2", "evidence", "CC" + m8 + core))
        idx = null.UTRIndex(targets)
        rows = list(scan_seed_sites.scan_region(mirnas, targets, "utr3", include_6mer=True))
        for mid, seq in mirnas:
            mine = [r for r in rows if r[0] == mid]
            c = idx.site_counts(seq)
            for t in ("8mer", "7mer-m8", "7mer-A1", "6mer"):
                self.assertEqual(c[t], sum(1 for r in mine if r[5] == t), (mid, t))
            genes = {r[1] for r in mine if r[5] in seedlib.CANONICAL}
            self.assertEqual(idx.target_count(seq), len(genes))

    def test_run_outputs(self):
        rng = random.Random(4)
        targets = [(f"g{i}", "evidence", "".join(rng.choice("ACGT") for _ in range(300))) for i in range(50)]
        mirnas = [("a", seedlib.to_dna(LET7A)), ("b", seedlib.to_dna(MIR1))]
        per, ctl, _ = null.run(mirnas, targets, 20, 5)
        self.assertEqual([r[0] for r in per], ["a", "b", "ALL"])
        self.assertEqual(len(ctl), 40)
        self.assertEqual(per[-1][5], per[0][5] + per[1][5])


class Miranda(unittest.TestCase):
    def test_parse(self):
        line = ">Agra-miR-N1-5p\tAgraG000001\t152.00\t-18.40\t2 20\t101 123\t20\t75.00%\t80.00%\n"
        self.assertEqual(parse_miranda.parse_line(line),
                         ["Agra-miR-N1-5p", "AgraG000001", 152.0, -18.4, 2, 20, 101, 123, 20])
        self.assertIsNone(parse_miranda.parse_line(">>Agra-miR-N1-5p\tAgraG000001\t152.00\t-18.40\t152\t-18.4\t1\t22\t500\t 101"))
        self.assertIsNone(parse_miranda.parse_line("   Query:    3' ggUAUGAAG 5'"))


class Network(unittest.TestCase):
    def test_edges(self):
        S = lambda m, g, p, e, t, src="evidence": {  # noqa: E731
            "mirna": m, "gene_id": g, "region": "utr3", "utr_pos": str(p), "utr_end": str(e),
            "site_type": t, "utr3_source": src}
        sites = [S("a", "g1", 10, 17, "8mer"), S("a", "g1", 50, 56, "7mer-m8"), S("a", "g2", 5, 11, "7mer-A1", "inferred"),
                 S("b", "g1", 30, 35, "6mer"), S("b", "g3", 1, 7, "7mer-A1")]
        hits = {("a", "g1"): [(1, 15, 150.0, -20.0), (45, 70, 160.0, -12.0)],  # both overlap >=6
                ("a", "g2"): [(9, 30, 170.0, -30.0)],                          # overlap 3 nt -> ignored
                ("b", "g3"): [(2, 22, 141.0, -16.0)]}
        ann = []
        edges = build_network.build_edges(sites, hits, 6, ann)
        rows = sorted(build_network.edge_row(m, g, ed) for (r, m, g), ed in edges.items())
        self.assertEqual(rows, [
            ["a", "g1", 2, "8mer,7mer-m8", "160", "-20", "evidence", 1, 1, 0, 2],
            ["a", "g2", 1, "7mer-A1", "NA", "NA", "inferred", 0, 0, 1, 0],
            ["b", "g3", 1, "7mer-A1", "141", "-16", "evidence", 0, 0, 1, 1]])
        self.assertEqual(len(ann), 5)
        summ = dict(((s, m), v) for s, m, v in build_network.summarise(rows, 2, 3))
        self.assertEqual(summ[("counts", "edges")], 3)
        self.assertEqual(summ[("counts", "mirnas_with_target")], 2)
        self.assertEqual(summ[("counts", "genes_with_mirna")], 3)
        self.assertEqual(summ[("counts", "edges_utr3_evidence_only")], 2)
        self.assertEqual(summ[("counts", "edges_with_miranda_support")], 2)
        self.assertEqual(summ[("old_network_reference", "edges")], 15381)

    def test_cli_end_to_end(self):
        with tempfile.TemporaryDirectory() as d:
            write(f"{d}/m.fa", f">a\n{LET7A}\n>c\n{MIR1}\n")
            write(f"{d}/u.fa", ">g1 utr3_source=evidence\nAACTACCTCAAAACATTCCATTTGG\n>g2 utr3_source=inferred\nGGGG\n")
            scan_seed_sites.main(["--mirnas", f"{d}/m.fa", "--utr3", f"{d}/u.fa", "--out", f"{d}/s.tsv.gz"])
            write(f"{d}/mir.txt", ">a\tg1\t150.00\t-20.00\t2 21\t1 12\t20\t70.00%\t75.00%\n")
            parse_miranda.main(["x", f"{d}/mir.txt", f"{d}/mir.tsv.gz"])
            build_network.main(["--sites", f"{d}/s.tsv.gz", "--miranda", f"{d}/mir.tsv.gz", "--mirnas", f"{d}/m.fa",
                                "--utr3", f"{d}/u.fa", "--out-edges", f"{d}/e.tsv", "--out-sites", f"{d}/sa.tsv.gz",
                                "--out-summary", f"{d}/sum.tsv"])
            e = read_tsv(f"{d}/e.tsv")
            self.assertEqual([(r["mirna"], r["gene_id"], r["best_miranda_score"]) for r in e],
                             [("a", "g1", "150"), ("c", "g1", "NA")])
            self.assertEqual(list(e[0].keys())[:7], ["mirna", "gene_id", "n_sites", "site_types",
                                                     "best_miranda_score", "best_energy", "utr3_source"])
            null.main(["--mirnas", f"{d}/m.fa", "--utr3", f"{d}/u.fa", "--n", "10", "--out", f"{d}/n.tsv",
                       "--out-controls", f"{d}/c.tsv.gz"])
            n = read_tsv(f"{d}/n.tsv")
            self.assertEqual(n[-1]["mirna"], "ALL")
            self.assertEqual(n[0]["real_sites"], "1")


if __name__ == "__main__":
    unittest.main()
