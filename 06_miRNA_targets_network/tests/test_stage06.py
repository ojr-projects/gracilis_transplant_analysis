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
import enrichment_by_class  # noqa: E402
import mirna_classes  # noqa: E402
import null_shuffled_seeds as null  # noqa: E402
import parse_miranda  # noqa: E402
import plot_degree_distribution  # noqa: E402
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
        per, ctl, rules, idx = null.run(mirnas, targets, 20, 5)
        self.assertEqual([r[0] for r in per], ["a", "b", "ALL"])
        self.assertEqual(len(ctl), 40)
        self.assertEqual(per[-1][5], per[0][5] + per[1][5])
        self.assertEqual(len(per[0]), len(null.COLS))
        self.assertEqual(len(ctl[0]), len(null.CTL_COLS))
        R = {r[0]: r for r in rules}
        # real network numbers per rule agree with the scanner + build_network rule logic
        rows = list(scan_seed_sites.scan_region(mirnas, targets, "utr3"))
        edges = build_network.build_edges(({"mirna": r[0], "gene_id": r[1], "region": "utr3",
                                            "utr_pos": str(r[3]), "utr_end": str(r[4]), "site_type": r[5],
                                            "utr3_source": r[6]} for r in rows), {})
        erows = [build_network.edge_row(m, g, ed) for (_, m, g), ed in edges.items()]
        for b in build_network.rule_summary(erows):
            if b[0] in R:
                self.assertEqual(R[b[0]][1:4], b[2:5], b[0])
        # null network edges for rule all_canonical = mean over k of summed control targets
        by_k = Counter()
        for c in ctl:
            by_k[c[1]] += c[6]
        self.assertAlmostEqual(R["all_canonical"][4], round(sum(by_k.values()) / 20, 3))

    def test_iupac_and_duplicate_gene(self):
        core, m8 = seedlib.site_keys(LET7A)
        with tempfile.TemporaryDirectory() as d:
            write(f"{d}/u.fa", f">g1.t1 utr3_source=evidence\nR{core}A\n>g1.t2 utr3_source=evidence\n{m8}{core}YY\n")
            t = seedlib.load_targets(f"{d}/u.fa")
        self.assertEqual(t[0][2], "N" + core + "A")
        idx = null.UTRIndex(t)
        self.assertEqual(idx.n_genes, 1)
        c, sets = idx.profile(LET7A)
        self.assertEqual((c["7mer-A1"], c["7mer-m8"], len(sets["all_canonical"]), len(sets["ge2_sites"])), (1, 1, 1, 1))
        with self.assertRaises(ValueError):
            seedlib.site_keys("UGAGNUAGUAGGUUGUAUAGUU")


class Miranda(unittest.TestCase):
    def test_parse(self):
        line = ">Agra-miR-N1-5p\tAgraG000001\t152.00\t-18.40\t2 20\t101 123\t20\t75.00%\t80.00%\n"
        self.assertEqual(parse_miranda.parse_line(line),
                         ["Agra-miR-N1-5p", "AgraG000001", 152.0, -18.4, 2, 20, 101, 123, 20])
        self.assertIsNone(parse_miranda.parse_line(">>Agra-miR-N1-5p\tAgraG000001\t152.00\t-18.40\t152\t-18.4\t1\t22\t500\t 101"))
        self.assertIsNone(parse_miranda.parse_line("   Query:    3' ggUAUGAAG 5'"))


class Network(unittest.TestCase):
    def test_register_join(self):
        # 8mer at UTR 10..17: A1 at 17, miRNA nt 2 pairs at 16; 7mer-m8 at 50..56: nt 2 at 56
        sup = build_network.hit_supports
        self.assertTrue(sup("8mer", 17, (1, 16, 2, 21, 150.0, -20.0)))        # nt 2 at 16 exactly
        self.assertTrue(sup("8mer", 17, (1, 17, 1, 21, 150.0, -20.0)))        # nt 1 paired at 17 (A1): nt 2 at 16
        self.assertTrue(sup("8mer", 17, (1, 17, 2, 21, 150.0, -20.0)))        # 1 nt slack (tol 1)
        self.assertFalse(sup("8mer", 17, (1, 17, 2, 21, 150.0, -20.0), tol=0))
        self.assertFalse(sup("8mer", 17, (1, 19, 2, 21, 150.0, -20.0)))       # out of register by 3
        self.assertFalse(sup("8mer", 17, (5, 20, 10, 22, 170.0, -30.0)))      # 3' half only (nt 10-22)
        self.assertFalse(sup("8mer", 17, (1, 16, 3, 21, 170.0, -30.0)))       # seed nt 2 not aligned
        self.assertFalse(sup("8mer", 17, (10, 16, 2, 7, 170.0, -30.0)))       # does not reach nt 8
        self.assertTrue(sup("7mer-m8", 56, (40, 56, 2, 20, 141.0, -16.0)))
        self.assertTrue(sup("7mer-A1", 11, (1, 10, 2, 20, 141.0, -16.0)))
        self.assertFalse(sup("7mer-A1", 11, (1, 11, 3, 20, 141.0, -16.0)))

    def test_edges(self):
        S = lambda m, g, p, e, t, src="evidence": {  # noqa: E731
            "mirna": m, "gene_id": g, "region": "utr3", "utr_pos": str(p), "utr_end": str(e),
            "site_type": t, "utr3_source": src}
        sites = [S("a", "g1", 10, 17, "8mer"), S("a", "g1", 50, 56, "7mer-m8"), S("a", "g2", 5, 11, "7mer-A1", "inferred"),
                 S("b", "g1", 30, 35, "6mer"), S("b", "g3", 1, 7, "7mer-A1")]
        # tuples: utr_start, utr_end, mir_start, mir_end, score, energy
        hits = {("a", "g1"): [(1, 16, 2, 21, 150.0, -25.0),     # 8mer in register
                              (36, 56, 2, 22, 160.0, -12.0),    # 7mer-m8 in register: best score
                              (40, 60, 2, 22, 200.0, -40.0)],   # overlaps the 7mer-m8 but out of register
                ("a", "g2"): [(1, 22, 9, 22, 170.0, -30.0)],    # covers the site, 3' half only -> ignored
                ("b", "g3"): [(1, 6, 2, 20, 141.0, -16.0)]}
        ann = []
        edges = build_network.build_edges(sites, hits, 1, lambda s_, b: ann.append((s_, b)))
        L = {"g1": 900, "g2": 500}
        rows = sorted(build_network.edge_row(m, g, ed, L) for (r, m, g), ed in edges.items())
        self.assertEqual(rows, [
            # score and energy from the same (best-score) hit, not independent extrema
            ["a", "g1", 2, "8mer,7mer-m8", "160", "-12", "evidence", 1, 1, 0, 2, 1, 900],
            ["a", "g2", 1, "7mer-A1", "NA", "NA", "inferred", 0, 0, 1, 0, 0, 500],
            ["b", "g3", 1, "7mer-A1", "141", "-16", "evidence", 0, 0, 1, 1, 1, "NA"]])
        self.assertEqual(len(ann), 5)
        summ = dict(((s, m), v) for s, m, v in build_network.summarise(rows, 2, 3))
        self.assertEqual(summ[("counts", "edges")], 3)
        self.assertEqual(summ[("counts", "mirnas_with_target")], 2)
        self.assertEqual(summ[("counts", "genes_with_mirna")], 3)
        self.assertEqual(summ[("counts", "edges_utr3_evidence_only")], 2)
        self.assertEqual(summ[("counts", "edges_with_miranda_support")], 2)
        self.assertEqual(summ[("old_network_reference", "edges")], 15381)
        rules = {r[0]: r for r in build_network.rule_summary(rows, {"8mer": {"null_edges_mean": "0.5", "null_genes_mean": "0.5"}})}
        self.assertEqual(rules["all_canonical"][2:5], [3, 2, 3])
        self.assertEqual(rules["8mer"][2:5], [1, 1, 1])
        self.assertEqual(rules["8mer"][10], 2.0)
        self.assertEqual(rules["ge2_sites"][2:5], [1, 1, 1])
        self.assertEqual(rules["miranda_supported"][2:5], [2, 2, 2])
        self.assertEqual(rules["evidence_utr"][2:5], [2, 2, 2])
        self.assertEqual(rules["miranda_supported"][5], "NA")

    def test_cli_end_to_end(self):
        with tempfile.TemporaryDirectory() as d:
            write(f"{d}/m.fa", f">a\n{LET7A}\n>c\n{MIR1}\n")
            write(f"{d}/u.fa", ">g1 utr3_source=evidence\nAACTACCTCAAAACATTCCATTTGG\n>g2 utr3_source=inferred\nGGGG\n")
            scan_seed_sites.main(["--mirnas", f"{d}/m.fa", "--utr3", f"{d}/u.fa", "--out", f"{d}/s.tsv.gz"])
            # let-7 8mer CTACCTCA at g1 3..10: nt 2 pairs at 9. First hit in register, second
            # (higher score) 3 nt off; g1.t1 header suffix is normalised to g1
            write(f"{d}/mir.txt", ">a\tg1.t1\t150.00\t-20.00\t2 21\t1 9\t20\t70.00%\t75.00%\n"
                                  ">a\tg1\t190.00\t-30.00\t2 21\t1 12\t20\t70.00%\t75.00%\n")
            parse_miranda.main(["x", f"{d}/mir.txt", f"{d}/mir.tsv.gz"])
            build_network.main(["--sites", f"{d}/s.tsv.gz", "--miranda", f"{d}/mir.tsv.gz", "--mirnas", f"{d}/m.fa",
                                "--utr3", f"{d}/u.fa", "--out-edges", f"{d}/e.tsv.gz", "--out-sites", f"{d}/sa.tsv.gz",
                                "--out-summary", f"{d}/sum.tsv", "--out-rules", f"{d}/r.tsv"])
            e = read_tsv(f"{d}/e.tsv.gz")
            self.assertEqual(e[0]["utr3_length"], "25")
            self.assertEqual(e[0]["miranda_supported"], "1")
            sa = read_tsv(f"{d}/sa.tsv.gz")
            self.assertEqual(sa[0]["miranda_score"], "150")
            self.assertEqual([(r["mirna"], r["gene_id"], r["best_miranda_score"]) for r in e],
                             [("a", "g1", "150"), ("c", "g1", "NA")])
            self.assertEqual(list(e[0].keys())[:7], ["mirna", "gene_id", "n_sites", "site_types",
                                                     "best_miranda_score", "best_energy", "utr3_source"])
            # primary network: a row subset of the full edge table; the full table is unchanged
            for rule in ("8mer", "ge2_sites"):
                build_network.main(["--sites", f"{d}/s.tsv.gz", "--miranda", f"{d}/mir.tsv.gz", "--mirnas", f"{d}/m.fa",
                                    "--utr3", f"{d}/u.fa", "--out-edges", f"{d}/e2.tsv.gz", "--out-summary", f"{d}/sum2.tsv",
                                    "--primary-rule", rule, "--out-primary-edges", f"{d}/p.tsv.gz",
                                    "--out-primary-summary", f"{d}/psum.tsv"])
                self.assertEqual(read_tsv(f"{d}/e2.tsv.gz"), e)
                keep = (lambda r: int(r["n_8mer"]) >= 1) if rule == "8mer" else (lambda r: int(r["n_sites"]) >= 2)
                self.assertEqual(read_tsv(f"{d}/p.tsv.gz"), [r for r in e if keep(r)])
                ps = {(r["section"], r["metric"]): r["value"] for r in read_tsv(f"{d}/psum.tsv")}
                self.assertEqual(ps["params", "primary_rule"], rule)
                self.assertEqual(ps["counts", "edges"], str(sum(1 for r in e if keep(r))))
            self.assertEqual(open(f"{d}/sum2.tsv").read(), open(f"{d}/sum.tsv").read())
            self.assertTrue(any(int(r["n_8mer"]) >= 1 for r in e))
            null.main(["--mirnas", f"{d}/m.fa", "--utr3", f"{d}/u.fa", "--n", "10", "--out", f"{d}/n.tsv",
                       "--out-controls", f"{d}/c.tsv.gz"])
            n = read_tsv(f"{d}/n.tsv")
            self.assertEqual(n[-1]["mirna"], "ALL")
            self.assertEqual(n[0]["real_sites"], "1")
            self.assertNotIn("nan", open(f"{d}/n.tsv").read())


class SeedPermNull(unittest.TestCase):
    def test_composition_cpg_and_exclusion(self):
        s = seedlib.to_dna(MIR124)  # seed AAGGCAC: 210 permutations, 100 without CpG (itself included)
        rs = seedlib.seed(s)
        real = {rs, "AAGGACC", "CAAGGAC"}
        ctl, info = null.make_seedperm_controls("m124", s, 80, real, 7)
        self.assertEqual((info["n_possible"], info["n_cpg_possible"]), (207, 97))
        self.assertEqual(len(ctl), 80)
        seeds = [seedlib.seed(c) for _, c in ctl]
        self.assertEqual(len(set(seeds)), 80)                        # no duplicates
        self.assertTrue(all(sorted(x) == sorted(rs) for x in seeds))  # same composition
        self.assertTrue(all(null.cpg(x) == null.cpg(rs) for x in seeds))
        self.assertFalse(set(seeds) & real)
        self.assertEqual(info["cpg_relaxed"], 0)
        self.assertTrue(all(m == "seedperm" for m, _ in ctl))
        # only nt 2-8 change
        self.assertTrue(all(c[0] == s[0] and c[8:] == s[8:] for _, c in ctl))

    def test_cpg_preserved_with_cpg_seed(self):
        s = "T" + "CGAATTG" + "ACGTACGTACGTAC"
        ctl, info = null.make_seedperm_controls("x", s, 50, {"CGAATTG"}, 3)
        self.assertEqual(info["cpg_relaxed"], 0)
        self.assertTrue(all(null.cpg(seedlib.seed(c)) == 1 for _, c in ctl))

    def test_few_permutations_no_padding(self):
        s = "U" + "AAAAAAU" + "GGCCGGCCGGCC"
        rs = seedlib.seed(s)
        ctl, info = null.make_seedperm_controls("lowc", s, 100, {rs, "AAATAAA"}, 1)
        # 7 distinct permutations, minus the real seed and one other real seed
        self.assertEqual(info["n_possible"], 5)
        self.assertEqual(len(ctl), 5)
        self.assertEqual(len({seedlib.seed(c) for _, c in ctl}), 5)
        ctl0, info0 = null.make_seedperm_controls("polyA", "UAAAAAAAGG", 100, {"AAAAAAA"}, 1)
        self.assertEqual((ctl0, info0["n_possible"]), ([], 0))

    def test_cpg_relaxed_closest_first(self):
        s = "U" + "CGCGAAA" + "UUUUUUUU"  # 2 CpG; few 7-mers of CCGGAAA keep 2 CpG
        rs = seedlib.seed(s)
        ctl, info = null.make_seedperm_controls("r", s, 60, {rs}, 2)
        cg = [null.cpg(seedlib.seed(c)) for _, c in ctl]
        self.assertEqual(info["cpg_relaxed"], 1)
        self.assertEqual(cg.count(2), info["n_cpg_possible"])        # every matched one used
        self.assertLess(info["n_cpg_possible"], 60)
        self.assertEqual(len(ctl), min(60, info["n_possible"]))
        # fill comes from the nearest CpG count (1) before 0
        n1 = sum(1 for p in null.seed_permutations(rs) if null.cpg(p) == 1)
        self.assertEqual(cg.count(1), min(n1, 60 - cg.count(2)))
        self.assertTrue(all(m == ("seedperm" if null.cpg(seedlib.seed(c)) == 2 else "seedperm_cpg_relaxed")
                            for m, c in ctl))

    def test_deterministic_and_order_free(self):
        s = seedlib.to_dna(LET7A)
        a = null.make_seedperm_controls("let-7", s, 30, {seedlib.seed(s)}, 9)
        b = null.make_seedperm_controls("let-7", s, 30, {seedlib.seed(s)}, 9)
        c = null.make_seedperm_controls("let-7", s, 30, {seedlib.seed(s)}, 10)
        self.assertEqual(a, b)
        self.assertNotEqual(a, c)
        rng = random.Random(5)
        targets = [(f"g{i}", "evidence", "".join(rng.choice("ACGT") for _ in range(300))) for i in range(40)]
        m = [("a", seedlib.to_dna(LET7A)), ("b", seedlib.to_dna(MIR1))]
        r1 = null.run(m, targets, 10, 5)
        r2 = null.run(m[::-1], targets, 10, 5)
        self.assertEqual(sorted(r1[1]), sorted(r2[1]))

    def test_run_seedperm_recycling_and_subset(self):
        rng = random.Random(6)
        targets = [(f"g{i}", "evidence", "".join(rng.choice("ACGT") for _ in range(400))) for i in range(80)]
        mirnas = [("a", seedlib.to_dna(LET7A)), ("b", seedlib.to_dna(MIR1)), ("low", "TAAAAAATGGCC")]
        per, ctl, rules, idx, sub = null.run(mirnas, targets, 20, 5, subset={"a", "low"})
        P = {r[0]: dict(zip(null.COLS, r)) for r in per}
        self.assertEqual(P["low"]["null_n"], 6)            # 7 permutations of AAAAAAT minus itself
        self.assertEqual(P["a"]["null_n"], 20)
        self.assertEqual(P["a"]["null_method"], "seedperm")
        self.assertEqual(P["ALL"]["null_method"], "seedperm")
        self.assertEqual(len(per[0]), len(null.COLS))
        R = {r[0]: dict(zip(null.RULE_COLS, r)) for r in rules}
        S = {r[0]: dict(zip(null.RULE_COLS, r)) for r in sub}
        t8 = {}
        for c in ctl:
            t8.setdefault(c[0], []).append(c[10])
        def exp(ids):  # network k uses control (k mod n): recycling
            return round(sum(sum(t8[m][k % len(t8[m])] for m in ids) for k in range(20)) / 20, 3)
        self.assertAlmostEqual(R["8mer"]["null_edges_mean"], exp(["a", "b", "low"]))
        self.assertAlmostEqual(S["8mer"]["null_edges_mean"], exp(["a", "low"]))
        self.assertEqual(S["8mer"]["real_edges"], P["a"]["real_targets_8mer"] + P["low"]["real_targets_8mer"])
        self.assertEqual(R["8mer"]["null_method"], "seedperm")
        # p_targets_8mer
        for m in ("a", "low"):
            want = round((1 + sum(1 for x in t8[m] if x >= P[m]["real_targets_8mer"])) / (1 + len(t8[m])), 4)
            self.assertEqual(P[m]["p_targets_8mer"], want)
        # old method still available and labelled
        per_d, ctl_d, rules_d, _ = null.run(mirnas, targets, 5, 5, method="dinuc")
        self.assertEqual(per_d[0][null.COLS.index("null_method")], "dinuc")
        self.assertTrue(all(c[2] in ("dinuc", "mono") for c in ctl_d))


class ControlNetworkTables(unittest.TestCase):
    """--out-control-networks: the working-set null networks written as edge tables."""

    N = 20

    def setUp(self):
        rng = random.Random(7)
        self.targets = [(f"g{i}", "evidence" if i % 3 else "inferred",
                         "".join(rng.choice("ACGT") for _ in range(3000 + i))) for i in range(80)]
        # 'low': seed AAAAAAT has 6 usable permutations (< N): exercises the modulo rule
        self.mirnas = [("a", seedlib.to_dna(LET7A)), ("b", seedlib.to_dna(MIR1)), ("low", "TAAAAAATGGCC")]
        self.subset = {"a", "low"}

    def brute(self, cs):
        """8mer-rule edges of a control by direct scan: gene -> (n8, n7m8, n7A1)."""
        core, m8 = seedlib.site_keys(cs)
        out = {}
        for g, _, seq in self.targets:
            c = Counter(t for _, _, t in seedlib.scan(seq, core, m8))
            if c["8mer"]:
                out[g] = (c["8mer"], c["7mer-m8"], c["7mer-A1"])
        return out

    def test_modulo_rule_counts_and_content(self):
        res = null.run(self.mirnas, self.targets, self.N, 5, subset=self.subset, control_networks=True)
        per, ctl, _, _, sub, cn = res
        seqs = {}
        for c in ctl:
            seqs.setdefault(c[0], []).append(c[3])
        self.assertEqual(len(seqs["low"]), 6)
        self.assertEqual(len(seqs["a"]), self.N)
        S = {r[0]: dict(zip(null.RULE_COLS, r)) for r in sub}
        with tempfile.TemporaryDirectory() as d:
            counts = cn.write(f"{d}/cn.tsv.gz", f"{d}/ec.tsv", "seedperm")
            self.assertEqual(sorted(os.listdir(d)), ["cn.tsv.gz", "ec.tsv"])
            ec = read_tsv(f"{d}/ec.tsv")
            allrows = read_tsv(f"{d}/cn.tsv.gz")
            self.assertEqual(list(allrows[0]), null.NET_COLS)
            self.assertEqual([(int(r["network"]), r["mirna"], r["gene_id"]) for r in allrows],
                             sorted((int(r["network"]), r["mirna"], r["gene_id"]) for r in allrows))
            self.assertEqual(len(allrows), sum(int(r["edges"]) for r in ec))
            self.assertEqual([int(r["edges"]) for r in ec], [int(r["null_edges"]) for r in ec])
            self.assertAlmostEqual(sum(int(r["edges"]) for r in ec) / self.N, S["8mer"]["null_edges_mean"], places=3)
            self.assertEqual([r[1] for r in counts], [int(r["edges"]) for r in ec])
            for k in range(1, self.N + 1):
                rows = [r for r in allrows if r["network"] == str(k)]
                self.assertEqual(len(rows), int(ec[k - 1]["edges"]))
                self.assertEqual({r["network"] for r in rows}, {str(k)})
                self.assertEqual({r["mirna"] for r in rows}, self.subset)          # 'b' not in the subset
                self.assertEqual([(r["mirna"], r["gene_id"]) for r in rows],
                                 sorted((r["mirna"], r["gene_id"]) for r in rows))
                for m in self.subset:
                    j = (k - 1) % len(seqs[m]) + 1                              # control ((k-1) mod n)+1
                    mine = [r for r in rows if r["mirna"] == m]
                    self.assertEqual({r["control"] for r in mine}, {str(j)})
                    want = self.brute(seqs[m][j - 1])
                    got = {r["gene_id"]: (int(r["n_8mer"]), int(r["n_7mer_m8"]), int(r["n_7mer_A1"])) for r in mine}
                    self.assertEqual(got, want)
                    for r in mine:
                        self.assertEqual(int(r["n_sites"]), sum(got[r["gene_id"]]))
                        self.assertTrue(r["site_types"].startswith("8mer"))
                        g = int(r["gene_id"][1:])
                        self.assertEqual(r["utr3_source"], "evidence" if g % 3 else "inferred")
                        self.assertEqual(int(r["utr3_length"]), 3000 + g)
            # 'low' recycles: networks 1 and 7 use the same control and so the same edges
            r1 = [(r["gene_id"], r["control"]) for r in allrows if r["network"] == "1" and r["mirna"] == "low"]
            r7 = [(r["gene_id"], r["control"]) for r in allrows if r["network"] == "7" and r["mirna"] == "low"]
            self.assertEqual(r1, r7)

    def test_mismatch_fails_and_needs_subset(self):
        *_, cn = null.run(self.mirnas, self.targets, 5, 5, subset=self.subset, control_networks=True)
        cn.null_edges = [x + 1 for x in cn.null_edges]
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(SystemExit):
                cn.write(f"{d}/cn.tsv.gz", f"{d}/ec.tsv", "seedperm")
            self.assertEqual(os.listdir(d), [])  # nothing written on failure
        with self.assertRaises(ValueError):
            null.run(self.mirnas, self.targets, 5, 5, control_networks=True)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as d:
            write(f"{d}/m.fa", "".join(f">{m}\n{s}\n" for m, s in self.mirnas))
            write(f"{d}/u.fa", "".join(f">{g} utr3_source={s}\n{q}\n" for g, s, q in self.targets))
            write(f"{d}/sub.txt", "a\nlow\n")
            null.main(["--mirnas", f"{d}/m.fa", "--utr3", f"{d}/u.fa", "--n", "8", "--out", f"{d}/c.tsv",
                       "--subset", f"{d}/sub.txt", "--out-rules-subset", f"{d}/rw.tsv",
                       "--out-control-networks", f"{d}/cn.tsv.gz", "--out-control-network-counts", f"{d}/ec.tsv"])
            ec = read_tsv(f"{d}/ec.tsv")
            rw = {r["rule"]: r for r in read_tsv(f"{d}/rw.tsv")}
            self.assertEqual(len(ec), 8)
            self.assertAlmostEqual(sum(int(r["edges"]) for r in ec) / 8, float(rw["8mer"]["null_edges_mean"]), places=3)
            # gzip output is reproducible (mtime 0)
            b1 = open(f"{d}/cn.tsv.gz", "rb").read()
            null.main(["--mirnas", f"{d}/m.fa", "--utr3", f"{d}/u.fa", "--n", "8", "--out", f"{d}/c.tsv",
                       "--subset", f"{d}/sub.txt", "--out-rules-subset", f"{d}/rw.tsv",
                       "--out-control-networks", f"{d}/cn.tsv.gz", "--out-control-network-counts", f"{d}/ec.tsv"])
            self.assertEqual(b1, open(f"{d}/cn.tsv.gz", "rb").read())


def _classes_inputs(d, counts_ids=None):
    write(f"{d}/m.fa", f">a\n{LET7A}\n>b\n{MIR1}\n>c\n{MIR124}\n")
    write(f"{d}/info.tsv", "id\tarm_type\tfamily\tfamily_source\n"
                          "a\tmature\tLet-7\tmirgenedb_annelid\nb\tstar\tMir-1\tmirbase_metazoa\n"
                          "c\tmature\tN3\tNA\n")
    rows = {"a": (90, 9), "b": (10, 1), "c": (0, 0)}
    ids = counts_ids or ["a", "b", "c"]
    write(f"{d}/counts.tsv", "mirna\tL1\tL2\n" + "".join(f"{m}\t{rows.get(m, (1, 1))[0]}\t{rows.get(m, (1, 1))[1]}\n" for m in ids))


class Classes(unittest.TestCase):
    def test_cpm_threshold_and_classes(self):
        with tempfile.TemporaryDirectory() as d:
            _classes_inputs(d)
            # L1 total 100, L2 total 10: a = (0.9 + 0.9) / 2 * 1e6; b = 0.1e6; c = 0
            rows = {r[0]: r for r in mirna_classes.classify(f"{d}/m.fa", f"{d}/info.tsv", f"{d}/counts.tsv", 100000)}
            self.assertAlmostEqual(rows["a"][4], 900000)
            self.assertAlmostEqual(rows["b"][4], 100000)
            self.assertEqual([rows[m][1:4] for m in "abc"], [["mature", "conserved", "Let-7"],
                                                            ["star", "conserved", "Mir-1"], ["mature", "novel", "N3"]])
            self.assertEqual([(rows[m][5], rows[m][6]) for m in "abc"], [(1, 1), (1, 0), (0, 0)])  # >= inclusive
            mirna_classes.main(["--mirnas", f"{d}/m.fa", "--info", f"{d}/info.tsv", "--counts", f"{d}/counts.tsv",
                                "--min-cpm", "200000", "--out", f"{d}/cls.tsv", "--out-ids", f"{d}/ids.txt"])
            self.assertEqual(open(f"{d}/ids.txt").read(), "a\n")
            # working threshold and class split are separate: defaults are all mature arms, split at 10
            mirna_classes.main(["--mirnas", f"{d}/m.fa", "--info", f"{d}/info.tsv", "--counts", f"{d}/counts.tsv",
                                "--out", f"{d}/cls0.tsv", "--out-ids", f"{d}/ids0.txt"])
            self.assertEqual(open(f"{d}/ids0.txt").read(), "a\nc\n")   # c: mature, CPM 0, not 'expressed'
            got = {l.split("\t")[0]: l.rstrip("\n").split("\t")[5:7] for l in open(f"{d}/cls0.tsv").readlines()[1:]}
            self.assertEqual(got, {"a": ["1", "1"], "b": ["1", "0"], "c": ["0", "1"]})

    def test_fail_on_mismatched_counts(self):
        for ids in (["a", "b"], ["a", "b", "c", "zz"], ["a", "b", "b", "c"]):
            with tempfile.TemporaryDirectory() as d:
                _classes_inputs(d, ids)
                with self.assertRaises(SystemExit) as cm:
                    mirna_classes.main(["--mirnas", f"{d}/m.fa", "--info", f"{d}/info.tsv", "--counts",
                                        f"{d}/counts.tsv", "--out", f"{d}/cls.tsv", "--out-ids", f"{d}/ids.txt"])
                self.assertIn("counts.tsv", str(cm.exception))
                self.assertFalse(os.path.exists(f"{d}/ids.txt"))
        with tempfile.TemporaryDirectory() as d:
            _classes_inputs(d)
            with self.assertRaises(SystemExit):
                mirna_classes.main(["--mirnas", f"{d}/m.fa", "--info", f"{d}/info.tsv", "--counts", f"{d}/none.tsv",
                                    "--out", f"{d}/cls.tsv", "--out-ids", f"{d}/ids.txt"])


class WorkingNetwork(unittest.TestCase):
    def test_strict_subset_and_null_row(self):
        with tempfile.TemporaryDirectory() as d:
            write(f"{d}/m.fa", f">a\n{LET7A}\n>c\n{MIR1}\n")
            write(f"{d}/u.fa", ">g1 utr3_source=evidence\nAACTACCTCAAAACATTCCATTTGG\n"
                               ">g2 utr3_source=inferred\nGACATTCCAGG\n")
            scan_seed_sites.main(["--mirnas", f"{d}/m.fa", "--utr3", f"{d}/u.fa", "--out", f"{d}/s.tsv.gz"])
            write(f"{d}/ids.txt", "c\n")
            null.main(["--mirnas", f"{d}/m.fa", "--utr3", f"{d}/u.fa", "--n", "10", "--out", f"{d}/n.tsv",
                       "--out-rules", f"{d}/r.tsv", "--subset", f"{d}/ids.txt", "--out-rules-subset", f"{d}/rw.tsv"])
            build_network.main(["--sites", f"{d}/s.tsv.gz", "--mirnas", f"{d}/m.fa", "--utr3", f"{d}/u.fa",
                                "--out-edges", f"{d}/e.tsv.gz", "--out-summary", f"{d}/sum.tsv",
                                "--null-rules", f"{d}/r.tsv", "--out-rules", f"{d}/br.tsv",
                                "--primary-rule", "8mer", "--out-primary-edges", f"{d}/p.tsv.gz",
                                "--working-mirnas", f"{d}/ids.txt", "--null-rules-working", f"{d}/rw.tsv",
                                "--working-description", "test set",
                                "--out-working-edges", f"{d}/w.tsv.gz", "--out-working-summary", f"{d}/ws.tsv"])
            p, w = read_tsv(f"{d}/p.tsv.gz"), read_tsv(f"{d}/w.tsv.gz")
            self.assertEqual(w, [r for r in p if r["mirna"] == "c"])
            self.assertTrue(0 < len(w) < len(p))
            ws = {(r["section"], r["metric"]): r["value"] for r in read_tsv(f"{d}/ws.tsv")}
            rw = {r["rule"]: r for r in read_tsv(f"{d}/rw.tsv")}
            self.assertEqual(ws["counts", "edges"], str(len(w)))
            self.assertEqual(rw["8mer"]["real_edges"], str(len(w)))
            self.assertEqual(ws["null", "null_edges_mean"], rw["8mer"]["null_edges_mean"])
            self.assertEqual(ws["null", "null_method"], "seedperm")
            self.assertEqual(ws["params", "working_mirnas"], "1")
            self.assertEqual(ws["params", "working_set"], "test set")
            br = read_tsv(f"{d}/br.tsv")
            self.assertEqual(br[0]["null_method"], "seedperm")
            with self.assertRaises(SystemExit):  # working set needs the primary network
                build_network.main(["--sites", f"{d}/s.tsv.gz", "--out-edges", f"{d}/e3.tsv.gz",
                                    "--out-summary", f"{d}/s3.tsv", "--working-mirnas", f"{d}/ids.txt",
                                    "--out-working-edges", f"{d}/w3.tsv.gz"])


class ClassTable(unittest.TestCase):
    def test_pooled_ratio_interval_and_share(self):
        counts = [{"mirna": "a", "real_targets_8mer": "30", "p_targets_8mer": "0.01", "null_method": "seedperm"},
                  {"mirna": "b", "real_targets_8mer": "10", "p_targets_8mer": "0.5", "null_method": "seedperm"},
                  {"mirna": "s", "real_targets_8mer": "60", "p_targets_8mer": "0.2", "null_method": "seedperm"},
                  {"mirna": "z", "real_targets_8mer": "0", "p_targets_8mer": "NA", "null_method": "seedperm"},
                  {"mirna": "ALL", "real_targets_8mer": "100", "p_targets_8mer": "NA", "null_method": "seedperm"}]
        controls = []
        for k in range(1, 5):
            controls.append({"mirna": "a", "control": str(k), "targets_8mer": str(10 * k)})   # 10..40
            controls.append({"mirna": "s", "control": str(k), "targets_8mer": "60"})
        controls += [{"mirna": "b", "control": "2", "targets_8mer": "20"},
                     {"mirna": "b", "control": "1", "targets_8mer": "0"}]                       # n=2, recycled
        C = lambda m, arm, cons, e, w: {"mirna": m, "arm_type": arm, "conservation": cons,  # noqa: E731
                                        "expressed": e, "working": w}
        classes = [C("a", "mature", "conserved", "1", "1"), C("b", "mature", "conserved", "1", "1"),
                   C("s", "star", "novel", "0", "0"), C("z", "star", "novel", "0", "0")]
        rows = enrichment_by_class.class_table(counts, controls, classes, 4, 10)
        R = {r[1]: dict(zip(enrichment_by_class.COLS, r)) for r in rows}
        mc = R["mature, conserved, CPM ≥ 10"]
        # null_k: a = 10,20,30,40; b = 0,20,0,20 -> 10,40,30,60, mean 35; real 40
        self.assertEqual((mc["n_mirnas"], mc["edges"], mc["edge_share"]), (2, 40, 0.4))
        self.assertEqual(mc["null_edges_mean"], 35)
        self.assertAlmostEqual(mc["ratio"], round(40 / 35, 4))
        rk = sorted([40 / 10, 40 / 40, 40 / 30, 40 / 60])
        self.assertAlmostEqual(mc["ratio_lo95"], round(rk[0] + (rk[1] - rk[0]) * 0.075, 4))
        self.assertEqual((mc["n_p05"], mc["share_p05"]), (1, 0.5))
        sn = R["star, novel, CPM < 10"]   # z has no controls: out of the ratio, in the share
        self.assertEqual((sn["n_mirnas"], sn["n_mirnas_with_controls"], sn["edges"], sn["ratio"]), (2, 1, 60, 1.0))
        self.assertEqual(R["all miRNAs"]["edges"], 100)
        self.assertEqual(R["all miRNAs"]["edge_share"], 1.0)
        self.assertEqual(R["working: mature, CPM ≥ 10"]["edges"], 40)
        self.assertEqual(R["mature, novel, CPM ≥ 10"]["n_mirnas"], 0)
        self.assertEqual(R["mature, novel, CPM ≥ 10"]["ratio"], "NA")
        self.assertEqual(len(rows), 11)
        # working threshold 0: labels say all mature arms; class split stays at class_cpm
        R0 = {r[1]: dict(zip(enrichment_by_class.COLS, r))
              for r in enrichment_by_class.class_table(counts, controls, classes, 4, 0, 10)}
        self.assertEqual(R0["working: all mature arms"]["edges"], 40)
        self.assertEqual(R0["rest: star arms"]["edges"], 60)
        self.assertIn("mature, conserved, CPM ≥ 10", R0)
        self.assertEqual((R0["all miRNAs"]["min_cpm"], R0["all miRNAs"]["class_cpm"]), (0, 10))
        self.assertEqual({r[16] for r in rows}, {"seedperm"})


class DegreeDistribution(unittest.TestCase):
    counts = [{"mirna": "a", "real_targets_8mer": "50"}, {"mirna": "b", "real_targets_8mer": "500"},
              {"mirna": "s", "real_targets_8mer": "55"}, {"mirna": "ALL", "real_targets_8mer": "605"}]
    classes = [{"mirna": "a", "arm_type": "mature"}, {"mirna": "b", "arm_type": "mature"},
               {"mirna": "s", "arm_type": "star"}]
    # a: 4 controls, b: 1 control, s: 2 controls -> each miRNA weighs 1 in the null
    controls = ([{"mirna": "a", "targets_8mer": str(t)} for t in (12, 50, 60, 900)] +
                [{"mirna": "b", "targets_8mer": "120"}] +
                [{"mirna": "s", "targets_8mer": str(t)} for t in (55, 70)])

    def test_weights_sum_to_mirnas_and_bin_counts(self):
        edges, rows, w = plot_degree_distribution.degree_table(self.counts, self.controls, self.classes, 1)
        self.assertEqual([round(e) for e in edges], [10, 100, 1000])
        for g, n in (("all", 3), ("mature", 2), ("star", 1)):
            self.assertAlmostEqual(sum(x for _, x in w[g]), n)
            gr = [r for r in rows if r[0] == g]
            self.assertAlmostEqual(sum(r[4] for r in gr), n)
            self.assertEqual(sum(r[3] for r in gr), n)
        R = {(r[0], round(r[1])): r for r in rows}
        # all, bin [10,100): real a, s; null a 3/4 + s 2/2 = 1.75. bin [100,1000): real b; null a 1/4 + b 1
        self.assertEqual((R[("all", 10)][3], R[("all", 10)][4]), (2, 1.75))
        self.assertEqual((R[("all", 100)][3], R[("all", 100)][4]), (1, 1.25))
        self.assertEqual((R[("mature", 10)][3], R[("mature", 10)][4]), (1, 0.75))
        self.assertEqual(R[("all", 10)][7], 55)            # real median of 50, 55, 500
        # null weighted median, mature: 12,50,60 (.25 each) reach .75 < 1 -> 120 (b, weight 1)
        self.assertEqual(R[("mature", 10)][8], 120)

    def test_mismatched_ids_fail(self):
        with self.assertRaises(SystemExit):
            plot_degree_distribution.degree_table(self.counts, self.controls, self.classes[:2])


if __name__ == "__main__":
    unittest.main()
