"""Tests for stage 12. From the repo root, in the `analysis` env:

    python3 -m unittest discover -s 12_functional_enrichment/tests -v

The limma comparisons call Rscript in the `enrich_r` env and are skipped if that env does not exist; the
end-to-end test then replaces enrich_rna.R by made-up values. The two run.sh tests need both envs.
"""
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import warnings
from unittest import mock

import numpy as np
import pandas as pd
from scipy import sparse, stats

HERE = os.path.dirname(os.path.abspath(__file__))
STAGE = os.path.dirname(HERE)
sys.path.insert(0, STAGE)
import lib12 as L  # noqa: E402
import build_gene_sets  # noqa: E402
from build_gene_sets import collect, kegg_names  # noqa: E402
from check_inputs import check  # noqa: E402
from network_analysis import Contrast, stream_networks  # noqa: E402

MAMBA = os.environ.get("MAMBA_ROOT_PREFIX", os.path.expanduser("~/mamba"))
RSCRIPT = os.path.join(MAMBA, "envs/enrich_r/bin/Rscript")
READY = all(os.path.exists(os.path.join(MAMBA, "envs", e, ".ready")) for e in ("analysis", "enrich_r"))


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with (gzip.open if path.endswith(".gz") else open)(path, "wt") as f:
        f.write(text)


class Network(unittest.TestCase):
    # miRNAs a (+2), b (-1), c (untested, weight 0); genes 0-4; gene 4 has no edge
    m, g = np.array([0, 0, 1, 1, 2]), np.array([0, 1, 1, 2, 3])
    w = np.array([2.0, -1.0, 0.0])

    def test_pressure(self):
        self.assertEqual(L.pressure(self.m, self.g, self.w, 5).tolist(), [2, 1, -1, 0, 0])

    def test_spearman_matches_scipy_with_ties(self):
        p, y = L.pressure(self.m, self.g, self.w, 5), np.array([-3.0, -1, 2, 0.5, 0.1])
        self.assertAlmostEqual(L.spearman(p, y), stats.spearmanr(p, y)[0], places=12)
        self.assertLess(L.spearman(p, y), 0)

    def test_targets_and_shift(self):
        t = L.target_mask(self.m, self.g, np.array([True, False, False]), 5)
        self.assertEqual(t.tolist(), [True, True, False, False, False])
        self.assertAlmostEqual(L.mean_shift(np.array([-3.0, -1, 2, 1, 0]), t), -3.0)
        self.assertTrue(np.isnan(L.mean_shift(np.zeros(5), np.zeros(5, bool))))

    def test_contrast_universe_and_untested(self):
        """Untested genes, unscanned genes and untested miRNAs are left out; edgeless genes score 0."""
        with tempfile.TemporaryDirectory() as d:
            h = "id\tbaseMean\tlog2FC\tlfcSE\tstat\tpvalue\tpadj\tlog2FC_shrunk\n"
            write(f"{d}/rna_X.tsv", h + "g0\t9\t-1\t1\t-3\t0.01\t0.02\t0\ng1\t9\t-1\t1\t-1\t0.3\t0.5\t0\n"
                  "g2\t9\t1\t1\t2\t0.05\tNA\t0\ng3\t9\t1\t1\t9\tNA\tNA\t0\ng4\t9\t0\t1\t0.1\t0.9\t0.9\t0\n")
            write(f"{d}/mirna_X.tsv", h + "a\t9\t1\t1\t2\t0.01\t0.02\t0\nb\t9\t-1\t1\t-1\t0.3\t0.5\t0\nc\t9\t1\t1\t5\tNA\tNA\t0\n")
            scanned = np.array([True, True, True, True, True, False])
            c = Contrast("X", d, ["a", "b", "c", "d"], [f"g{i}" for i in range(6)], scanned)
        self.assertEqual(c.universe.tolist(), [True, True, True, False, True, False])
        self.assertEqual(c.weight.tolist(), [2, -1, 0, 0])
        self.assertEqual(c.sel["up"].tolist(), [True, False, False, False])
        self.assertFalse(c.sel["down"].any())
        rho, _, shift = c.measure(self.m, self.g, 6)
        self.assertAlmostEqual(rho, stats.spearmanr([2, 1, -1, 0], [-3, -1, 2, 0.1])[0])
        self.assertAlmostEqual(shift["up"], -2 - 1.05)

    def test_stream_one_network_at_a_time(self):
        rows = [(1, "a", "g0"), (1, "b", "g1"), (2, "a", "g2"), (3, "b", "g0"), (3, "b", "g2")]
        txt = "network\tmirna\tgene_id\tn_sites\n" + "".join(f"{k}\t{m}\t{g}\t1\n" for k, m, g in rows)
        with tempfile.TemporaryDirectory() as d:
            write(f"{d}/c.tsv.gz", txt)
            for chunk in (1, 2, 3, 100):
                got = [(k, m.tolist(), g.tolist()) for k, m, g in stream_networks(f"{d}/c.tsv.gz", ["a", "b"], ["g0", "g1", "g2"], chunk)]
                self.assertEqual(got, [(1, [0, 1], [0, 1]), (2, [0], [2]), (3, [1, 1], [0, 2])])
            with self.assertRaises(SystemExit):
                list(stream_networks(f"{d}/c.tsv.gz", ["a"], ["g0", "g1", "g2"]))

    def test_stream_refuses_bad_tables(self):
        bad = {"network id outside": ["0\ta\tg0", "101\ta\tg0", "70000\ta\tg0"],
               "duplicated miRNA-gene rows in network 2": ["1\ta\tg0\n2\ta\tg1\n2\tb\tg1\n2\ta\tg1"],
               "not contiguous": ["1\ta\tg0\n2\ta\tg1\n1\tb\tg1"],
               "miRNA is not in the working set": ["1\tz\tg0", "1\ta\tz", "1\t\tg0"]}
        with tempfile.TemporaryDirectory() as d, warnings.catch_warnings():
            warnings.simplefilter("error")                              # no pandas deprecation on unknown labels
            for pattern, tables in bad.items():
                for t in tables:
                    write(f"{d}/c.tsv.gz", "network\tmirna\tgene_id\n" + t + "\n")
                    for chunk in (1, 100):
                        with self.subTest(t, chunk=chunk), self.assertRaisesRegex(SystemExit, pattern):
                            list(stream_networks(f"{d}/c.tsv.gz", ["a", "b"], ["g0", "g1"], chunk))
            write(f"{d}/c.tsv.gz", "network\tmirna\tgene_id\n1\ta\tg0\n2\ta\tg0\n")  # the same pair in two networks
            self.assertEqual(len(list(stream_networks(f"{d}/c.tsv.gz", ["a"], ["g0"]))), 2)


class Statistics(unittest.TestCase):
    def test_empirical_p(self):
        c = np.arange(100.0)
        self.assertAlmostEqual(L.empirical_p(-1, c), 1 / 101)
        self.assertAlmostEqual(L.empirical_p(0, c), 2 / 101)          # ties count
        self.assertAlmostEqual(L.empirical_p(99, c, "upper"), 2 / 101)

    def test_holm(self):
        np.testing.assert_allclose(L.holm([0.01, 0.04, 0.03, 0.005]), [0.03, 0.06, 0.06, 0.02])
        # the smallest possible empirical p passes a five-contrast Holm on its own
        self.assertLess(L.holm([1 / 101, 1, 1, 1, 1])[0], 0.05)

    def test_bh_keeps_na(self):
        q = L.bh([0.01, np.nan, 0.02, 0.5])
        self.assertTrue(np.isnan(q[1]))
        np.testing.assert_allclose(q[[0, 2, 3]], [0.03, 0.03, 0.5])

    def test_direction_label(self):
        self.assertEqual(L.direction_label([2, -0.1, 0, np.nan]).tolist(), ["up", "down", "NA", "NA"])

    def test_calibrated_z(self):
        z, mean, sd = L.z_against(np.array([6, 3]), np.array([[1, 2, 3], [3, 3, 3]]))
        np.testing.assert_allclose([z[0], mean[0], sd[0]], [4, 2, 1])
        self.assertTrue(np.isnan(z[1]))                                # no spread in the controls: no z

    def test_leave_one_out_z(self):
        c = np.random.default_rng(1).poisson(5, (4, 12))
        want = [[(r[k] - np.delete(r, k).mean()) / np.delete(r, k).std(ddof=1) for k in range(12)] for r in c]
        np.testing.assert_allclose(L.loo_z(c), want)

    def test_ora_against_scipy(self):
        rng = np.random.default_rng(2)
        M = sparse.csr_matrix((rng.random((30, 200)) < 0.1).astype(int))
        h = rng.random(200) < 0.2
        k, m, n, fold, p = L.ora(M, h)
        for i in range(30):
            s = M[i].toarray().ravel() > 0
            a, b = int((s & h).sum()), int((s & ~h).sum())
            f = stats.fisher_exact([[a, b], [h.sum() - a, (~h).sum() - b]], alternative="greater")[1]
            self.assertAlmostEqual(p[i], f, places=10)
            self.assertAlmostEqual(p[i], stats.hypergeom.sf(a - 1, 200, s.sum(), h.sum()), places=12)
        self.assertTrue((L.ora(M, np.zeros(200, bool))[4] == 1).all())  # empty list


@unittest.skipUnless(os.path.exists(RSCRIPT), "R environment enrich_r not installed")
class Camera(unittest.TestCase):
    def test_against_limma(self):
        rng = np.random.default_rng(3)
        G, S = 3000, 60
        stat = rng.normal(0.1, 1.7, G)
        size = rng.integers(5, 800, S)
        M = np.zeros((S, G), int)
        for i, s in enumerate(size):
            M[i, rng.choice(G, s, replace=False)] = 1
        M[0], stat[:40] = 0, stat[:40] + 4                             # one strongly shifted set
        M[0, :40] = 1
        cor = rng.uniform(0, 0.3, S)
        y = rng.normal(size=(G, 12)) + rng.normal(size=(1, 12)) * 0.4
        with tempfile.TemporaryDirectory() as d:
            np.savetxt(f"{d}/stat", stat, fmt="%.17g")
            np.savetxt(f"{d}/M", M, fmt="%d")
            np.savetxt(f"{d}/cor", cor, fmt="%.17g")
            np.savetxt(f"{d}/y", y, fmt="%.17g")
            r = f"""suppressPackageStartupMessages(library(limma)); s <- scan("{d}/stat", quiet = TRUE)
              M <- as.matrix(read.table("{d}/M")); ix <- lapply(seq_len(nrow(M)), function(i) which(M[i, ] > 0))
              y <- as.matrix(read.table("{d}/y")); X <- model.matrix(~ gl(4, 3))
              a <- cameraPR(s, ix, use.ranks = FALSE, inter.gene.cor = 0.01, sort = FALSE)
              b <- cameraPR(s, ix, use.ranks = FALSE, inter.gene.cor = scan("{d}/cor", quiet = TRUE), sort = FALSE)
              # the same y in camera() with an estimated correlation, against its moderated t given to our formula
              e <- camera(y, ix, X, contrast = 2, inter.gene.cor = NA, sort = FALSE)
              f <- eBayes(lmFit(y, X)); z <- zscoreT(f$t[, 2], f$df.total)
              ic <- sapply(ix, function(i) interGeneCorrelation(y[i, ], X)$correlation)
              options(digits = 17); write.table(data.frame(a$PValue, a$Direction, a$FDR, b$PValue, e$PValue, e$Correlation, ic),
                "{d}/out", quote = FALSE, row.names = FALSE); writeLines(format(z, digits = 17), "{d}/z")"""
            write(f"{d}/t.R", r)
            subprocess.run([RSCRIPT, f"{d}/t.R"], check=True, capture_output=True)
            out = pd.read_csv(f"{d}/out", sep=" ")
            z = np.loadtxt(f"{d}/z")
        Ms = sparse.csr_matrix(M)
        t, p, m = L.camera_pr(stat, Ms)
        np.testing.assert_allclose(p, out["a.PValue"], rtol=1e-8)
        np.testing.assert_allclose(L.bh(p), out["a.FDR"], rtol=1e-8)
        self.assertEqual(np.where(t > 0, "Up", "Down").tolist(), out["a.Direction"].tolist())
        np.testing.assert_allclose(L.camera_pr(stat, Ms, cor)[1], out["b.PValue"], rtol=1e-8)
        # estimated correlation: negative values to 0, residual df, as limma::camera does
        np.testing.assert_allclose(out["ic"], out["e.Correlation"], rtol=1e-6, atol=1e-9)
        np.testing.assert_allclose(L.camera_pr(z, Ms, np.maximum(out["ic"], 0), 8)[1], out["e.PValue"], rtol=1e-6)


OBO = """format-version: 1.2

[Term]
id: GO:1
name: root
namespace: biological_process

[Term]
id: GO:2
name: mid
namespace: biological_process
alt_id: GO:9
is_a: GO:1 ! root

[Term]
id: GO:3
name: leaf
namespace: biological_process
is_a: GO:2 ! mid

[Term]
id: GO:4
name: part
namespace: biological_process
relationship: part_of GO:3 ! leaf
relationship: regulates GO:5 ! other

[Term]
id: GO:5
name: other
namespace: biological_process
is_a: GO:1 ! root

[Term]
id: GO:6
name: obsolete gone
namespace: biological_process
alt_id: GO:66
is_obsolete: true

[Typedef]
id: part_of
name: part of
"""


class Sets(unittest.TestCase):
    def test_go_propagation_and_other_sources(self):
        with tempfile.TemporaryDirectory() as d:
            write(f"{d}/go.obo", OBO)
            terms, parents, alt, obs = L.parse_obo(f"{d}/go.obo")
        self.assertEqual(set(terms), {"GO:1", "GO:2", "GO:3", "GO:4", "GO:5"})
        anc = L.ancestors(parents)
        self.assertEqual(anc["GO:4"], {"GO:4", "GO:3", "GO:2", "GO:1"})  # is_a and part_of, not regulates
        rows = [{"#query": "a", "GOs": "GO:4", "KEGG_Pathway": "ko00010,map00010", "COG_category": "KT", "PFAMs": "P1,P2"},
                {"#query": "b", "GOs": "GO:9,GO:6,GO:66,GO:77", "KEGG_Pathway": "-", "COG_category": "-", "PFAMs": "-"}]
        pairs, n = collect(rows, terms, parents, alt, obs)
        self.assertEqual({t for t, g in pairs["GO"] if g == "b"}, {"GO:2", "GO:1"})
        self.assertEqual((n["go_terms_alt_id"], n["go_terms_obsolete"], n["go_terms_unknown"]), (1, 2, 1))
        self.assertEqual(pairs["KEGG"], [("map00010", "a")])
        self.assertEqual(pairs["COG"], [("K", "a"), ("T", "a")])
        self.assertEqual(pairs["Pfam"], [("P1", "a"), ("P2", "a")])

    def test_kegg_names(self):
        with tempfile.TemporaryDirectory() as d:
            write(f"{d}/kegg_pathway_names.tsv", "pathway\tname\nmap1\tnow\n")
            write(f"{d}/kegg_pathway_names_retired.tsv", "pathway\tname\tretired\tmerged_into\nmap1\told\tx\ty\nmap2\tgone\tx\ty\n")
            self.assertEqual(kegg_names(d), {"map1": "now", "map2": "gone (retired KEGG map)"})

    def test_failed_go_download_leaves_nothing(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build_gene_sets.urllib.request, "urlretrieve", side_effect=OSError):
            with self.assertRaises(OSError):
                build_gene_sets.fetch_go(d)
            self.assertEqual(os.listdir(d), [])

    def test_background_then_size_bounds(self):
        genes = [f"g{i}" for i in range(2100)]
        pairs = {"GO": [("S9", f"g{i}") for i in range(9)] + [("S10", f"g{i}") for i in range(10)]
                 + [("S2000", f"g{i}") for i in range(2000)] + [("S2001", f"g{i}") for i in range(2001)],
                 "Pfam": [("P5", f"g{i}") for i in range(5)] + [("P4", f"g{i}") for i in range(4)]}
        gs = L.GeneSets.from_pairs(pairs, {("GO", "S10"): ("ten", "bp")}, genes)
        meta, m, bg = gs.restrict("GO", np.ones(2100, bool))
        self.assertEqual(meta["set_id"].tolist(), ["S10", "S2000"])
        self.assertEqual((len(bg), m.shape), (2001, (2, 2001)))          # genes without a GO term are out
        tested = np.ones(2100, bool)
        tested[0] = False                                                # sizes are counted after the restriction
        meta, _, bg = gs.restrict("GO", tested)
        self.assertEqual((meta["set_id"].tolist(), len(bg)), (["S2000", "S2001"], 2000))
        self.assertEqual(gs.restrict("Pfam", np.ones(2100, bool))[0]["set_id"].tolist(), ["P5"])


class Guards(unittest.TestCase):
    """check_inputs.py and run.sh on a toy repository."""

    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.d)
        r, gdir = self.d, f"{self.d}/genome"
        genes = ["AgraG1", "AgraG2"]
        write(f"{gdir}/gene_info.tsv", "gene_id\tchrom\nAgraG1\tc\nAgraG2\tc\n")
        write(f"{gdir}/proteins.faa", ">AgraG1\nM\n")
        write(f"{gdir}/utr3.fa", ">AgraG1 utr3_source=evidence\nACGT\n>AgraG2 utr3_source=inferred\nACGT\n")
        s06, s11 = f"{r}/06_miRNA_targets_network/results", f"{r}/11_contrasts/results"
        write(f"{s06}/control_networks.tsv.gz", "network\tmirna\tgene_id\n1\tm1\tAgraG1\n")
        write(f"{s06}/inputs.tsv", f"key\tvalue\nannotation_tag\tfinal\nutr3_fa_md5\t{L.digest(gdir + '/utr3.fa', 'md5')}\n"
              f"control_networks\t1 networks, md5 {L.digest(s06 + '/control_networks.tsv.gz', 'md5')}\n")
        write(f"{s06}/network_edges_working.tsv.gz", "mirna\tgene_id\nm1\tAgraG1\n")
        write(f"{s06}/control_network_edge_counts.tsv", "network\tedges\n1\t1\n")
        write(f"{s06}/mirna_classes.tsv", "mirna\tworking\nm1\t1\nm2\t0\n")
        write(f"{r}/03_functional_annotation/results/run_metadata.tsv",
              f"item\tvalue\nannotation\tfinal\nproteins_md5\t{L.digest(gdir + '/proteins.faa', 'md5')}\n")
        self.egg = f"{r}/03_functional_annotation/results/AgraG.emapper.annotations.gz"
        write(self.egg, "## x\n#query\tGOs\tKEGG_Pathway\tCOG_category\tPFAMs\nAgraG1\t-\t-\tK\t-\n## end\n")
        write(f"{r}/04_RNAseq_counts_isoforms/results/annotation_tag.txt", "final\n")
        write(f"{r}/04_RNAseq_counts_isoforms/results/rna_counts.tsv", "gene_id\tR1\tR2\nAgraG1\t5\t6\n")
        write(f"{r}/00_setup/sample_sheet.tsv", "library\tassay\nR1\tRNA\nR2\tRNA\nI1\tmiRNA\n")
        self.tag11 = f"{s11}/annotation_tag.txt"
        write(self.tag11, "final\n")
        for c in L.CONTRASTS:
            write(f"{s11}/rna_{c}.tsv", "id\n" + "\n".join(genes) + "\n")
            write(f"{s11}/mirna_{c}.tsv", "id\nm1\nm2\n")
        for c in L.MEDIP_CONTRASTS:
            for e in L.MEDIP_ELEMENTS:
                write(f"{s11}/medip_fc_{c}_{e}_ncbi.tsv", "gene_id\nAgraG1\n")
        self.genome, self.s06 = gdir, s06

    def refuses(self, pattern):
        with self.assertRaisesRegex(SystemExit, pattern):
            check(self.d, self.genome, "")

    def test_consistent(self):
        rows, tag = check(self.d, self.genome, "")
        self.assertEqual(tag, "final")
        self.assertEqual(len({r[0] for r in rows}), len(rows))

    def test_tag_mismatch(self):
        write(self.tag11, "provisional\n")
        self.refuses("annotation tags disagree")

    def test_only_the_final_annotation(self):
        for f, line in (("03_functional_annotation/results/run_metadata.tsv", "annotation\t"),
                        ("06_miRNA_targets_network/results/inputs.tsv", "annotation_tag\t"),
                        ("04_RNAseq_counts_isoforms/results/annotation_tag.txt", ""), ("11_contrasts/results/annotation_tag.txt", "")):
            with open(f"{self.d}/{f}") as h:
                t = h.read()
            write(f"{self.d}/{f}", t.replace(line + "final\n", line + "provisional\n"))
        self.refuses("expected 'final'")

    def test_rna_counts(self):
        f = f"{self.d}/04_RNAseq_counts_isoforms/results/rna_counts.tsv"
        for text, pattern in (("gene_id\tR1\tR2\nAgraP1\t5\t6\n", "rna_counts genes"),
                              ("gene_id\tR1\tR2\nAgraG1\t5\t6\nAgraG1\t5\t6\n", "duplicated gene ids"),
                              ("gene_id\tR1\tI1\nAgraG1\t5\t6\n", "libraries differ")):
            write(f, text)
            self.refuses(pattern)

    def test_foreign_eggnog_ids(self):
        write(self.egg, "#query\tGOs\nAgraP1\t-\n")
        self.refuses("eggNOG table")

    def test_foreign_edge_genes(self):
        write(f"{self.s06}/network_edges_working.tsv.gz", "mirna\tgene_id\nm1\tAgraP1\n")
        self.refuses("working network genes")

    def test_changed_files(self):
        with self.assertRaisesRegex(SystemExit, "expected sha256"):
            check(self.d, self.genome, "0" * 64)
        write(f"{self.genome}/utr3.fa", ">AgraG1\nA\n")
        self.refuses("not the file stage 06 scanned")

    def test_missing_input(self):
        os.remove(self.tag11)
        self.refuses("missing input")

    def run_sh(self, **env):
        self.stage = f"{self.d}/12_functional_enrichment"
        write(f"{self.stage}/results/network_test.tsv", "earlier\n")
        r = subprocess.run(["bash", f"{STAGE}/run.sh"], capture_output=True, text=True,
                           env=os.environ | {"GRAC_REPO": self.d, "GENOME_DIR": self.genome, "CONTROL_SHA256": ""} | env)
        self.assertNotEqual(r.returncode, 0)
        return r.stderr + r.stdout

    @unittest.skipUnless(READY, "environments analysis and enrich_r not installed")
    def test_bad_setup_keeps_earlier_results(self):
        """A missing env, a mistyped path or inconsistent inputs stop run.sh before it touches results/."""
        for env, message in (({"ENV_R": "no_such_env"}, "'no_such_env' not ready"), ({"GENOME_DIR": "/no/such/dir"}, "missing input"),
                             ({"CONTROL_SHA256": "0" * 64}, "expected sha256")):
            with self.subTest(message):
                self.assertIn(message, self.run_sh(**env))
                self.assertEqual(os.listdir(self.stage), ["results"])    # and no results.tmp.*
                with open(f"{self.stage}/results/network_test.tsv") as f:
                    self.assertEqual(f.read(), "earlier\n")

    @unittest.skipUnless(READY and os.path.exists(f"{STAGE}/ref/go-basic.obo"), "environments or go-basic.obo missing")
    def test_failed_analysis_leaves_no_results(self):
        """Inputs pass, then network_analysis.py fails (the toy contrast tables have only ids)."""
        out = self.run_sh()
        self.assertIn("network test and miRNA-target enrichment", out)
        self.assertEqual(os.listdir(self.stage), [])


class EndToEnd(unittest.TestCase):
    """The scripts from network_analysis.py to summarise.py on made-up data: 300 genes, 20 miRNAs, 100 control networks.

    In OvO the RNA statistic follows the negative miRNA pressure, so its gate must pass; the other contrasts are noise."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        d = cls.d = cls.tmp.name
        rng = np.random.default_rng(12)
        G, M, E = 300, 20, 900
        genes, mirnas = np.array([f"g{i:03d}" for i in range(G)]), np.array([f"m{i:02d}" for i in range(M)])
        for x in ("s11", "s06", "work", "out"):
            os.makedirs(f"{d}/{x}")
        names, pairs = {}, {}
        for src in L.SOURCES:                                            # 12 sets each; the last 50 genes have no annotation
            pairs[src] = [(f"{src}{s}", g) for s in range(12) for g in rng.choice(genes[:250], 30, replace=False)]
            names |= {(src, f"{src}{s}"): (f"name {s}", "NA") for s in range(12)}
        L.GeneSets.from_pairs(pairs, names, list(genes)).save(f"{d}/work")
        write(f"{d}/utr3.fa", "".join(f">{g}\nA\n" for g in genes[:290]))
        write(f"{d}/s06/mirna_classes.tsv", "mirna\tworking\n" + "".join(f"{m}\t1\n" for m in mirnas) + "x\t0\n")

        def network():
            e = rng.choice(M * 290, E, replace=False)
            return e // 290, e % 290
        rm, rg = network()
        pd.DataFrame({"mirna": mirnas[rm], "gene_id": genes[rg]}).to_csv(f"{d}/s06/network_edges_working.tsv.gz", sep="\t", index=False)
        nets = [network() for _ in range(100)]
        pd.concat([pd.DataFrame({"network": k + 1, "mirna": mirnas[m], "gene_id": genes[g]}) for k, (m, g) in enumerate(nets)]).to_csv(
            f"{d}/s06/control_networks.tsv.gz", sep="\t", index=False)
        write(f"{d}/s06/control_network_edge_counts.tsv", "network\tedges\n" + "".join(f"{k}\t{E}\n" for k in range(1, 101)))

        def deseq(path, ids, stat, p):
            pd.DataFrame({"id": ids, "stat": stat, "pvalue": p, "padj": L.bh(p)}).to_csv(path, sep="\t", index=False, na_rep="NA")
        for c in L.CONTRASTS:
            w = rng.normal(0, 0.3 if c == "SvC" else 4, M)               # SvC: no significant miRNA
            deseq(f"{d}/s11/mirna_{c}.tsv", mirnas, w, 2 * stats.norm.sf(np.abs(w)))
            z = rng.normal(0, 2, G)
            if c == "OvO":
                z -= L.pressure(rm, rg, w, G)
            p = 2 * stats.norm.sf(np.abs(z))
            p[0] = np.nan                                                # one untested gene
            deseq(f"{d}/s11/rna_{c}.tsv", genes, z, p)
        for c in L.MEDIP_CONTRASTS:
            for e in L.MEDIP_ELEMENTS:
                fc = rng.normal(0, 1, G)
                pd.DataFrame({"gene_id": genes, "baseMean": np.where(np.arange(G) == 1, np.nan, 20), "log2FC_consistent": fc,
                              "listed": np.abs(fc) > 1}).to_csv(f"{d}/s11/medip_fc_{c}_{e}_ncbi.tsv", sep="\t", index=False, na_rep="NA")

        cls.py("network_analysis.py", "--s11", f"{d}/s11", "--s06", f"{d}/s06", "--utr3", f"{d}/utr3.fa", "--work", f"{d}/work", "--outdir", f"{d}/out")
        cls.py("rna_enrichment.py", "prepare", "--s11", f"{d}/s11", "--work", f"{d}/work")
        if os.path.exists(RSCRIPT):
            groups = [g for g in ("VV", "VM", "MV", "MM") for _ in range(3)]
            libs = [f"L{i}" for i in range(12)]
            write(f"{d}/sheet.tsv", "library\tassay\tgroup\torigin\tdestination\n" + "".join(
                f"{x}\tRNA\t{g}\t{g[0]}\t{g[1]}\n" for x, g in zip(libs, groups)))
            mu = rng.lognormal(6, 1.2, G)[:, None]
            r = 1 / (0.05 + 3 / mu)
            pd.DataFrame(rng.negative_binomial(r, r / (r + mu), (G, 12)), index=pd.Index(genes, name="gene_id"), columns=libs).to_csv(
                f"{d}/counts.tsv", sep="\t")
            x = subprocess.run([RSCRIPT, f"{STAGE}/enrich_rna.R", "--counts", f"{d}/counts.tsv", "--sheet", f"{d}/sheet.tsv",
                                "--work", f"{d}/work", "--seed", "1", "--cores", "4"], capture_output=True, text=True)
            assert x.returncode == 0, x.stderr
        else:
            for c in L.CONTRASTS:
                for src in L.SOURCES:
                    n = pd.read_csv(f"{d}/work/{c}.{src}.members.tsv", sep="\t").groupby("set_id").size()
                    es = rng.normal(0, 0.4, len(n))
                    pd.DataFrame({"set_id": n.index, "size": n.to_numpy(), "ES": es, "NES": 3 * es, "pval": rng.random(len(n)),
                                  "correlation": 0.02, "df_residual": 8}).to_csv(f"{d}/work/{c}.{src}.r.tsv", sep="\t", index=False)
        cls.py("rna_enrichment.py", "finish", "--s11", f"{d}/s11", "--work", f"{d}/work", "--outdir", f"{d}/out")
        cls.py("medip_ora.py", "--s11", f"{d}/s11", "--work", f"{d}/work", "--outdir", f"{d}/out")
        cls.py("summarise.py", "--outdir", f"{d}/out")

    @classmethod
    def py(cls, script, *args):
        x = subprocess.run([sys.executable, f"{STAGE}/{script}", *args], capture_output=True, text=True)
        assert x.returncode == 0, f"{script}: {x.stderr}"

    def out(self, name):
        return pd.read_csv(f"{self.d}/out/{name}", sep="\t", keep_default_na=False, na_values=["NA"])

    def test_gate(self):
        t, ctl = self.out("network_test.tsv").set_index("contrast"), self.out("network_test_controls.tsv")
        self.assertEqual(t["gate_passed"].to_dict(), {"SvC": 0, "OvO": 1, "DvD": 0, "VMvVV": 0, "MVvMM": 0})
        self.assertEqual(set(t["genes"]), {289})                         # 290 scanned, one untested
        self.assertEqual(ctl.groupby("contrast").size().tolist(), [100] * 5)
        for c, r in t.iterrows():
            v = ctl.loc[ctl["contrast"] == c, "statistic"].to_numpy()
            self.assertAlmostEqual(r["p_empirical"], L.empirical_p(r["statistic"], v), places=5)
            self.assertAlmostEqual(r["z"], (r["statistic"] - v.mean()) / v.std(ddof=1), places=3)

    def test_mirna_targets(self):
        x, g = self.out("mirna_target_enrichment.tsv.gz"), self.out("mirna_target_global.tsv")
        self.assertEqual(set(x["contrast"]), set(L.CONTRASTS) - {"SvC"})
        self.assertEqual(len(g), 5 * 4 * 2)
        self.assertEqual(x.loc[x["gate_passed"] == 1, "contrast"].unique().tolist(), ["OvO"])
        for _, b in x.groupby(["contrast", "source", "mirna_direction"]):
            np.testing.assert_allclose(b["padj"], L.bh(b["pvalue"]), rtol=1e-4)
        c = self.out("mirna_target_global_controls.tsv.gz")
        self.assertEqual(len(c), 100 * g["z"].notna().sum())

    def test_rna_and_medip(self):
        for f, k in (("rna_camera", 1), ("rna_camera_estimated_cor", 1), ("rna_gsea", 1), ("rna_ora", 3)):
            x = self.out(f + ".tsv.gz")
            self.assertEqual(len(x), 5 * 4 * 12 * k, f)
            self.assertFalse(x[["statistic", "pvalue", "padj", "direction"]].isna().any().any(), f)
        self.assertEqual(len(self.out("rna_method_comparison.tsv")), 5 * 4 * 4)
        with open(f"{self.d}/out/inputs.tsv") as f:
            self.assertEqual(f.read(), "camera_estimated_cor_residual_df\t8\tNA\tNA\n")
        x = self.out("medip_ora_exploratory.tsv.gz")
        self.assertEqual(len(x), 3 * 4 * 4 * 3 * 12)
        self.assertEqual((set(x["status"]), x["background_size"].max() < 250), ({"exploratory"}, True))

    def test_summary(self):
        s = self.out("enrichment_summary.tsv")
        m = s[s["data_type"] == "mirna_targets"]
        self.assertEqual({(c, t) for c, t in zip(m["contrast"], m["status"])},
                         {("OvO", "confirmatory"), ("DvD", "gate_failed"), ("VMvVV", "gate_failed"), ("MVvMM", "gate_failed")})
        self.assertEqual(s[s["data_type"] == "rna"].groupby("method")["status"].unique().map(list).to_dict(),
                         {"camera_pr_cor0.01": ["primary"], "camera_estimated_cor": ["sensitivity"],
                          "gsea_preranked_fgsea": ["comparison"], "ora_hypergeometric": ["comparison"]})
        self.assertEqual(set(s.loc[s["data_type"].str.startswith("medip_"), "status"]), {"exploratory"})
        self.assertEqual((s["sets_tested"] <= 12).all() and (s["sets_tested"] > 0).all(), True)


if __name__ == "__main__":
    unittest.main()
