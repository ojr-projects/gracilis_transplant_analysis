"""Tests for stage 12. From the repo root, in the `analysis` env:

    python3 -m unittest discover -s 12_functional_enrichment/tests -v

The limma comparisons call Rscript in the `enrich_r` env and are skipped if that env does not exist.
"""
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
from scipy import sparse, stats

HERE = os.path.dirname(os.path.abspath(__file__))
STAGE = os.path.dirname(HERE)
sys.path.insert(0, STAGE)
import lib12 as L  # noqa: E402
from build_gene_sets import collect  # noqa: E402
from check_inputs import check  # noqa: E402
from network_analysis import Contrast, stream_networks  # noqa: E402

MAMBA = os.environ.get("MAMBA_ROOT_PREFIX", os.path.expanduser("~/mamba"))
RSCRIPT = os.path.join(MAMBA, "envs/enrich_r/bin/Rscript")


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
                {"#query": "b", "GOs": "GO:9,GO:6,GO:77", "KEGG_Pathway": "-", "COG_category": "-", "PFAMs": "-"}]
        pairs, n = collect(rows, terms, parents, alt, obs)
        self.assertEqual({t for t, g in pairs["GO"] if g == "b"}, {"GO:2", "GO:1"})
        self.assertEqual((n["go_terms_alt_id"], n["go_terms_obsolete"], n["go_terms_unknown"]), (1, 1, 1))
        self.assertEqual(pairs["KEGG"], [("map00010", "a")])
        self.assertEqual(pairs["COG"], [("K", "a"), ("T", "a")])
        self.assertEqual(pairs["Pfam"], [("P1", "a"), ("P2", "a")])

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
        write(self.egg, "## x\n#query\tGOs\nAgraG1\t-\n## end\n")
        write(f"{r}/04_RNAseq_counts_isoforms/results/annotation_tag.txt", "final\n")
        write(f"{r}/04_RNAseq_counts_isoforms/results/rna_counts.tsv", "gene_id\n")
        write(f"{r}/00_setup/sample_sheet.tsv", "library\n")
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

    def test_failed_run_leaves_no_results(self):
        """run.sh clears earlier results first, and publishes nothing when a check fails."""
        stage = f"{self.d}/12_functional_enrichment"
        write(f"{stage}/results/network_test.tsv", "stale\n")
        write(self.tag11, "provisional\n")
        r = subprocess.run(["bash", f"{STAGE}/run.sh"], capture_output=True, text=True,
                           env=os.environ | {"GRAC_REPO": self.d, "GENOME_DIR": self.genome})
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("annotation tags disagree", r.stderr + r.stdout)
        self.assertEqual(os.listdir(stage), [])


if __name__ == "__main__":
    unittest.main()
