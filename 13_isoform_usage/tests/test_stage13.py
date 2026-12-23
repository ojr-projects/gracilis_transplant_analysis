"""Tests for stage 13. From the repo root, in the `analysis` env:

    python3 -m unittest discover -s 13_isoform_usage/tests -v

The R tests (test_lib13.R) run in the `dtu_r` env and are skipped if it does not exist.
"""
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
REPO = os.path.dirname(STAGE)
sys.path.insert(0, STAGE)
import check_inputs  # noqa: E402
import enrich as E  # noqa: E402

MAMBA = os.environ.get("MAMBA_ROOT_PREFIX", os.path.expanduser("~/mamba"))
RSCRIPT = os.path.join(MAMBA, "envs/dtu_r/bin/Rscript")
HAVE_HANDOFF = os.path.exists(os.path.join(REPO, "handoff/MANIFEST.tsv"))


@unittest.skipUnless(os.path.exists(RSCRIPT), "env dtu_r not installed")
class RTests(unittest.TestCase):
    def test_lib13(self):
        r = subprocess.run([RSCRIPT, os.path.join(HERE, "test_lib13.R")], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr[-2000:])


class Enrichment(unittest.TestCase):
    def setUp(self):
        self.n = 200
        self.s = np.arange(self.n) < 40                      # the set
        self.h = np.isin(np.arange(self.n), [0, 1, 2, 3, 4, 5, 6, 7, 100, 101, 102, 199])
        self.bg = np.arange(self.n) < 150                    # gene 199 is outside the background

    def test_hypergeometric_uses_only_the_background(self):
        r = E.hyper(self.s, self.h, self.bg)
        self.assertEqual((r["dtu_in_set"], r["set_size"], r["dtu_genes"], r["background"]), (8, 40, 11, 150))
        self.assertAlmostEqual(r["pvalue"], stats.hypergeom.sf(7, 150, 40, 11), places=12)
        self.assertAlmostEqual(r["pvalue"], stats.fisher_exact([[8, 32], [3, 107]], "greater")[1], places=10)
        self.assertAlmostEqual(r["odds_ratio"], 8 * 107 / (32 * 3))

    def test_no_hits(self):
        r = E.hyper(self.s, np.zeros(self.n, bool), self.bg)
        self.assertEqual((r["pvalue"], r["dtu_genes"]), (1.0, 0))

    def test_adjustment_removes_a_confounded_effect(self):
        rng = np.random.default_rng(1)
        n = 4000
        k = rng.integers(2, 9, n)
        s = rng.random(n) < k / 12
        cov = pd.DataFrame({"n_tested": k, "mean_gene_count": rng.lognormal(6, 1, n), "median_transcript_length": rng.lognormal(7, .4, n)})
        bg = np.ones(n, bool)
        conf = rng.random(n) < k / 40                        # depends on isoform number only
        real = rng.random(n) < np.where(s, .3, .08)
        self.assertLess(E.hyper(s, conf, bg)["pvalue"], 0.01)
        self.assertGreater(E.adjusted(s, conf, bg, cov)[1], 0.05)
        self.assertLess(E.adjusted(s, real, bg, cov)[1], 1e-6)

    def test_registered_union(self):
        genes = [f"g{i}" for i in range(6)]
        meta = pd.DataFrame([("GO", "GO:0008380"), ("GO", "GO:0006397"), ("GO", "GO:0005681"), ("KEGG", "map03040"), ("Pfam", "RRM_1")],
                            columns=["source", "set_id"]).assign(set_name="x", namespace="NA")
        m = sparse.csr_matrix(np.array([[1, 0, 0, 0, 0, 0], [1, 1, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0], [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0]]))
        gs = E.GeneSets(meta, m, genes)
        k = E.splicing_masks(gs)
        self.assertEqual(k["splicing_union"].tolist(), [True, True, True, True, False, False])
        self.assertEqual(E.annotated(gs, ["GO", "KEGG"]).tolist(), [True, True, True, True, False, False])
        with self.assertRaises(SystemExit):
            E.splicing_masks(E.GeneSets(meta.iloc[1:], m[1:], genes))


@unittest.skipUnless(HAVE_HANDOFF, "handoff/ not present")
class Inputs(unittest.TestCase):
    def test_refuses_a_changed_quantification(self):
        with tempfile.TemporaryDirectory() as d:
            for f in ("isoforms/salmon", "genome"):
                os.makedirs(f"{d}/{f}")
            shutil.copy(f"{REPO}/handoff/MANIFEST.tsv", d)
            shutil.copy(f"{REPO}/handoff/genome/tx2gene.tsv", f"{d}/genome")
            for f in os.listdir(f"{REPO}/handoff/isoforms/salmon"):
                shutil.copy(f"{REPO}/handoff/isoforms/salmon/{f}", f"{d}/isoforms/salmon")
            self.assertEqual(check_inputs.check(REPO, d)[0][1], "final")
            a, b = (f"{d}/isoforms/salmon/RNA_{x}.quant.sf" for x in ("VM_8F", "MV_1M"))      # two libraries exchanged
            os.rename(a, a + "x"), os.rename(b, a), os.rename(a + "x", b)
            with self.assertRaisesRegex(SystemExit, "sha256"):
                check_inputs.check(REPO, d)


@unittest.skipUnless(os.path.exists(RSCRIPT), "env dtu_r not installed")
class RunSh(unittest.TestCase):
    def test_failure_leaves_earlier_results(self):
        with tempfile.TemporaryDirectory() as d:
            for x in ("00_setup", "12_functional_enrichment", "13_isoform_usage"):
                os.makedirs(f"{d}/{x}")
            shutil.copy(f"{REPO}/00_setup/lib.sh", f"{d}/00_setup")
            for f in ("lib12.py",):
                shutil.copy(f"{REPO}/12_functional_enrichment/{f}", f"{d}/12_functional_enrichment")
            for f in ("run.sh", "check_inputs.py", "dtu.R", "lib13.R", "enrich.py"):
                shutil.copy(f"{STAGE}/{f}", f"{d}/13_isoform_usage")
            os.makedirs(f"{d}/13_isoform_usage/results")
            open(f"{d}/13_isoform_usage/results/keep.txt", "w").close()
            env = {k: v for k, v in os.environ.items() if k not in ("GRAC_REPO", "HANDOFF")}
            r = subprocess.run(["bash", f"{d}/13_isoform_usage/run.sh"], capture_output=True, text=True, env={**env, "MAMBA_ROOT_PREFIX": MAMBA})
            self.assertNotEqual(r.returncode, 0)
            self.assertIn("missing input", r.stderr + r.stdout)
            self.assertEqual(os.listdir(f"{d}/13_isoform_usage"), [x for x in os.listdir(f"{d}/13_isoform_usage") if "tmp" not in x])
            self.assertTrue(os.path.exists(f"{d}/13_isoform_usage/results/keep.txt"))


if __name__ == "__main__":
    unittest.main()
