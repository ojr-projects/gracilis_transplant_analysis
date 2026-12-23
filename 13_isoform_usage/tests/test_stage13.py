"""Tests for stage 13. From the repo root, in the `analysis` env:

    python3 -m unittest discover -s 13_isoform_usage/tests -v

The R tests (test_lib13.R) run in the `dtu_r` env and are skipped if it does not exist.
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
REPO = os.path.dirname(STAGE)
sys.path.insert(0, STAGE)
import check_inputs  # noqa: E402
import enrich as E  # noqa: E402

MAMBA = os.environ.get("MAMBA_ROOT_PREFIX", os.path.expanduser("~/mamba"))
RSCRIPT = os.path.join(MAMBA, "envs/dtu_r/bin/Rscript")
CONTRASTS = E.CONTRASTS
HAVE_HANDOFF = os.path.exists(os.path.join(REPO, "handoff/MANIFEST.tsv"))


def read(d, f):
    return pd.read_csv(os.path.join(d, f), sep="\t")


def fake_repo(d, genes, sets, de, untested):
    """The files of stages 03, 11 and 12 that enrich.py reads. sets: {(source, set_id): genes}; de: DE genes; untested: {gene: how}."""
    for x in ("03_functional_annotation", "11_contrasts", "12_functional_enrichment"):
        os.makedirs(f"{d}/{x}/results")
    pd.DataFrame([(s, i, i, "NA", len(g), ",".join(g)) for (s, i), g in sets.items()],
                 columns=["source", "set_id", "set_name", "namespace", "n_genes", "genes"]).to_csv(
        f"{d}/12_functional_enrichment/results/gene_sets.tsv.gz", sep="\t", index=False)
    with gzip.open(f"{d}/03_functional_annotation/results/AgraG.emapper.annotations.gz", "wt") as f:
        f.write("## made up\n#query\tPreferred_name\tDescription\n" + "".join(f"{g}\tN{g}\t-\n" for g in genes[:5]))
    p = np.array([1e-6 if g in de else 0.5 for g in genes])
    t = pd.DataFrame({"id": genes, "baseMean": 100.0, "log2FC": 1.0, "lfcSE": 1.0, "stat": 1.0, "pvalue": p, "padj": p, "log2FC_shrunk": 1.0})
    t.loc[t["id"].isin([g for g, how in untested.items() if how == "NA"]), ["pvalue", "padj"]] = np.nan
    t = t[~t["id"].isin([g for g, how in untested.items() if how == "absent"])]
    for c in CONTRASTS:
        t.to_csv(f"{d}/11_contrasts/results/rna_{c}.tsv", sep="\t", index=False, na_rep="NA")


def registered_sets(genes, splicing):
    k = len(splicing) // 2
    return {("GO", "GO:0008380"): splicing[:k], ("GO", "GO:0006397"): splicing[k // 2:], ("GO", "GO:0005681"): splicing[-3:],
            ("KEGG", "map03040"): splicing[:3], ("GO", "GO:0000001"): genes, ("COG", "A"): splicing, ("Pfam", "RRM_1"): splicing[:6]}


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


class Backgrounds(unittest.TestCase):
    """enrich.py on made-up dtu.R output in which some genes have no test result."""

    def test_untested_genes_are_left_out(self):
        genes = [f"g{i:02d}" for i in range(60)]
        splicing, hits = genes[:12], [*genes[:8], *genes[30:34]]
        with tempfile.TemporaryDirectory() as d:
            fake_repo(d, genes, registered_sets(genes[:50], splicing), de=genes[2:5], untested={"g00": "absent", "g01": "NA"})
            q = np.array([1e-4 if g in hits else 0.6 for g in genes])
            g = pd.DataFrame({"gene_id": genes, "n_tested": 2, "pvalue": q, "padj": q, "dtu": (q < .05).astype(int), "n_dtu_transcripts": 0,
                              "max_abs_delta_usage": .2, "top_transcript": [x + ".t1" for x in genes], "top_delta_usage": .2,
                              "pvalue_empirical_null": q, "padj_empirical_null": q, "qvalue_dexseq": q})
            g.loc[[10, 40, 55], ["pvalue", "padj"]] = np.nan                       # g10 is in the set, g55 has no annotation
            g.loc[[11, 7], "qvalue_dexseq"] = np.nan                               # g07 is a hit of the primary test
            g.loc[[41], ["pvalue_empirical_null", "padj_empirical_null"]] = np.nan
            g = pd.concat([g.assign(contrast=c) for c in CONTRASTS])
            g[["contrast", *g.columns[:-1]]].to_csv(f"{d}/_genes.tsv", sep="\t", index=False, na_rep="NA")
            g.assign(transcript_id=g["top_transcript"], dtu_transcript=0)[["contrast", "transcript_id", "gene_id", "pvalue", "dtu_transcript"]].to_csv(
                f"{d}/dtu_transcripts.tsv", sep="\t", index=False, na_rep="NA")
            pd.DataFrame({"gene_id": genes, "n_tested": 2, "mean_gene_count": 100, "median_transcript_length": 1000}).to_csv(
                f"{d}/gene_covariates.tsv", sep="\t", index=False)
            pd.DataFrame({"contrast": CONTRASTS, "supported": 1}).to_csv(f"{d}/calibration_summary.tsv", sep="\t", index=False)
            E.main(d, d)
            h = read(d, "splicing_hypothesis.tsv")
            h = h[(h["contrast"] == "DvD") & (h["gene_set"] == "splicing_union")].set_index(["gene_list", "background_def"])
            cols = ["dtu_in_set", "set_size", "dtu_genes", "background"]
            want = {("primary", "tested_annotated"): (8, 11, 12, 48), ("primary", "tested_all"): (8, 11, 12, 57),
                    ("dexseq", "tested_annotated"): (7, 10, 11, 48), ("dexseq", "tested_all"): (7, 10, 11, 58),
                    ("empirical_null", "tested_annotated"): (8, 12, 12, 49)}
            for k, v in want.items():
                self.assertEqual(tuple(h.loc[k, cols]), v, k)
            o = read(d, "overlap_with_expression.tsv")
            o = o[o["contrast"] == "DvD"].set_index("gene_list")
            self.assertEqual(tuple(o.loc["primary", ["genes_tested_in_both", "dtu", "de", "both"]]), (55, 10, 3, 3))
            self.assertEqual(tuple(o.loc["dexseq", ["genes_tested_in_both", "dtu", "de", "both"]]), (56, 9, 3, 3))
            s = read(d, "summary.tsv").set_index("contrast").loc["DvD"]
            self.assertEqual((s["genes_tested"], s["dtu_genes"], s["dtu_genes_not_de"]), (57, 12, 7))      # 12 - 3 DE - 2 untested in stage 11


@unittest.skipUnless(os.path.exists(RSCRIPT), "env dtu_r not installed")
class EndToEnd(unittest.TestCase):
    """dtu.R and enrich.py on made-up quantifications of 150 genes with DTU by destination planted in the first 30."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.d = cls.tmp.name
        rng = np.random.default_rng(3)
        sheet = pd.read_csv(f"{REPO}/00_setup/sample_sheet.tsv", sep="\t", dtype=str)
        libs = sheet[sheet["assay"] == "RNA"].set_index("library")["group"]
        genes = [f"G{i:03d}" for i in range(150)]
        tx = [(f"{g}.t{j}", g) for i, g in enumerate(genes) for j in range(1, 3 + (i % 3 == 0 or i == 149))]
        names, owner = zip(*tx)
        length = 1200 + 100 * (np.array([int(g[1:]) for g in owner]) % 7)      # one per gene, so TPM shares are count shares
        os.makedirs(f"{d}/quant"), os.makedirs(f"{d}/out")
        pd.DataFrame([*tx, ("G000.t9", "G000")], columns=["transcript_id", "gene_id"]).to_csv(f"{d}/tx2gene.tsv", sep="\t", index=False)
        for n, (lib, grp) in enumerate(libs.items()):
            r = []
            for i, g in enumerate(genes):
                k = owner.count(g)
                p = np.array([.6, .4] if k == 2 else [.5, .3, .2])
                if i < 30 and grp[1] == "V":                          # t1 is used less at destination V
                    p = np.array([.25, .75] if k == 2 else [.2, .6, .2])
                if i == 149:                                          # kept transcripts silent in the first library
                    p = np.array([0, 0, 1.] if n == 0 else [.6, .4, 0])
                x = rng.poisson(rng.gamma(20, 40) * p * rng.gamma(80, 1 / 80, k))
                r += x.tolist()
            r = np.array(r, float)
            pd.DataFrame({"Name": names, "Length": length, "EffectiveLength": length - 200.0, "TPM": r / r.sum() * 1e6, "NumReads": r}).to_csv(
                f"{d}/quant/{lib}.quant.sf", sep="\t", index=False)
        cls.genes, cls.planted = genes, genes[:30]
        fake_repo(d, genes, registered_sets(genes[:120], genes[:12] + genes[60:68]), de=genes[2:7], untested={"G000": "absent", "G001": "NA"})
        cls.r = subprocess.run([RSCRIPT, f"{STAGE}/dtu.R", "--quant", f"{d}/quant", "--tx2gene", f"{d}/tx2gene.tsv", "--sheet",
                                f"{REPO}/00_setup/sample_sheet.tsv", "--outdir", f"{d}/out", "--threads", "2", "--mocks", "2", "--dex-mocks", "1"],
                               capture_output=True, text=True)
        if cls.r.returncode == 0:
            E.main(d, f"{d}/out")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def setUp(self):
        self.assertEqual(self.r.returncode, 0, self.r.stderr[-3000:])
        self.o = f"{self.d}/out"

    def test_planted_genes_and_orientation(self):
        g = read(self.o, "dtu_genes.tsv.gz")
        t = g[g["contrast"] == "DvD"].set_index("gene_id")
        hits = set(t.index[t["dtu"] == 1])
        self.assertLessEqual(set(self.planted), hits)
        self.assertLessEqual(len(hits - set(self.planted)), 5)
        two = t.loc[self.planted][t.loc[self.planted, "n_tested"] == 2]
        self.assertTrue((two["top_transcript"] == two.index + ".t1").all())       # tie: first transcript id
        self.assertTrue((two["top_delta_usage"] < -0.2).all())
        for c in ("SvC", "OvO"):
            self.assertLessEqual(g[g["contrast"] == c]["dtu"].sum(), 2)
        x = read(self.o, "dtu_transcripts.tsv.gz")
        self.assertEqual(set(x.loc[x["padj_transcript"].notna(), ["contrast", "gene_id"]].itertuples(index=False, name=None)),
                         set(g.loc[g["dtu"] == 1, ["contrast", "gene_id"]].itertuples(index=False, name=None)))

    def test_silent_library_gene_is_tested(self):
        f = read(self.o, "filter_summary.tsv").set_index("step")
        self.assertEqual(tuple(f.loc["of these, without any count in at least one library"]), (2, 1))
        g = read(self.o, "dtu_genes.tsv.gz")
        self.assertTrue(g.loc[g["gene_id"] == "G149", ["pvalue", "max_abs_delta_usage"]].notna().all(axis=None))

    def test_hypothesis_table(self):
        h = read(self.o, "splicing_hypothesis.tsv")
        m = h[h["role"] == "pre-registered"].set_index("contrast")
        self.assertEqual(h["role"].tolist()[:5], ["pre-registered"] * 5)
        self.assertEqual(m.index.tolist(), CONTRASTS)
        np.testing.assert_allclose(m["p_holm"], E.holm(m["pvalue"]), rtol=1e-4)
        self.assertEqual((m.loc["DvD", "dtu_in_set"], m.loc["DvD", "set_size"], m.loc["DvD", "background"]), (12, 20, 120))
        self.assertEqual((m.loc["DvD", "holds"], m.loc["DvD", "robust_to_adjustment"], m.loc["SvC", "holds"]), ("yes", "yes", "no"))

    def test_summary_and_calibration(self):
        s, c = (read(self.o, f).set_index("contrast") for f in ("summary.tsv", "calibration_summary.tsv"))
        runs, g = read(self.o, "calibration_runs.tsv"), read(self.o, "dtu_genes.tsv.gz")
        hits = set(g.loc[(g["contrast"] == "DvD") & (g["dtu"] == 1), "gene_id"])
        self.assertEqual(s.loc["DvD", "dtu_genes_not_de"], len(hits - set(self.genes[:7])))      # G000, G001 untested in stage 11, G002-G006 DE
        for k in CONTRASTS:
            x = runs[(runs["contrast"] == k) & (runs["mock"] > 0)]
            self.assertEqual((len(x), int(x["dexseq_genes"].notna().sum())), (2, 1))
            p = (1 + (x["dtu_genes"] >= s.loc[k, "dtu_genes"]).sum()) / 3
            self.assertAlmostEqual(c.loc[k, "p_empirical"], p, places=5)
            self.assertEqual(s.loc[k, "supported"], int(s.loc[k, "dtu_genes"] > 0 and p < 0.34))
            self.assertEqual(s.loc[k, "dtu_genes"], g.loc[g["contrast"] == k, "dtu"].sum())
        self.assertEqual(s.loc["DvD", "supported"], 1)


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

    def repo_with(self, d, path, text):
        """A copy of the repo made of links in which one file has other content."""
        stage, res = path.split("/", 1)
        for x in ("00_setup", "03_functional_annotation", "04_RNAseq_counts_isoforms", "11_contrasts", "12_functional_enrichment"):
            if x != stage:
                os.symlink(f"{REPO}/{x}", f"{d}/{x}")
        real = os.path.dirname(f"{REPO}/{path}")
        os.makedirs(os.path.dirname(f"{d}/{path}"))
        for f in os.listdir(real):
            if f != os.path.basename(path):
                os.symlink(f"{real}/{f}", f"{os.path.dirname(f'{d}/{path}')}/{f}")
        with open(f"{d}/{path}", "w") as f:
            f.write(text)
        return d

    def test_refuses_one_missing_transcript(self):
        path = "04_RNAseq_counts_isoforms/results/isoform_fractions.tsv"
        with open(f"{REPO}/{path}") as f:
            lines = f.readlines()
        with tempfile.TemporaryDirectory() as d:
            self.repo_with(d, path, "".join(lines[:-1]))
            with self.assertRaisesRegex(SystemExit, "transcripts differ from stage 04"):
                check_inputs.check(d, f"{REPO}/handoff")

    def test_refuses_another_sample_sheet(self):
        path = "00_setup/sample_sheet.tsv"
        with open(f"{REPO}/{path}") as f:
            text = f.read()
        with tempfile.TemporaryDirectory() as d:
            self.repo_with(d, path, text + "\n")
            with self.assertRaisesRegex(SystemExit, "sample_sheet is not the file stage 12 used"):
                check_inputs.check(d, f"{REPO}/handoff")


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


class Swap(unittest.TestCase):
    """The end of run.sh, with a stand-in for micromamba that writes one output file and an `mv` that can be made to fail."""

    def run_sh(self, d, mv, before=("results",)):
        s = f"{d}/13_isoform_usage"
        os.makedirs(s), os.makedirs(f"{d}/00_setup"), os.makedirs(f"{d}/bin")
        shutil.copy(f"{REPO}/00_setup/lib.sh", f"{d}/00_setup"), shutil.copy(f"{STAGE}/run.sh", s)
        for e in ("analysis", "dtu_r"):
            os.makedirs(f"{d}/mamba/envs/{e}"), open(f"{d}/mamba/envs/{e}/.ready", "w").close()
        for x in before:
            os.makedirs(f"{s}/{x}"), open(f"{s}/{x}/old.txt", "w").close()
        stub = {"micromamba": 'for a in "$@"; do [ "$p" = --outdir ] && { echo x > "$a/new.txt"; echo R > "$a/_versions.txt"; }; p=$a; done; exit 0', "mv": mv}
        for k, v in stub.items():
            with open(f"{d}/bin/{k}", "w") as f:
                f.write(f"#!/bin/bash\n{v}\n")
            os.chmod(f"{d}/bin/{k}", 0o755)
        env = {k: v for k, v in os.environ.items() if k not in ("GRAC_REPO", "HANDOFF")}
        env.update(PATH=f"{d}/bin:{env['PATH']}", MICROMAMBA=f"{d}/bin/micromamba", MAMBA_ROOT_PREFIX=f"{d}/mamba")
        r = subprocess.run(["bash", f"{s}/run.sh"], capture_output=True, text=True, env=env)
        return r.returncode, sorted(x for x in os.listdir(s) if x.startswith("results")), sorted(os.listdir(f"{s}/results"))

    MV = 'exec /bin/mv "$@"'

    def test_success_replaces_the_results(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(self.run_sh(d, self.MV), (0, ["results"], ["inputs.tsv", "new.txt"]))

    def test_failed_or_killed_swap_restores_the_results(self):
        for how in ("exit 1", "kill -TERM $PPID; exit 1", "kill -INT $PPID; exit 1"):
            with self.subTest(how), tempfile.TemporaryDirectory() as d:
                code, dirs, files = self.run_sh(d, f'case "$1" in *.old) ;; *.tmp.*) {how};; esac; {self.MV}')
                self.assertNotEqual(code, 0)
                self.assertEqual((dirs, files), (["results"], ["old.txt"]))

    def test_results_left_aside_by_kill_9_are_recovered(self):
        with tempfile.TemporaryDirectory() as d:                                  # and stay if this run fails too
            code, dirs, files = self.run_sh(d, f'case "$1" in *.old) ;; *) exit 1;; esac; {self.MV}', before=("results.tmp.1.old",))
            self.assertNotEqual(code, 0)
            self.assertEqual((dirs, files), (["results"], ["old.txt"]))


if __name__ == "__main__":
    unittest.main()
