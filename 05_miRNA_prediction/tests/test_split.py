"""Tests for split_partition.py, split_merge.py and compare_split_vs_unsplit.py on synthetic inputs.
Run from the stage dir: python3 -m unittest tests/test_split.py"""
import io
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stdout

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import compare_split_vs_unsplit as cmp  # noqa: E402
import curate  # noqa: E402
import split_merge  # noqa: E402
import split_partition  # noqa: E402

HDR = ["provisional id", "miRDeep2 score", "estimated probability that the miRNA candidate is a true positive",
       "rfam alert", "total read count", "mature read count", "loop read count", "star read count",
       "significant randfold p-value", "miRBase miRNA", "example miRBase miRNA with the same seed",
       "UCSC browser", "NCBI blastn", "consensus mature sequence", "consensus star sequence",
       "consensus precursor sequence", "precursor coordinate"]
SH = ["miRDeep2 score", "novel miRNAs reported by miRDeep2", "novel miRNAs, estimated false positives",
      "novel miRNAs, estimated true positives", "known miRNAs in species", "known miRNAs in data",
      "known miRNAs detected by miRDeep2", "estimated signal-to-noise", "excision gearing"]


def row(i, score, mat, coord):
    return [i, str(score), "50 +/- 5%", "-", "100", "80", "0", "20", "yes", "-", "-", "-", "-",
            mat, "ucagcu", "uagcuagcu" * 8, coord]


def write_csv(path, rows, rep):
    with open(path, "w") as fh:
        fh.write("\t".join(SH) + "\n")
        for s in range(10, -11, -1):
            fh.write(f"{s}\t{rep}\t1 +/- 1\t{rep - 1} +/- 1 (50 +/- 5%)\t0\t0\t0 (0%)\t{rep}\t3\n")
        fh.write("\n\n\nnovel miRNAs predicted by miRDeep2\n" + "\t".join(HDR) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
        fh.write("\n\n\n")


class T(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def test_partition(self):
        g = f"{self.d}/g.fa"
        with open(g, "w") as fh:
            for k in range(6):
                fh.write(f">s{k} desc\nACGT\nACGT\n")
        arf = f"{self.d}/r.arf"
        lines = []
        n = {"s0": 10, "s1": 6, "s2": 5, "s3": 1, "s5": 3}
        for s, c in n.items():
            for j in range(c):
                lines.append(f"r_{s}_{j}_x5\t20\t1\t20\tacgt\t{s}\t20\t1\t20\tacgt\t+\t0\tmmmm\n")
        for j in range(7):  # read with 7 mappings -> dropped globally
            lines.append(f"multi_x9\t20\t1\t20\tacgt\ts{j % 2}\t20\t1\t20\tacgt\t+\t0\tmmmm\n")
        open(arf, "w").write("".join(lines))
        out = f"{self.d}/split"
        with redirect_stdout(io.StringIO()):
            split_partition.main(["--genome", g, "--arf", arf, "--outdir", out, "--chunks", "3"])
        tot, scafs = 0, []
        for k in range(3):
            al = open(f"{out}/chunk_{k:02d}/reads_vs_genome.arf").read().splitlines()
            self.assertFalse(any(l.startswith("multi") for l in al))
            tot += len(al)
            gs = [l[1:].strip() for l in open(f"{out}/chunk_{k:02d}/genome.fa") if l.startswith(">")]
            scafs += gs
            self.assertEqual({l.split("\t")[5] for l in al}, set(gs))
        self.assertEqual(tot, 25)
        self.assertEqual(sorted(scafs), ["s0", "s1", "s2", "s3", "s5"])  # s4 unmapped -> dropped
        loads = sorted(int(l.split("\t")[2]) for l in open(f"{out}/partition_stats.tsv").readlines()[1:])
        self.assertEqual(loads, [7, 8, 10])  # greedy: 10 | 6+1 | 5+3

    def _chunks(self):
        a, b = f"{self.d}/a.csv", f"{self.d}/b.csv"
        write_csv(a, [row("sA_3", 2.1, "uagcuagcuagcuagcuagcua", "sA:100..190:+"),
                      row("sA_9", 7.5, "aaaacuagcuagcuagcuagcu", "sA:500..590:-")], 2)
        write_csv(b, [row("sB_1", 4.0, "ccccuagcuagcuagcuagcua", "sB:10..100:+")], 1)
        return a, b

    def test_merge_and_curate_parse(self):
        a, b = self._chunks()
        out = f"{self.d}/m.csv"
        with redirect_stdout(io.StringIO()):
            split_merge.main(["--chunk-csv", a, b, "--out", out, "--stats", f"{self.d}/st.tsv"])
        cands, table, th = curate.parse_result_csv(out)
        self.assertEqual([c["id"] for c in cands], ["sA_9", "sB_1", "sA_3"])  # score-sorted
        self.assertEqual(len(table), 21)
        r = dict(zip(th, table[0]))
        self.assertEqual(r["novel miRNAs reported by miRDeep2"], "3")
        self.assertEqual(r["novel miRNAs, estimated false positives"], "2 +/- 1.4")
        tp = curate.tp_at(table, th, 4)
        self.assertEqual(tp["reported"], "3")
        self.assertTrue(tp["tp_string"].startswith("1 +/- 1.4 (33.3"))
        # probability recomputed from merged survey
        self.assertTrue(all(c["prob"].startswith("33.3") for c in cands))

    def test_merge_with_survey_and_dup(self):
        a, b = self._chunks()
        sv = f"{self.d}/survey.csv"
        with open(sv, "w") as fh:
            fh.write("\t".join(SH) + "\n")
            for s in range(10, -11, -1):
                fh.write(f"{s}\t3\t1 +/- 0\t2 +/- 0 (67 +/- 0%)\t0\t0\t0 (0%)\t3\t3\n")
        out = f"{self.d}/m.csv"
        with redirect_stdout(io.StringIO()):
            split_merge.main(["--chunk-csv", a, b, "--survey", sv, "--out", out, "--stats", f"{self.d}/st.tsv"])
        cands, table, th = curate.parse_result_csv(out)
        self.assertEqual(cands[0]["prob"], "67 +/- 0%")
        with self.assertRaises(SystemExit):
            split_merge.main(["--chunk-csv", a, a, "--out", out, "--stats", f"{self.d}/st.tsv"])

    def test_compare(self):
        a, b = self._chunks()
        m = f"{self.d}/m.csv"
        with redirect_stdout(io.StringIO()):
            split_merge.main(["--chunk-csv", a, b, "--out", m, "--stats", f"{self.d}/st.tsv"])
        u = f"{self.d}/u.csv"  # unsplit: different ids, one shifted locus, one missing, one extra
        write_csv(u, [row("sA_103", 2.0, "uagcuagcuagcuagcuagcua", "sA:105..195:+"),
                      row("sB_7", 4.0, "ccccuagcuagcuagcuagcua", "sB:10..100:+"),
                      row("sC_1", 1.0, "gggguagcuagcuagcuagcua", "sC:10..100:+")], 3)
        buf = io.StringIO()
        with redirect_stdout(buf):
            cmp.main(["--a", m, "--b", u, "--out-tsv", f"{self.d}/c.tsv"])
        lines = {l.split("\t")[0]: l.split("\t") for l in buf.getvalue().splitlines()}
        self.assertEqual(lines["all"][1:6], ["3", "3", "2", "1", "1"])
        self.assertEqual(lines["score>=4"][1:6], ["2", "1", "1", "1", "0"])
        self.assertEqual(len(open(f"{self.d}/c.tsv").read().splitlines()), 5)


if __name__ == "__main__":
    unittest.main()
